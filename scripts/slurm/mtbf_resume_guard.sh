#!/usr/bin/env bash
# Phase 3.2 MTBF Automatic Resubmission Watchdog for 100–1,000+ Node B10K Slurm Runs
#
# Chains Slurm jobs with `--dependency=afternotok:<prev_jobid>` OR polls/resubmits
# until `${OUTROOT}/DONE.ok` is committed (up to MAX_RETRIES attempts).
# Ideal for clusters where Slurm `--requeue` is disabled by admin policy or wall-time
# limits require multi-window `--resume` execution.
#
# Usage (two modes):
#   1. Static Slurm dependency chain (fire-and-forget, no persistent login-node process):
#        ./scripts/slurm/mtbf_resume_guard.sh --chain 4 \
#          scripts/slurm/run_b10k_nce.sbatch \
#          -N 32 --export=ALL,SEQFILE=/path/seq.txt,OUTROOT=/path/run
#
#   2. Interactive/screen watchdog loop (resubmits on failure until DONE.ok exists):
#        ./scripts/slurm/mtbf_resume_guard.sh --watch 6 /path/run \
#          scripts/slurm/run_b10k_nce.sbatch \
#          -N 32 --export=ALL,SEQFILE=/path/seq.txt,OUTROOT=/path/run
set -euo pipefail

usage() {
  sed -n '2,20p' "$0" >&2
  exit 2
}

if (( $# < 3 )); then
  usage
fi

MODE="$1"
shift

case "${MODE}" in
  --chain)
    MAX_CHAIN="$1"; shift
    SBATCH_SCRIPT="$1"; shift
    EXTRA_ARGS=("$@")
    if (( MAX_CHAIN < 1 )); then
      echo "[ERROR] --chain count must be >= 1" >&2
      exit 2
    fi
    PREV_ID=""
    for (( i = 1; i <= MAX_CHAIN; ++i )); do
      DEP_ARGS=()
      if [[ -n "${PREV_ID}" ]]; then
        DEP_ARGS=(--dependency="afternotok:${PREV_ID}")
      fi
      OUT=$(sbatch --parsable "${DEP_ARGS[@]}" "${EXTRA_ARGS[@]}" "${SBATCH_SCRIPT}")
      JOB_ID="${OUT%%;*}"
      echo "[mtbf_guard] Submitted attempt ${i}/${MAX_CHAIN}: JobID=${JOB_ID}${PREV_ID:+ (after not-ok ${PREV_ID})}"
      PREV_ID="${JOB_ID}"
    done
    echo "[mtbf_guard] Chain active. Cancel remaining backups anytime via: scancel -n <jobname>"
    ;;

  --watch)
    MAX_RETRIES="$1"; shift
    OUTROOT="$1"; shift
    SBATCH_SCRIPT="$1"; shift
    EXTRA_ARGS=("$@")
    DONE_SENTINEL="${OUTROOT}/DONE.ok"
    POLL_SEC="${POLL_SEC:-30}"

    for (( attempt = 1; attempt <= MAX_RETRIES; ++attempt )); do
      if [[ -f "${DONE_SENTINEL}" ]]; then
        echo "[mtbf_guard] ${DONE_SENTINEL} already committed. Done!"
        exit 0
      fi
      OUT=$(sbatch --parsable "${EXTRA_ARGS[@]}" "${SBATCH_SCRIPT}")
      JOB_ID="${OUT%%;*}"
      echo "[mtbf_guard] Attempt ${attempt}/${MAX_RETRIES}: submitted JobID=${JOB_ID} ($(date -Is))"

      while squeue -h -j "${JOB_ID}" 2>/dev/null | grep -q .; do
        sleep "${POLL_SEC}"
      done

      if [[ -f "${DONE_SENTINEL}" ]]; then
        echo "[mtbf_guard] JobID=${JOB_ID} committed ${DONE_SENTINEL}! Completed cleanly ($(date -Is))."
        exit 0
      fi

      STATE=$(sacct -n -X -j "${JOB_ID}" -o State 2>/dev/null | head -n 1 | awk '{print $1}' || echo "UNKNOWN")
      echo "[mtbf_guard] Attempt ${attempt}/${MAX_RETRIES} (JobID=${JOB_ID}) exited without DONE.ok (state=${STATE})."
      if (( attempt < MAX_RETRIES )); then
        echo "[mtbf_guard] Resubmitting --resume job in 15s..."
        sleep 15
      fi
    done

    echo "[mtbf_guard] Exhausted ${MAX_RETRIES} attempts without ${DONE_SENTINEL}." >&2
    exit 1
    ;;

  *)
    usage
    ;;
esac
