#!/bin/bash
# Production B10K Slurm Template — BSCC-M9 (AMD EPYC 256C, 768 GiB RAM per node; 597 nodes in amd_m9_768)
#
# Recommended topology on BSCC-M9 (256C / 768 GiB):
#   - 2 ranks/node x 128C (or 4 ranks/node x 64C for ultra-wide trees >= 1,000 genomes)
#   - Phase 1.3 per-node `consolidated` OOM guard (`RC_MPI_CONS_MEM_GIB=180` -> <=4 slots/node)
#   - Auto-enables `--dedicatedCoord` at >= 64 ranks
#   - Supports both `--mpi=pmix_v2` (default) and `--mpi=pmi2` (override via `SLURM_MPI_PLUGIN`)
#
# Quick submit example:
#   sbatch -p amd_m9_768 -N 16 --ntasks-per-node=2 -c 128 \
#     --export=ALL,SEQFILE=/path/to/seqfile.txt,OUTROOT=/path/to/run_dir,REF_GENOME=galGal6 \
#     scripts/slurm/run_b10k_bscc_m9.sbatch
#
#SBATCH -p amd_m9_768
#SBATCH -N 8
#SBATCH --ntasks-per-node=2
#SBATCH -c 128
#SBATCH --requeue
#SBATCH --signal=B:TERM@120
#SBATCH -J rc_b10k_m9
#SBATCH -o rc_b10k_m9_%j.log
#SBATCH -e rc_b10k_m9_%j.log

set -euo pipefail

# --- Cluster Toolchain (BSCC-M9: load user/site module snippet if provided) ---
# Override `M9_ENV_SCRIPT` or `M9_MODULES` if your MPI/GCC lives under /publicfs10/fs10-share/soft.
if [[ -n "${M9_ENV_SCRIPT:-}" && -f "${M9_ENV_SCRIPT}" ]]; then
  # shellcheck disable=SC1090
  source "${M9_ENV_SCRIPT}"
fi
if [[ -n "${M9_MODULES:-}" ]]; then
  # shellcheck disable=SC2086
  module load ${M9_MODULES}
fi
export OMPI_MCA_btl_vader_single_copy_mechanism=none
export RC_CONS_TIMING="${RC_CONS_TIMING:-1}"
export RC_MPI_CONS_MEM_GIB="${RC_MPI_CONS_MEM_GIB:-180}"
SLURM_MPI_PLUGIN="${SLURM_MPI_PLUGIN:-pmix_v2}"

# --- Configurable Run Parameters ---
REPO="${REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." 2>/dev/null && pwd || echo "${SLURM_SUBMIT_DIR}")}"
SEQFILE="${SEQFILE:?Set SEQFILE=/path/to/seqfile.txt}"
OUTROOT="${OUTROOT:?Set OUTROOT=/path/to/output_root}"
WORK="${WORK:-${OUTROOT}/work}"
SHARDS="${SHARDS:-${OUTROOT}/outputs/shards}"
HAL="${HAL:-${OUTROOT}/outputs/alignment.hal}"
MONOLITHIC_HAL="${MONOLITHIC_HAL:-0}"
VALIDATE_HAL="${VALIDATE_HAL:-0}"
CONFIG_FILE="${CONFIG_FILE:-}"
REF_GENOME="${REF_GENOME:-}"
MAF_OUT="${MAF_OUT:-${OUTROOT}/outputs/${REF_GENOME:-ref}.maf.gz}"
MAF_PER_CHROM="${MAF_PER_CHROM:-0}"
DEDICATED_COORD="${DEDICATED_COORD:-auto}"
MAX_CORES="${MAX_CORES:-${SLURM_CPUS_PER_TASK:-128}}"
CONS_CORES="${CONS_CORES:-${MAX_CORES}}"
NTASKS="${SLURM_NTASKS:-1}"
NNODES="${SLURM_JOB_NUM_NODES:-1}"
NTASKS_PER_NODE="${SLURM_NTASKS_PER_NODE:-2}"
NTASKS_PER_NODE="${NTASKS_PER_NODE%%(*}"

mkdir -p "${OUTROOT}/outputs" "${WORK}" "${SHARDS}"

DONE_SENTINEL="${OUTROOT}/DONE.ok"
if [[ -f "${DONE_SENTINEL}" ]]; then
  echo "[rc_b10k_m9] Run already finalized (${DONE_SENTINEL} exists); exiting 0."
  exit 0
fi

# --- Per-Node /dev/shm Hygiene ---
cleanup_shm() {
  srun --nodes="${NNODES}" --ntasks="${NNODES}" --ntasks-per-node=1 --mpi=none \
    bash -c "rm -rf /dev/shm/rc_mpi_tmp_${USER}_* /dev/shm/rc_mpi_tmp_\$(id -u)_* /dev/shm/rc_lastz_* 2>/dev/null || true" \
    2>/dev/null || true
}
trap cleanup_shm EXIT
cleanup_shm

ALIGN_ARGS=(
  "${WORK}/js-align"
  "${SEQFILE}"
  "${HAL}"
  --workDir "${WORK}"
  --shardSubtrees "${SHARDS}"
  --resume
  --maxCores "${MAX_CORES}"
  --consCores "${CONS_CORES}"
  --logFile "${OUTROOT}/01_align_mpi.log"
)

if [[ "${MONOLITHIC_HAL}" != "1" ]]; then
  ALIGN_ARGS+=(--noMonolithicHal)
fi
if [[ "${VALIDATE_HAL}" == "1" ]]; then
  ALIGN_ARGS+=(--validate)
fi
if [[ -n "${CONFIG_FILE}" ]]; then
  ALIGN_ARGS+=(--configFile "${CONFIG_FILE}")
fi
if [[ "${DEDICATED_COORD}" == "1" ]] || { [[ "${DEDICATED_COORD}" == "auto" ]] && (( NTASKS >= 64 )); }; then
  ALIGN_ARGS+=(--dedicatedCoord)
fi

echo "=== [RabbitCactus-MPI v10-B10K Production | BSCC-M9] ==="
echo "Start       : $(date -Is)"
echo "JobID       : ${SLURM_JOB_ID:-local} (restart=${SLURM_RESTART_COUNT:-0})"
echo "Topology    : ${NNODES} nodes x ${NTASKS_PER_NODE} ranks/node (${NTASKS} ranks, ${MAX_CORES}C/rank)"
echo "Nodes       : ${SLURM_NODELIST:-localhost}"
echo "WorkDir     : ${WORK}"
echo "ShardsDir   : ${SHARDS} (monolithic=${MONOLITHIC_HAL})"
df -h /dev/shm "${OUTROOT}" | head -n 4

T0=$(date +%s)
srun -N "${NNODES}" -n "${NTASKS}" --ntasks-per-node="${NTASKS_PER_NODE}" -c "${MAX_CORES}" --cpu-bind=none --mpi="${SLURM_MPI_PLUGIN}" \
  "${REPO}/bin/rabbit-cactus-mpi" "${ALIGN_ARGS[@]}"
T1=$(date +%s)
echo "=== [Stage 1 Align-MPI Finished in $((T1 - T0))s] $(date -Is) ==="

T2="${T1}"
if [[ -n "${REF_GENOME}" ]]; then
  MAF_INPUT="${SHARDS}"
  if [[ "${MONOLITHIC_HAL}" == "1" && -f "${HAL}" ]]; then
    MAF_INPUT="${HAL}"
  fi
  MAF_ARGS=(
    "${WORK}/js-maf"
    "${MAF_INPUT}"
    "${MAF_OUT}"
    --maxCores "${MAX_CORES}"
    --refGenome "${REF_GENOME}"
    --noAncestors
    --outType norm
    --chunkSize 1000000
    --batchCount 12
    --logFile "${OUTROOT}/02_maf_mpi.log"
  )
  if [[ "${MAF_PER_CHROM}" == "1" ]]; then
    MAF_ARGS+=(--perChromDir "${OUTROOT}/outputs/maf_per_chrom")
  fi
  echo "=== [Stage 2 hal2maf-mpi Starting | input=${MAF_INPUT} ref=${REF_GENOME}] ==="
  srun -N "${NNODES}" -n "${NTASKS}" --ntasks-per-node="${NTASKS_PER_NODE}" -c "${MAX_CORES}" --cpu-bind=none --mpi="${SLURM_MPI_PLUGIN}" \
    "${REPO}/bin/rabbit-cactus-hal2maf-mpi" "${MAF_ARGS[@]}"
  T2=$(date +%s)
  echo "=== [Stage 2 hal2maf-mpi Finished in $((T2 - T1))s] $(date -Is) ==="
fi

SHM_LEAKS=$(srun --nodes="${NNODES}" --ntasks="${NNODES}" --ntasks-per-node=1 --mpi=none \
  bash -c 'ls -d /dev/shm/rc_* 2>/dev/null | wc -l' | awk '{s+=$1} END {print s+0}')

{
  echo "cluster=bscc-m9"
  echo "job_id=${SLURM_JOB_ID:-local}"
  echo "restart_count=${SLURM_RESTART_COUNT:-0}"
  echo "nodes=${NNODES}"
  echo "ranks=${NTASKS}"
  echo "align_sec=$((T1 - T0))"
  echo "maf_sec=$((T2 - T1))"
  echo "total_sec=$((T2 - T0))"
  echo "shm_leaks=${SHM_LEAKS}"
  echo "completed_at=$(date -Is)"
} > "${DONE_SENTINEL}.tmp"
mv -f "${DONE_SENTINEL}.tmp" "${DONE_SENTINEL}"

cat "${DONE_SENTINEL}"
echo "=== [ALL DONE — Production Run Committed] $(date -Is) ==="
