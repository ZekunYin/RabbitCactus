#!/bin/bash
# Production B10K Slurm Template — nc-e (Intel Xeon Platinum 8163, 48C / 187 GiB per node, no-SMT)
#
# Features (Phase 3.2 MTBF Fault-Tolerance + Mode 1A Zero-Leak Guarantee):
#   - Default `--resume --shardSubtrees --noMonolithicHal` (O(1) single-open `manifest.toc.zst`)
#   - `#SBATCH --requeue` + `#SBATCH --signal=B:TERM@120` for automatic node-failure recovery
#   - Per-node `/dev/shm/rc_*` pre-launch & EXIT cleanup (catches uncaptured SIGKILL residue)
#   - Auto-enables `--dedicatedCoord` at >= 64 ranks (overridable via `DEDICATED_COORD=0|1`)
#   - Optional Stage 2 distributed `rabbit-cactus-hal2maf-mpi` export when `REF_GENOME` is set
#
# Quick submit example:
#   sbatch --nodes=8 \
#     --export=ALL,SEQFILE=/path/to/seqfile.txt,OUTROOT=/path/to/run_dir,REF_GENOME=galGal6 \
#     scripts/slurm/run_b10k_nce.sbatch
#
#SBATCH -p v5_192
#SBATCH -N 8
#SBATCH --ntasks-per-node=1
#SBATCH -c 48
#SBATCH --requeue
#SBATCH --signal=B:TERM@120
#SBATCH -J rc_b10k_nce
#SBATCH -o rc_b10k_nce_%j.log
#SBATCH -e rc_b10k_nce_%j.log

set -euo pipefail

# --- Cluster Toolchain (nc-e: GCC 12.2 + Intel MPI 2022.1 via Slurm PMI2) ---
source /public1/soft/modules/module.sh
module load gcc/12.2 mpi/intel/2022.1
export I_MPI_CC=gcc
export I_MPI_CXX=g++
export I_MPI_PMI_LIBRARY=/opt/slurm/slurm/lib/libpmi2.so
export I_MPI_PIN=0
export RC_CONS_TIMING="${RC_CONS_TIMING:-1}"

# --- Configurable Run Parameters ---
REPO="${REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." 2>/dev/null && pwd || echo "${SLURM_SUBMIT_DIR}")}"
SEQFILE="${SEQFILE:?Set SEQFILE=/path/to/seqfile.txt}"
OUTROOT="${OUTROOT:?Set OUTROOT=/path/to/output_root}"
WORK="${WORK:-${OUTROOT}/work}"
SHARDS="${SHARDS:-${OUTROOT}/outputs/shards}"
HAL="${HAL:-${OUTROOT}/outputs/alignment.hal}"
MONOLITHIC_HAL="${MONOLITHIC_HAL:-0}"     # 0 = B10K sharded CHAL (recommended >=64 genomes); 1 = also emit monolithic HAL
VALIDATE_HAL="${VALIDATE_HAL:-0}"         # 1 = run distributed leaf validation
CONFIG_FILE="${CONFIG_FILE:-}"            # optional custom Cactus XML
REF_GENOME="${REF_GENOME:-}"              # optional: if set, run Stage 2 hal2maf-mpi
MAF_OUT="${MAF_OUT:-${OUTROOT}/outputs/${REF_GENOME:-ref}.maf.gz}"
MAF_PER_CHROM="${MAF_PER_CHROM:-0}"       # 1 = write per-chromosome .maf.gz directory (recommended for B10K)
DEDICATED_COORD="${DEDICATED_COORD:-auto}"
MAX_CORES="${MAX_CORES:-${SLURM_CPUS_PER_TASK:-48}}"
CONS_CORES="${CONS_CORES:-${MAX_CORES}}"
NTASKS="${SLURM_NTASKS:-${SLURM_JOB_NUM_NODES:-1}}"
NNODES="${SLURM_JOB_NUM_NODES:-1}"
NTASKS_PER_NODE="${SLURM_NTASKS_PER_NODE:-1}"

# Strip Slurm's "(xN)" suffix from SLURM_NTASKS_PER_NODE if present
NTASKS_PER_NODE="${NTASKS_PER_NODE%%(*}"

mkdir -p "${OUTROOT}/outputs" "${WORK}" "${SHARDS}"

DONE_SENTINEL="${OUTROOT}/DONE.ok"
if [[ -f "${DONE_SENTINEL}" ]]; then
  echo "[rc_b10k_nce] Run already finalized (${DONE_SENTINEL} exists); exiting 0."
  exit 0
fi

# --- Per-Node /dev/shm Hygiene (recovers stale tmp dirs from prior SIGKILL/node crashes) ---
cleanup_shm() {
  srun --nodes="${NNODES}" --ntasks="${NNODES}" --ntasks-per-node=1 --mpi=none \
    bash -c "rm -rf /dev/shm/rc_mpi_tmp_${USER}_* /dev/shm/rc_mpi_tmp_\$(id -u)_* /dev/shm/rc_lastz_* 2>/dev/null || true" \
    2>/dev/null || true
}
trap cleanup_shm EXIT
cleanup_shm

# --- Build CLI Flags ---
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

echo "=== [RabbitCactus-MPI v10-B10K Production | nc-e] ==="
echo "Start       : $(date -Is)"
echo "JobID       : ${SLURM_JOB_ID:-local} (restart=${SLURM_RESTART_COUNT:-0})"
echo "Topology    : ${NNODES} nodes x ${NTASKS_PER_NODE} ranks/node (${NTASKS} ranks, ${MAX_CORES}C/rank)"
echo "Nodes       : ${SLURM_NODELIST:-localhost}"
echo "WorkDir     : ${WORK}"
echo "ShardsDir   : ${SHARDS} (monolithic=${MONOLITHIC_HAL})"
df -h /dev/shm "${OUTROOT}" | head -n 4

T0=$(date +%s)
srun -N "${NNODES}" -n "${NTASKS}" --ntasks-per-node="${NTASKS_PER_NODE}" -c "${MAX_CORES}" --mpi=pmi2 \
  "${REPO}/bin/rabbit-cactus-mpi" "${ALIGN_ARGS[@]}"
T1=$(date +%s)
echo "=== [Stage 1 Align-MPI Finished in $((T1 - T0))s] $(date -Is) ==="

# --- Optional Stage 2: Distributed hal2maf-mpi via single-open manifest.toc.zst ---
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
  srun -N "${NNODES}" -n "${NTASKS}" --ntasks-per-node="${NTASKS_PER_NODE}" -c "${MAX_CORES}" --mpi=pmi2 \
    "${REPO}/bin/rabbit-cactus-hal2maf-mpi" "${MAF_ARGS[@]}"
  T2=$(date +%s)
  echo "=== [Stage 2 hal2maf-mpi Finished in $((T2 - T1))s] $(date -Is) ==="
fi

SHM_LEAKS=$(srun --nodes="${NNODES}" --ntasks="${NNODES}" --ntasks-per-node=1 --mpi=none \
  bash -c 'ls -d /dev/shm/rc_* 2>/dev/null | wc -l' | awk '{s+=$1} END {print s+0}')

{
  echo "cluster=nc-e"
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
