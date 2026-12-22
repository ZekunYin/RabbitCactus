#!/bin/bash
#SBATCH -p v5_192
#SBATCH -N 8
#SBATCH --ntasks-per-node=1
#SBATCH -c 48
#SBATCH -J rc_bw_8n
#SBATCH -o /publicfs01/fs1-e/home/scfa6801/workspace/runs/birds10_nce_v10_avx512bw_8n384c/slurm_%j.log
#SBATCH -e /publicfs01/fs1-e/home/scfa6801/workspace/runs/birds10_nce_v10_avx512bw_8n384c/slurm_%j.log

set -euo pipefail
source /public1/soft/modules/module.sh
module load gcc/12.2 mpi/intel/2022.1
export I_MPI_CC=gcc
export I_MPI_CXX=g++
export I_MPI_PMI_LIBRARY=/opt/slurm/slurm/lib/libpmi2.so
export I_MPI_PIN=0
export RC_CONS_TIMING=1

REPO="/publicfs01/fs1-e/home/scfa6801/workspace/rabbit-cactus"
SEQFILE="/publicfs01/fs1-e/home/scfa6801/workspace/data/birds10/birds10.txt"
OUTROOT="/publicfs01/fs1-e/home/scfa6801/workspace/runs/birds10_nce_v10_avx512bw_8n384c"
WORK="$OUTROOT/work"
HAL="$OUTROOT/outputs/birds10.hal"
MAF="$OUTROOT/outputs/chicken.maf.gz"
GOLD_HAL_SHA="04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4"
GOLD_MAF_SHA="c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c"

rm -rf "$WORK" "$HAL" "$MAF"
mkdir -p "$WORK" "$OUTROOT/outputs"

ZMM_CNT=$(objdump -d "$REPO/components/lastz/fast_cli_bridge.o" 2>/dev/null | grep -c zmm || true)
echo "=== [RabbitCactus-MPI v10 Pure-AVX512BW+P15(zmm=${ZMM_CNT}) + CritPathSticky + Tail48C + ZeroCopyNUMA | nc-e 8N x 48C = 384C] ==="
echo "Start    : $(date -Is)"
echo "JobID    : ${SLURM_JOB_ID:-unknown}"
echo "Nodes    : ${SLURM_NODELIST:-unknown}"
df -h /dev/shm "$OUTROOT" | head -n 4

T0=$(date +%s)
/usr/bin/time -v -o "$OUTROOT/01_align_mpi.time.txt" \
  srun -N 8 -n 8 --ntasks-per-node=1 -c 48 --mpi=pmi2 \
  "$REPO/bin/rabbit-cactus-mpi" "$WORK/js-align" "$SEQFILE" "$HAL" \
  --workDir "$WORK" --maxCores 48 --consCores 48 --validate \
  --logFile "$OUTROOT/01_align_mpi.log"
T1=$(date +%s)

echo "=== [Stage 1 Align-MPI Done in $((T1 - T0))s | Starting Stage 2 hal2maf-mpi] ==="
/usr/bin/time -v -o "$OUTROOT/02_maf_mpi.time.txt" \
  srun -N 8 -n 8 --ntasks-per-node=1 -c 48 --mpi=pmi2 \
  "$REPO/bin/rabbit-cactus-hal2maf-mpi" "$WORK/js-maf" "$HAL" "$MAF" \
  --maxCores 48 --refGenome galGal6 --noAncestors --outType norm \
  --chunkSize 1000000 --batchCount 12 \
  --logFile "$OUTROOT/02_maf_mpi.log"
T2=$(date +%s)

SHM_LEAKS=$(srun -N 8 -n 8 --ntasks-per-node=1 bash -c "ls -d /dev/shm/rc_* 2>/dev/null | wc -l" | awk "{s+=\$1} END {print s+0}")
srun -N 8 -n 8 --ntasks-per-node=1 bash -c "rm -rf /dev/shm/rc_* 2>/dev/null || true"
rm -rf "$WORK"

HAL_SHA=$(sha256sum "$HAL" | awk "{print \$1}")
MAF_SHA=$(sha256sum "$MAF" | awk "{print \$1}")
HAL_BYTES=$(stat -c "%s" "$HAL")
MAF_BYTES=$(stat -c "%s" "$MAF")

{
  echo "label=v10_avx512bw_p15_nce_8n384c"
  echo "commit=3ca8a14"
  echo "cluster=nc-e (8x [2x Xeon Platinum 8163 48C] = 384C physical, no-SMT, AVX512BW+P15 zmm=${ZMM_CNT}+CritPathSticky+Tail48C+ZeroCopyNUMA)"
  echo "job_id=${SLURM_JOB_ID:-unknown}"
  echo "nodes=${SLURM_NODELIST:-unknown}"
  echo "align_sec=$((T1 - T0))"
  echo "maf_sec=$((T2 - T1))"
  echo "total_sec=$((T2 - T0))"
  echo "shm_leaks=${SHM_LEAKS}"
  echo "hal_bytes=${HAL_BYTES}"
  echo "maf_bytes=${MAF_BYTES}"
  echo "hal_sha256=${HAL_SHA} exact=$([ "$HAL_SHA" = "$GOLD_HAL_SHA" ] && echo true || echo false)"
  echo "maf_sha256=${MAF_SHA} exact=$([ "$MAF_SHA" = "$GOLD_MAF_SHA" ] && echo true || echo false)"
} | tee "$OUTROOT/summary.txt"

test "$HAL_SHA" = "$GOLD_HAL_SHA"
test "$MAF_SHA" = "$GOLD_MAF_SHA"
echo "=== [ALL DONE — 100% Mode 1A BIT-EXACT] $(date -Is) ==="
