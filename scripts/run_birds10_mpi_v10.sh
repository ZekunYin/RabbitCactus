#!/usr/bin/env bash
# 10-Bird Mode 1A whole-genome distributed benchmark on p3 (2 MPI processes x 1 NUMA socket = 72C/144T)
# verifying RabbitCactus-MPI v10 (B10K Two-Level Async DAG + Pre-MPI Zygote dualSub=2) vs single-node v9!
set -euo pipefail

LABEL="${1:-v10_mpi_np2}"
NP="${2:-2}"

source /etc/profile.d/modules.sh 2>/dev/null || true
source /opt/rh/gcc-toolset-14/enable
module load mpi/openmpi-x86_64
export LD_LIBRARY_PATH="/usr/lib64/openmpi/lib:${LD_LIBRARY_PATH:-}"
export OMPI_MCA_btl_vader_single_copy_mechanism=none
export RC_CONS_TIMING=1

BASE="$(cd "$(dirname "$0")/.." && pwd)"
OUTROOT="$BASE/results/p3_birds10_${LABEL}"
SEQFILE="/home/user_home/yzk/workspace/cactus-birds-p3-20261126/data/birds10.txt"
WORK="$OUTROOT/work"
HAL="$OUTROOT/outputs/birds10.hal"
MAF="$OUTROOT/outputs/chicken.maf.gz"
GOLD_HAL_SHA="04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4"
GOLD_MAF_SHA="c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c"

mkdir -p "$OUTROOT/outputs"
rm -rf "$WORK" "$HAL" "$MAF" "$OUTROOT/01_align_mpi.log" "$OUTROOT/02_maf_mpi.log"
exec > "$OUTROOT/live_console.log" 2>&1

echo "=== [RabbitCactus-MPI v10 B10K | p3 np=${NP} Dual-NUMA 10-Bird] ==="
echo "Start  : $(date -Is)"
echo "Host   : $(hostname)"
df -h /dev/shm "$OUTROOT" | head -n 3

# Background node-wide CPU & RabbitCactus process-tree RSS monitor (5s interval)
(
  echo "ts_sec,cpu_pct,rc_total_rss_mib,rc_num_procs,shm_used_mib" > "$OUTROOT/resource_trace.csv"
  prev_tot=0
  prev_idle=0
  while true; do
    read -r _ u n s id io irq sirq st _ < /proc/stat
    tot=$((u + n + s + id + io + irq + sirq + st))
    idle=$((id + io))
    if [ "$prev_tot" -gt 0 ] && [ "$tot" -gt "$prev_tot" ]; then
      dt=$((tot - prev_tot))
      di=$((idle - prev_idle))
      cpu_pct=$(awk -v dt="$dt" -v di="$di" 'BEGIN{printf "%.1f", 100.0*(dt-di)/dt}')
    else
      cpu_pct="0.0"
    fi
    prev_tot=$tot
    prev_idle=$idle
    rss_info=$(ps -eo rss=,comm= | awk '$2 ~ /^rabbit-/ {s+=$1; c++} END {printf "%.1f,%d", s/1024.0, c+0}')
    shm_mib=$(df -m /dev/shm | awk 'NR==2{print $3}')
    echo "$(date +%s),${cpu_pct},${rss_info},${shm_mib}" >> "$OUTROOT/resource_trace.csv"
    sleep 5
  done
) &
MON_PID=$!
trap 'kill "$MON_PID" 2>/dev/null || true' EXIT

T0=$(date +%s)
/usr/bin/time -v -o "$OUTROOT/01_align_mpi.time.txt" \
  /usr/lib64/openmpi/bin/mpirun --bind-to none -np "$NP" \
  "$BASE/bin/rabbit-cactus-mpi" "$WORK/js-align" "$SEQFILE" "$HAL" \
  --workDir "$WORK" --maxCores 72 --consCores 72 --validate \
  --logFile "$OUTROOT/01_align_mpi.log"
T1=$(date +%s)

echo "=== [Stage 1 Align-MPI Done in $((T1 - T0))s | Starting Stage 2 hal2maf-mpi] ==="
/usr/bin/time -v -o "$OUTROOT/02_maf_mpi.time.txt" \
  /usr/lib64/openmpi/bin/mpirun --bind-to none -np "$NP" \
  "$BASE/bin/rabbit-cactus-hal2maf-mpi" "$WORK/js-maf" "$HAL" "$MAF" \
  --maxCores 72 --refGenome galGal6 --noAncestors --outType norm \
  --chunkSize 1000000 --batchCount 12 --logFile "$OUTROOT/02_maf_mpi.log"
T2=$(date +%s)

kill "$MON_PID" 2>/dev/null || true
rm -rf "$WORK"

HAL_SHA=$(sha256sum "$HAL" | awk '{print $1}')
MAF_SHA=$(sha256sum "$MAF" | awk '{print $1}')
HAL_BYTES=$(stat -c "%s" "$HAL")
MAF_BYTES=$(stat -c "%s" "$MAF")
PEAK_RSS_MIB=$(awk -F, 'NR>1 && $3+0 > m {m=$3+0} END {printf "%.1f", m+0}' "$OUTROOT/resource_trace.csv")
AVG_CPU_PCT=$(awk -F, 'NR>2 {s+=$2+0; c++} END {printf "%.1f", (c>0 ? s/c : 0)}' "$OUTROOT/resource_trace.csv")
SHM_LEAKS=$(ls -d /dev/shm/rc_* 2>/dev/null | wc -l || true)

{
  echo "label=${LABEL}"
  echo "np=${NP}"
  echo "align_sec=$((T1 - T0))"
  echo "maf_sec=$((T2 - T1))"
  echo "total_sec=$((T2 - T0))"
  echo "avg_cpu_pct=${AVG_CPU_PCT}"
  echo "peak_combined_rss_mib=${PEAK_RSS_MIB}"
  echo "shm_leaks=${SHM_LEAKS}"
  echo "hal_bytes=${HAL_BYTES}"
  echo "maf_bytes=${MAF_BYTES}"
  echo "hal_sha256=${HAL_SHA} exact=$([ "$HAL_SHA" = "$GOLD_HAL_SHA" ] && echo true || echo false)"
  echo "maf_sha256=${MAF_SHA} exact=$([ "$MAF_SHA" = "$GOLD_MAF_SHA" ] && echo true || echo false)"
} | tee "$OUTROOT/summary.txt"

if [ "$HAL_SHA" != "$GOLD_HAL_SHA" ] || [ "$MAF_SHA" != "$GOLD_MAF_SHA" ]; then
  echo "ERROR: Mode 1A SHA-256 MISMATCH!"
  exit 1
fi
echo "=== [ALL DONE — 100% Mode 1A BIT-EXACT] $(date -Is) ==="
