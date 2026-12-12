#!/usr/bin/env bash
# 10-Bird Mode 1A whole-genome benchmark on p3 (72C/144T) with per-ancestor
# consolidated phase timing (RC_CONS_TIMING=1) and a node CPU utilization trace.
# Usage: scripts/run_birds10.sh <label> [extra rabbit-cactus args...]
set -euo pipefail
LABEL="${1:?usage: run_birds10.sh <label> [extra args]}"; shift || true
BASE="$(cd "$(dirname "$0")/.." && pwd)"
OUTROOT="$BASE/results/p3_birds10_${LABEL}"
SEQFILE="/home/user_home/yzk/workspace/cactus-birds-p3-20261126/data/birds10.txt"
REF_DIR="$BASE/results/p3_birds10_v7/outputs"
WORK="$OUTROOT/work"
HAL="$OUTROOT/outputs/birds10.hal"
MAF="$OUTROOT/outputs/chicken.maf.gz"
GOLD_HAL_SHA="04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4"
GOLD_MAF_SHA="c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c"

mkdir -p "$OUTROOT/outputs"
rm -rf "$WORK"
exec > "$OUTROOT/live_console.log" 2>&1
echo "=== [RabbitCactus ${LABEL} Mode 1A 10-Bird] start $(date -Is) commit $(git -C "$BASE" rev-parse --short HEAD) ==="

export RC_CONS_TIMING=1
python3 "$BASE/scripts/cpu_sampler.py" "$OUTROOT/cpu_trace.csv" 2 --pid-file "$OUTROOT/align.pid" &
SAMPLER=$!

/usr/bin/time -v -o "$OUTROOT/01_align.time.txt" \
  "$BASE/bin/rabbit-cactus" "$WORK/js-align" "$SEQFILE" "$HAL" \
  --workDir "$WORK" --maxCores 72 --consCores 72 --validate \
  --logFile "$OUTROOT/01_align.log" "$@" &
ALIGN=$!
echo "$ALIGN" > "$OUTROOT/align.pid"
wait "$ALIGN"

/usr/bin/time -v -o "$OUTROOT/02_maf.time.txt" \
  "$BASE/bin/rabbit-cactus-hal2maf" "$WORK/js-maf" "$HAL" "$MAF" \
  --maxCores 72 --refGenome galGal6 --noAncestors --outType norm \
  --chunkSize 1000000 --batchCount 12 --logFile "$OUTROOT/02_maf.log"
kill "$SAMPLER" 2>/dev/null || true
rm -rf "$WORK"

HAL_SHA=$(sha256sum "$HAL" | cut -d' ' -f1)
MAF_SHA=$(sha256sum "$MAF" | cut -d' ' -f1)
LEAKS=$(ls -d /dev/shm/rc_* 2>/dev/null | wc -l || true)
A_WALL=$(grep "Elapsed (wall clock)" "$OUTROOT/01_align.time.txt" | awk '{print $NF}')
M_WALL=$(grep "Elapsed (wall clock)" "$OUTROOT/02_maf.time.txt" | awk '{print $NF}')
{
  echo "label=${LABEL}"
  echo "align_wall=${A_WALL}"
  echo "maf_wall=${M_WALL}"
  echo "hal_sha256=${HAL_SHA} exact=$([ "$HAL_SHA" = "$GOLD_HAL_SHA" ] && echo true || echo false)"
  echo "maf_sha256=${MAF_SHA} exact=$([ "$MAF_SHA" = "$GOLD_MAF_SHA" ] && echo true || echo false)"
  echo "shm_leaks=${LEAKS}"
} | tee "$OUTROOT/summary.txt"
echo "=== [DONE] $(date -Is) ==="
