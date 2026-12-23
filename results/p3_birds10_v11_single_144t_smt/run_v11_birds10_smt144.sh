#!/usr/bin/env bash
set -euo pipefail

BASE="/home/user_home/yzk/workspace/rc_v11_p3_smt144_bench"
SRC="$BASE/src"
RUN="$BASE/run"
SEQ="/home/user_home/yzk/workspace/cactus-birds-p3-20261126/data/birds10.txt"

GOLD_HAL_SHA="04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4"
GOLD_MAF_SHA="c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c"

mkdir -p "$RUN/work" "$RUN/outputs"
echo $$ > "$RUN/runner.pid"

export RC_CONS_TIMING=1
export RC_LASTZ_SMT=1
export RC_BAR_SMT=0
unset RC_ENABLE_SMT || true

echo "=== [RabbitCactus v11 Mode 1A 10-Bird Single-Node 144T LASTZ-SMT] start $(date -Iseconds) tag v11 (b8ae56c) ==="
echo "host=$(hostname) cpus=$(nproc) RC_LASTZ_SMT=$RC_LASTZ_SMT RC_BAR_SMT=$RC_BAR_SMT"

T0=$(date +%s)
/usr/bin/time -v -o "$RUN/01_align.time.txt" \
  "$SRC/bin/rabbit-cactus" \
  "$RUN/work/js-align" \
  "$SEQ" \
  "$RUN/outputs/birds10.hal" \
  --workDir "$RUN/work" \
  --maxCores 72 --consCores 72 --validate \
  --logFile "$RUN/01_align.log"
T1=$(date +%s)
ALIGN_SEC=$((T1 - T0))

/usr/bin/time -v -o "$RUN/02_maf.time.txt" \
  "$SRC/bin/rabbit-cactus-hal2maf" \
  "$RUN/work/js-maf" \
  "$RUN/outputs/birds10.hal" \
  "$RUN/outputs/chicken.maf.gz" \
  --maxCores 72 --refGenome galGal6 --noAncestors \
  --outType norm --chunkSize 1000000 --batchCount 12 \
  --logFile "$RUN/02_maf.log"
T2=$(date +%s)
MAF_SEC=$((T2 - T1))
TOTAL_SEC=$((T2 - T0))

HAL_SHA=$(sha256sum "$RUN/outputs/birds10.hal" | awk "{print \$1}")
MAF_SHA=$(sha256sum "$RUN/outputs/chicken.maf.gz" | awk "{print \$1}")
HAL_BYTES=$(stat -c %s "$RUN/outputs/birds10.hal")
MAF_BYTES=$(stat -c %s "$RUN/outputs/chicken.maf.gz")
HAL_EXACT=$([ "$HAL_SHA" = "$GOLD_HAL_SHA" ] && echo true || echo false)
MAF_EXACT=$([ "$MAF_SHA" = "$GOLD_MAF_SHA" ] && echo true || echo false)
SHM_LEAKS=$(find /dev/shm -maxdepth 1 \( -name "rc_*" -o -name "rabbit*" -o -name "cactus*" \) 2>/dev/null | wc -l)

ALIGN_WALL=$(grep "Elapsed (wall clock)" "$RUN/01_align.time.txt" | awk "{print \$NF}")
MAF_WALL=$(grep "Elapsed (wall clock)" "$RUN/02_maf.time.txt" | awk "{print \$NF}")

cat > "$RUN/summary.txt" << SUMMARY
label=v11_p3_single_144t_lastz_smt
commit=b8ae56c
tag=v11
host=p3 (2x Xeon Platinum 8373C 72C/144T, RC_LASTZ_SMT=1 RC_BAR_SMT=0, GCC 14.2 zmm=4974)
align_sec=$ALIGN_SEC
maf_sec=$MAF_SEC
total_sec=$TOTAL_SEC
align_wall=$ALIGN_WALL
maf_wall=$MAF_WALL
hal_bytes=$HAL_BYTES
maf_bytes=$MAF_BYTES
hal_sha256=$HAL_SHA exact=$HAL_EXACT
maf_sha256=$MAF_SHA exact=$MAF_EXACT
shm_leaks=$SHM_LEAKS
finished=$(date -Iseconds)
SUMMARY

cat "$RUN/summary.txt"
echo "=== DONE $(date -Iseconds) ==="
