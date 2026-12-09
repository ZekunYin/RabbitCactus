#!/usr/bin/env bash
# Fixed 4-case Mode 1A microbenchmark + SHA-256 gate + optional G0 stats / perf profiler for RabbitLastz (v5 -> v6/v7).
# Usage:
#   ./bench_micro.sh [RABBITLASTZ_BIN] [--stats] [--perf] [--record-golden] [--out-dir DIR]
# Environment overrides:
#   BENCH_FIXTURE_DIR  (default: $HOME/workspace/rabbit-cactus-fixtures/v6_microbench)
#   BENCH_CPUSET       (default on 144-CPU p3: "0-17,72-89" = 18C/36T-SMT half-socket matching v5 dualSub=2)
#   BENCH_THREADS      (default: 36 on p3, or nproc)
#   BENCH_FORCE=1      (bypass idle load check)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [[ -f "$SCRIPT_DIR/Makefile" && -d "$SCRIPT_DIR/components/lastz" ]]; then
  REPO_ROOT="$SCRIPT_DIR"
else
  REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
fi

BIN="$REPO_ROOT/bin/rabbitlastz"
DO_STATS=0
DO_PERF=0
RECORD_GOLDEN=0
OUT_DIR=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --stats)         DO_STATS=1; shift ;;
    --perf)          DO_PERF=1; shift ;;
    --record-golden) RECORD_GOLDEN=1; shift ;;
    --out-dir)       OUT_DIR="$2"; shift 2 ;;
    -h|--help)
      sed -n '2,10p' "${BASH_SOURCE[0]}"
      exit 0
      ;;
    *)
      BIN="$1"; shift ;;
  esac
done

if [[ ! -x "$BIN" ]]; then
  echo "[ERROR] rabbitlastz binary not executable: $BIN" >&2
  exit 2
fi
BIN="$(cd "$(dirname "$BIN")" && pwd)/$(basename "$BIN")"

# 1. Idle safety gate (rule #5: never run benchmarks if another benchmark is active on the node)
if [[ "${BENCH_FORCE:-0}" != "1" ]]; then
  ACTIVE_CPUS="$(python3 - << 'PY'
import time
def snap():
    tot, idle = 0, 0
    with open("/proc/stat") as f:
        for ln in f:
            if ln.startswith("cpu "):
                vals = [int(x) for x in ln.split()[1:]]
                tot = sum(vals)
                idle = vals[3] + (vals[4] if len(vals) > 4 else 0)
                break
    return tot, idle
t0, i0 = snap()
time.sleep(0.25)
t1, i1 = snap()
dt = max(1, t1 - t0)
busy_frac = max(0.0, 1.0 - float(i1 - i0) / float(dt))
import os
print("{:.2f}".format(busy_frac * (os.cpu_count() or 1)))
PY
)"
  BUSY="$(awk -v c="$ACTIVE_CPUS" 'BEGIN { print (c > 4.0) ? 1 : 0 }')"
  if [[ "$BUSY" == "1" ]]; then
    echo "[ERROR] Host currently has ~${ACTIVE_CPUS} active busy CPUs (> 4.0); aborting microbenchmark to avoid interference (set BENCH_FORCE=1 to override)." >&2
    exit 3
  fi
fi

# 2. Topology-aware default pinning (p3 half-socket 18C/36T-SMT = 0-17,72-89)
NPROC_ALL="$(nproc)"
if [[ -z "${BENCH_CPUSET:-}" ]]; then
  if [[ "$NPROC_ALL" -ge 144 ]]; then
    BENCH_CPUSET="0-17,72-89"
    BENCH_THREADS="${BENCH_THREADS:-36}"
  elif [[ "$NPROC_ALL" -ge 36 ]]; then
    BENCH_CPUSET="0-35"
    BENCH_THREADS="${BENCH_THREADS:-36}"
  else
    BENCH_CPUSET="0-$((NPROC_ALL - 1))"
    BENCH_THREADS="${BENCH_THREADS:-$NPROC_ALL}"
  fi
else
  BENCH_THREADS="${BENCH_THREADS:-36}"
fi

FIX_DIR="${BENCH_FIXTURE_DIR:-$HOME/workspace/rabbit-cactus-fixtures/v6_microbench}"
GOLDEN_TSV="$REPO_ROOT/tests/fixtures/v5_microbench_golden_sha256.tsv"

# 3. Provision deterministic 4-case fixtures on p3 if not yet staged
P3_CHUNKS="/home/user_home/yzk/workspace/cactus-birds-p3-20261126/pilots/full-chunks"
if [[ ! -f "$FIX_DIR/READY" ]]; then
  if [[ ! -d "$P3_CHUNKS" ]]; then
    echo "[ERROR] Fixture dir $FIX_DIR missing and $P3_CHUNKS not found on this host." >&2
    exit 4
  fi
  echo "[setup] Provisioning 4 fixed 10-Bird microbenchmark inputs in $FIX_DIR ..." >&2
  mkdir -p "$FIX_DIR"
  ln -sfn "$P3_CHUNKS/galGal6_cotJap2/galGal6_0.fa" "$FIX_DIR/galGal6_0.fa"
  ln -sfn "$P3_CHUNKS/galGal6_cotJap2/cotJap2_0.fa" "$FIX_DIR/cotJap2_0.fa"
  ln -sfn "$P3_CHUNKS/aquChr2_Anc3/aquChr2_3.fa"    "$FIX_DIR/aquChr2_3.fa"
  ln -sfn "$P3_CHUNKS/aquChr2_Anc3/Anc3_5.fa"       "$FIX_DIR/Anc3_5.fa"
  ln -sfn "$P3_CHUNKS/melGal5_galGal6/galGal6_9.fa" "$FIX_DIR/galGal6_9.fa"

  # Deterministically build (c) real trimIngroups multi-record batch from galGal6_0 vs cotJap2_0
  PAFFY="$REPO_ROOT/bin/rabbit-paffy"
  FAFFY="$REPO_ROOT/bin/rabbit-faffy"
  TMP_SETUP="$(mktemp -d "${TMPDIR:-/tmp}/rc_v6_fix_XXXXXX")"
  trap 'rm -rf "$TMP_SETUP"' EXIT
  taskset -c "$BENCH_CPUSET" "$BIN" \
    "$FIX_DIR/cotJap2_0.fa[multiple][nameparse=darkspace]" \
    "$FIX_DIR/galGal6_0.fa[nameparse=darkspace]" \
    --format=paf:wfmash --step=4 --ambiguous=iupac,100,100 --ydrop=3500 --hspthresh=2800 --queryhspbest=300000 \
    -t "$BENCH_THREADS" > "$TMP_SETUP/raw.paf"
  "$PAFFY" chain < "$TMP_SETUP/raw.paf" | "$PAFFY" tile | "$PAFFY" trim > "$TMP_SETUP/trimmed.paf"
  "$PAFFY" to_bed --excludeAligned --binary --minSize 100 -i "$TMP_SETUP/trimmed.paf" \
    --queryFastaFile "$FIX_DIR/galGal6_0.fa" --logLevel CRITICAL > "$TMP_SETUP/unaligned.bed"
  "$FAFFY" extract -i "$TMP_SETUP/unaligned.bed" "$FIX_DIR/galGal6_0.fa" \
    --flank 100 --logLevel CRITICAL > "$FIX_DIR/galGal6_0_trim_queries.fa"
  rm -rf "$TMP_SETUP"
  trap - EXIT
  sha256sum "$FIX_DIR/galGal6_0.fa" "$FIX_DIR/cotJap2_0.fa" \
            "$FIX_DIR/aquChr2_3.fa" "$FIX_DIR/Anc3_5.fa" \
            "$FIX_DIR/galGal6_9.fa" "$FIX_DIR/galGal6_0_trim_queries.fa" > "$FIX_DIR/inputs.sha256"
  touch "$FIX_DIR/READY"
fi

if [[ -z "$OUT_DIR" ]]; then
  OUT_DIR="$(mktemp -d "${TMPDIR:-/tmp}/rc_bench_micro_XXXXXX")"
  CLEAN_OUT=1
else
  mkdir -p "$OUT_DIR"
  CLEAN_OUT=0
fi
cleanup_bench() {
  if [[ "${CLEAN_OUT:-0}" == "1" ]]; then
    rm -rf "$OUT_DIR"
  fi
}
trap cleanup_bench EXIT

declare -A GOLDEN_MAP
if [[ -f "$GOLDEN_TSV" && "$RECORD_GOLDEN" == "0" ]]; then
  while IFS=$'\t' read -r cname csha cbytes; do
    [[ -z "$cname" || "$cname" =~ ^# ]] && continue
    GOLDEN_MAP["$cname"]="$csha"
  done < "$GOLDEN_TSV"
fi

STD_S1="--format=paf:wfmash --step=1 --ambiguous=iupac,100,100 --ydrop=4000 --hspthresh=2200 --gappedthresh=2400 --queryhspbest=300000"

CASES=(
  "a_close_homolog"
  "b_distant_outgroup"
  "c_trim_ingroups"
  "d_self_mode"
)

echo "=== RabbitCactus Mode 1A Microbenchmark Suite ==="
echo "    Binary  : $BIN"
echo "    Cpuset  : $BENCH_CPUSET (threads=$BENCH_THREADS)"
echo "    Fixtures: $FIX_DIR"
echo "    OutDir  : $OUT_DIR (stats=$DO_STATS, perf=$DO_PERF)"
echo ""
printf "%-20s | %8s | %9s | %7s | %9s | %8s | %11s | %-16s | %s\n" \
  "Case" "Wall(s)" "User(s)" "Sys(s)" "Core(s)" "RSS(MiB)" "PAF(Bytes)" "SHA256[:16]" "Gate"
printf "%s\n" "---------------------+----------+-----------+---------+-----------+----------+-------------+------------------+--------"

if [[ "$RECORD_GOLDEN" == "1" ]]; then
  mkdir -p "$(dirname "$GOLDEN_TSV")"
  printf "# case\tsha256\tpaf_bytes\n" > "$GOLDEN_TSV"
fi

FAILURES=0
TOT_WALL="0.0"
TOT_CORE="0.0"

for CASE in "${CASES[@]}"; do
  case "$CASE" in
    a_close_homolog)
      CMD_ARGS=("$FIX_DIR/galGal6_0.fa[multiple][nameparse=darkspace]" "$FIX_DIR/cotJap2_0.fa[nameparse=darkspace]" $STD_S1 -t "$BENCH_THREADS")
      ;;
    b_distant_outgroup)
      CMD_ARGS=("$FIX_DIR/aquChr2_3.fa[multiple][nameparse=darkspace]" "$FIX_DIR/Anc3_5.fa[nameparse=darkspace]" $STD_S1 -t "$BENCH_THREADS")
      ;;
    c_trim_ingroups)
      CMD_ARGS=("$FIX_DIR/aquChr2_3.fa[multiple][nameparse=darkspace]" "$FIX_DIR/galGal6_0_trim_queries.fa[nameparse=darkspace]" $STD_S1 -t "$BENCH_THREADS")
      ;;
    d_self_mode)
      CMD_ARGS=("$FIX_DIR/galGal6_9.fa[multiple][nameparse=darkspace]" --self $STD_S1 -t "$BENCH_THREADS")
      ;;
  esac

  PAF_OUT="$OUT_DIR/${CASE}.paf"
  ERR_OUT="$OUT_DIR/${CASE}.stderr.txt"
  TIME_OUT="$OUT_DIR/${CASE}.time.txt"

  ENV_VARS=("RABBITLASTZ_SHM_CACHE=${RABBITLASTZ_SHM_CACHE:-0}" "RABBITLASTZ_PROFILE=${RABBITLASTZ_PROFILE:-1}")
  if [[ "$DO_STATS" == "1" ]]; then
    ENV_VARS+=("RABBITLASTZ_STATS=1")
  fi

  if [[ "$DO_PERF" == "1" ]] && command -v perf >/dev/null 2>&1; then
    PERF_STAT_OUT="$OUT_DIR/${CASE}.perf_stat.txt"
    PERF_DATA_OUT="$OUT_DIR/${CASE}.perf.data"
    PERF_REP_OUT="$OUT_DIR/${CASE}.perf_report.txt"
    env "${ENV_VARS[@]}" taskset -c "$BENCH_CPUSET" \
      perf stat -o "$PERF_STAT_OUT" \
      -e task-clock,context-switches,cycles,instructions,branches,branch-misses,L1-dcache-loads,L1-dcache-load-misses,LLC-loads,LLC-load-misses,dTLB-loads,dTLB-load-misses,iTLB-load-misses \
      /usr/bin/time -v -o "$TIME_OUT" \
      "$BIN" "${CMD_ARGS[@]}" > "$PAF_OUT" 2> "$ERR_OUT"
    # Second pass: lightweight symbol+IPC sampling when perf record is permitted
    if perf record -F 999 -e cycles,instructions -o "$PERF_DATA_OUT" -- \
         taskset -c "$BENCH_CPUSET" "$BIN" "${CMD_ARGS[@]}" >/dev/null 2>/dev/null; then
      perf report --stdio --no-children -i "$PERF_DATA_OUT" | head -n 65 > "$PERF_REP_OUT" 2>/dev/null || true
      rm -f "$PERF_DATA_OUT"
    fi
  else
    env "${ENV_VARS[@]}" taskset -c "$BENCH_CPUSET" \
      /usr/bin/time -v -o "$TIME_OUT" \
      "$BIN" "${CMD_ARGS[@]}" > "$PAF_OUT" 2> "$ERR_OUT"
  fi

  SHA="$(sha256sum "$PAF_OUT" | awk '{print $1}')"
  BYTES="$(stat -c '%s' "$PAF_OUT")"

  USER_S="$(awk -F': ' '/User time \(seconds\)/ {print $2}' "$TIME_OUT")"
  SYS_S="$(awk -F': ' '/System time \(seconds\)/ {print $2}' "$TIME_OUT")"
  ELAPSED_RAW="$(awk -F': ' '/Elapsed \(wall clock\) time/ {print $2}' "$TIME_OUT")"
  RSS_KIB="$(awk -F': ' '/Maximum resident set size/ {print $2}' "$TIME_OUT")"

  WALL_S="$(awk -v e="$ELAPSED_RAW" 'BEGIN {
    n = split(e, a, ":");
    if (n == 3) printf "%.3f", a[1]*3600 + a[2]*60 + a[3];
    else if (n == 2) printf "%.3f", a[1]*60 + a[2];
    else printf "%.3f", a[1];
  }')"
  CORE_S="$(awk -v u="$USER_S" -v s="$SYS_S" 'BEGIN { printf "%.2f", u + s }')"
  RSS_MIB="$(awk -v r="$RSS_KIB" 'BEGIN { printf "%.1f", r / 1024.0 }')"

  TOT_WALL="$(awk -v a="$TOT_WALL" -v b="$WALL_S" 'BEGIN { printf "%.3f", a + b }')"
  TOT_CORE="$(awk -v a="$TOT_CORE" -v b="$CORE_S" 'BEGIN { printf "%.2f", a + b }')"

  GATE="RECORDED"
  if [[ "$RECORD_GOLDEN" == "1" ]]; then
    printf "%s\t%s\t%s\n" "$CASE" "$SHA" "$BYTES" >> "$GOLDEN_TSV"
  elif [[ -n "${GOLDEN_MAP[$CASE]:-}" ]]; then
    if [[ "$SHA" == "${GOLDEN_MAP[$CASE]}" ]]; then
      GATE="EXACT_OK"
    else
      GATE="MISMATCH!"
      FAILURES=$((FAILURES + 1))
    fi
  else
    GATE="NO_GOLDEN"
  fi

  printf "%-20s | %8s | %9s | %7s | %9s | %8s | %11s | %-16s | %s\n" \
    "$CASE" "$WALL_S" "$USER_S" "$SYS_S" "$CORE_S" "$RSS_MIB" "$BYTES" "${SHA:0:16}" "$GATE"
done

printf "%s\n" "---------------------+----------+-----------+---------+-----------+----------+-------------+------------------+--------"
printf "%-20s | %8s | %9s | %7s | %9s | %8s | %11s | %-16s | %s\n" \
  "TOTAL (4 cases)" "$TOT_WALL" "-" "-" "$TOT_CORE" "-" "-" "-" "$([[ $FAILURES -eq 0 ]] && echo PASS || echo FAIL)"

if [[ "$DO_STATS" == "1" ]]; then
  echo ""
  echo "=== G0 Instrumentation Metrics (RABBITLASTZ_STATS=1) ==="
  for CASE in "${CASES[@]}"; do
    echo "[$CASE]"
    grep '\[M::rabbitlastz_g0_stats\]' "$OUT_DIR/${CASE}.stderr.txt" || true
  done
fi

if [[ "$FAILURES" -ne 0 ]]; then
  echo "[FATAL] $FAILURES microbenchmark SHA-256 check(s) FAILED against v5 golden baseline!" >&2
  exit 1
fi
