#!/usr/bin/env bash
# Phase 0.3 (Hardened): Native HPC Profile-Guided Optimization (PGO) build script for
# RabbitCactus / RabbitCactus-MPI (librc_lastz.a + rabbitlastz + rabbit-cactus + rabbit-cactus-mpi).
#
# CRITICAL SAFETY INVARIANTS (learned from GCC 12.2 Skylake-SP PGO audit):
#   1. MUST train BOTH `librc_lastz.a` library API (`rc_lastz_target_index_build` +
#      `rc_lastz_align_bpaf` on realistic large chunks, up to 90 Mbp) AND CLI `rabbitlastz`!
#      Training only CLI leaves library hot loops at 0 counts and causes GCC `-fprofile-use`
#      to compile `fast_cli_bridge.o` as cold code (collapsing AVX-512 zmm ops 668 -> 164!).
#   2. Mandatory two-stage acceptance gate before enabling PGO:
#        (a) `objdump -d components/lastz/fast_cli_bridge.o | grep -c zmm` >= 90% of clean -O3;
#        (b) Real library-API alignment wall-clock strictly faster than clean -O3 (`PGO_WALL < BASE_WALL`).
#      If EITHER gate fails, automatically falls back to clean `-O3 -march=native`!
#
# Usage (run on a target compute node so `-march=native` matches compute ISA!):
#   ./scripts/build_hpc_pgo.sh
#
# Optional environment overrides:
#   CC               C compiler for lastz (default: gcc if available on HPC, else auto)
#   CXX              C++ compiler for engine/paffy (default: g++)
#   MPICXX           MPI C++ wrapper (default: auto-detect mpicxx / mpiicpc)
#   JOBS             Parallel make jobs (default: nproc, capped at 36)
#   PGO_TRAIN_TGT    Optional real FASTA/.fa.gz target for PGO training (slices first PGO_TRAIN_BP bp)
#   PGO_TRAIN_QRY    Optional real FASTA/.fa.gz query for PGO training (slices first PGO_TRAIN_QRY_BP bp)
#   PGO_TRAIN_BP     Target slice bp when real genomes provided (default: 90000000 = 90 Mbp)
#   PGO_TRAIN_QRY_BP Query slice bp when real genomes provided (default: 20000000 = 20 Mbp)
#   PGO_THREADS      Threads for training & gate benchmark (default: min(24, nproc))
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$REPO_ROOT"

JOBS="${JOBS:-$(nproc 2>/dev/null || echo 8)}"
if [ "$JOBS" -gt 36 ]; then JOBS=36; fi

CC_BIN="${CC:-}"
if [ -z "$CC_BIN" ]; then
  if command -v gcc >/dev/null 2>&1; then
    CC_BIN="gcc"
  elif command -v clang >/dev/null 2>&1; then
    CC_BIN="clang"
  else
    echo "[ERROR] Neither gcc nor clang found in PATH" >&2
    exit 1
  fi
fi

CXX_BIN="${CXX:-g++}"
MPICXX_BIN="${MPICXX:-}"
if [ -z "$MPICXX_BIN" ]; then
  MPICXX_BIN="$(command -v mpicxx 2>/dev/null || command -v mpiicpc 2>/dev/null || true)"
fi

IS_CLANG=0
if "$CC_BIN" --version 2>&1 | grep -qi "clang"; then
  IS_CLANG=1
fi

PGO_THREADS="${PGO_THREADS:-$(nproc 2>/dev/null || echo 8)}"
if [ "$PGO_THREADS" -gt 24 ]; then PGO_THREADS=24; fi
PGO_TRAIN_BP="${PGO_TRAIN_BP:-90000000}"
PGO_TRAIN_QRY_BP="${PGO_TRAIN_QRY_BP:-20000000}"

PROF_DIR="$(mktemp -d "${TMPDIR:-/tmp}/rc_hpc_pgo.XXXXXX")"
trap 'rm -rf "$PROF_DIR"' EXIT

echo "=== [RabbitCactus HPC Native PGO Build (Library-API Trained + Vector/Perf Gated)] ==="
echo "Host    : $(hostname) ($(lscpu 2>/dev/null | awk -F: '/Model name/{gsub(/^ +/,"",$2); print $2; exit}'))"
echo "CC      : $CC_BIN ($("$CC_BIN" --version | head -n 1))"
echo "CXX     : $CXX_BIN ($("$CXX_BIN" --version | head -n 1))"
echo "MPICXX  : ${MPICXX_BIN:-<none>}"
echo "Jobs    : $JOBS | TrainThreads: $PGO_THREADS | ProfDir: $PROF_DIR"

# 1. Prepare realistic bird-like HOXD70 training & gate inputs
TGT_FA="$PROF_DIR/train_tgt.fa"
QRY_CLOSE_FA="$PROF_DIR/train_qry_close.fa"
QRY_DIST_FA="$PROF_DIR/train_qry_dist.fa"
TRAINER_C="$PROF_DIR/pgo_lib_trainer.c"

python3 - "$TGT_FA" "$QRY_CLOSE_FA" "$QRY_DIST_FA" "${PGO_TRAIN_TGT:-}" "${PGO_TRAIN_QRY:-}" "$PGO_TRAIN_BP" "$PGO_TRAIN_QRY_BP" <<'PY'
import gzip, os, random, sys

tgt_out, close_out, dist_out, real_tgt, real_qry = sys.argv[1:6]
max_tgt_bp = int(sys.argv[6])
max_qry_bp = int(sys.argv[7])

def slice_fasta(src, dst, max_bp):
    op = gzip.open if src.endswith(".gz") else open
    written = 0
    with op(src, "rt", errors="ignore") as fin, open(dst, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                if written >= max_bp:
                    break
                fout.write(line)
            else:
                s = line.strip()
                if not s:
                    continue
                rem = max_bp - written
                if rem <= 0:
                    break
                if len(s) > rem:
                    s = s[:rem]
                fout.write(s + "\n")
                written += len(s)
    return written

if real_tgt and os.path.isfile(real_tgt) and real_qry and os.path.isfile(real_qry):
    nt = slice_fasta(real_tgt, tgt_out, max_tgt_bp)
    nq = slice_fasta(real_qry, close_out, max_qry_bp)
    alpha = "ACGT"
    with open(close_out) as fin, open(dist_out, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                fout.write(line)
            else:
                arr = list(line.strip())
                for i in range(0, len(arr), 5):
                    c = arr[i]
                    if c in "ACGT":
                        arr[i] = alpha[(alpha.index(c) + 1 + (i % 3)) & 3]
                fout.write("".join(arr) + "\n")
    print(f"[PGO-train] Sliced real genomes: tgt={nt:,} bp, qry={nq:,} bp")
else:
    rng = random.Random(20261222)
    N = min(max_tgt_bp, 12_000_000)
    Q = min(max_qry_bp, 4_000_000)
    alpha = "ACGT"
    weights = [0.29, 0.21, 0.21, 0.29]
    seq = rng.choices(alpha, weights=weights, k=N)
    for off in range(10000, N - 2000, 15000):
        for k in range(off, off + 2000):
            seq[k] = seq[k].lower()
    tgt = "".join(seq)

    def mutate(s, sub_rate, indel_rate):
        out = []
        i = 0
        L = len(s)
        while i < L:
            r = rng.random()
            if r < indel_rate:
                if rng.random() < 0.5:
                    i += rng.randint(1, 6)
                    continue
                else:
                    out.append("".join(rng.choices(alpha, k=rng.randint(1, 6))))
            c = s[i]
            if rng.random() < sub_rate and c in "ACGT":
                c = alpha[(alpha.index(c) + rng.randint(1, 3)) & 3]
            out.append(c)
            i += 1
        return "".join(out)

    q_close = mutate(tgt[:Q], 0.08, 0.002)
    q_dist  = mutate(tgt[:Q], 0.22, 0.005)
    with open(tgt_out, "w") as f:
        f.write(">chr1_train\n")
        for i in range(0, len(tgt), 100): f.write(tgt[i:i+100] + "\n")
    with open(close_out, "w") as f:
        f.write(">chr1_close\n")
        for i in range(0, len(q_close), 100): f.write(q_close[i:i+100] + "\n")
    with open(dist_out, "w") as f:
        f.write(">chr1_dist\n")
        for i in range(0, len(q_dist), 100): f.write(q_dist[i:i+100] + "\n")
    print(f"[PGO-train] Generated synthetic bird-like HOXD70 training set: tgt={N:,} bp, qry={Q:,} bp x 2")
PY

# Inline library-API PGO trainer & gate benchmark (exercises exact librc_lastz.a hot paths!)
cat > "$TRAINER_C" <<'C_EOF'
#include "rc_core/rc_lastz_api.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static char *slurp(const char *path, size_t *out_len) {
    FILE *fp = fopen(path, "rb");
    if (!fp) { fprintf(stderr, "Cannot open %s\n", path); exit(1); }
    fseek(fp, 0, SEEK_END);
    long sz = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    char *buf = (char *)malloc((size_t)sz + 1);
    if (!buf || fread(buf, 1, (size_t)sz, fp) != (size_t)sz) { fprintf(stderr, "Read error %s\n", path); exit(1); }
    buf[sz] = '\0';
    fclose(fp);
    *out_len = (size_t)sz;
    return buf;
}

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <tgt.fa> <close.fa> <dist.fa> <threads> [--bench-only]\n", argv[0]);
        return 1;
    }
    int threads = atoi(argv[4]);
    int bench_only = (argc >= 6 && strcmp(argv[5], "--bench-only") == 0);
    size_t tlen = 0, clen = 0, dlen = 0;
    char *tbuf = slurp(argv[1], &tlen);
    char *cbuf = slurp(argv[2], &clen);
    char *dbuf = slurp(argv[3], &dlen);

    const char *args_close[] = {
        "--step=19", "--hspthresh=2200", "--gappedthresh=2200", "--ydrop=3400", "--inner=2000", "--format=paf:wfmash"
    };
    const char *args_dist[] = {
        "--step=10", "--hspthresh=1800", "--gappedthresh=1800", "--ydrop=3400", "--inner=2000", "--format=paf:wfmash"
    };

    double t0 = now_sec();
    RcLastzTargetIndex *idx_c = rc_lastz_target_index_build(tbuf, tlen, args_close, 6, threads);
    if (!idx_c) { fprintf(stderr, "rc_lastz_target_index_build(close) failed\n"); return 2; }
    RcBpafBlock blk;
    rc_bpaf_block_init(&blk);
    if (rc_lastz_align_bpaf(idx_c, cbuf, clen, threads, &blk) != 0) return 3;
    size_t nrec_c = blk.num_records;
    rc_bpaf_block_free(&blk);
    rc_lastz_target_index_destroy(idx_c);

    size_t nrec_d = 0;
    if (!bench_only) {
        RcLastzTargetIndex *idx_d = rc_lastz_target_index_build(tbuf, tlen, args_dist, 6, threads);
        if (!idx_d) { fprintf(stderr, "rc_lastz_target_index_build(dist) failed\n"); return 4; }
        rc_bpaf_block_init(&blk);
        if (rc_lastz_align_bpaf(idx_d, dbuf, dlen, threads, &blk) != 0) return 5;
        nrec_d = blk.num_records;
        rc_bpaf_block_free(&blk);
        rc_lastz_target_index_destroy(idx_d);
    }
    double dt = now_sec() - t0;
    printf("%.6f %zu %zu\n", dt, nrec_c, nrec_d);

    free(tbuf); free(cbuf); free(dbuf);
    return 0;
}
C_EOF

count_zmm() {
  if command -v objdump >/dev/null 2>&1 && [ -f components/lastz/fast_cli_bridge.o ]; then
    objdump -d components/lastz/fast_cli_bridge.o 2>/dev/null | grep -c zmm || true
  else
    echo 0
  fi
}

build_lib_trainer() {
  local extra_ld="$1"
  local out_bin="$2"
  "$CC_BIN" -O3 -march=native -I"$REPO_ROOT/include" "$TRAINER_C" \
    "$REPO_ROOT/components/lastz/librc_lastz.a" \
    $extra_ld -lm -lpthread -o "$out_bin"
}

# 2. Baseline clean -O3 -march=native build & gate reference
echo "=== [Pass 0/3] Measuring clean -O3 -march=native baseline (zmm + library-API wall time) ==="
make -C components/lastz clean >/dev/null
make -C components/lastz -j"$JOBS" CC="$CC_BIN" ENABLE_CUDA=0 \
  EXTRA_CFLAGS="" EXTRA_LDFLAGS="" librc_lastz.a rabbitlastz
BASE_ZMM="$(count_zmm)"
build_lib_trainer "" "$PROF_DIR/trainer_base"
BASE_OUT="$("$PROF_DIR/trainer_base" "$TGT_FA" "$QRY_CLOSE_FA" "$QRY_DIST_FA" "$PGO_THREADS" --bench-only)"
BASE_WALL="$(echo "$BASE_OUT" | awk '{print $1}')"
echo "[Baseline -O3] fast_cli_bridge.o zmm=${BASE_ZMM}, librc_lastz_wall=${BASE_WALL}s (out: $BASE_OUT)"

# 3. Pass 1: Build instrumented librc_lastz.a + rabbitlastz + library trainer
echo "=== [Pass 1/3] Compiling PGO-instrumented librc_lastz.a + rabbitlastz ==="
make -C components/lastz clean >/dev/null
if [ "$IS_CLANG" -eq 1 ]; then
  PGO_GEN_FLAGS="-fprofile-instr-generate=${PROF_DIR}/rc_%p.profraw"
else
  PGO_GEN_FLAGS="-fprofile-generate=${PROF_DIR} -fprofile-update=atomic"
fi
make -C components/lastz -j"$JOBS" CC="$CC_BIN" ENABLE_CUDA=0 \
  EXTRA_CFLAGS="$PGO_GEN_FLAGS" EXTRA_LDFLAGS="$PGO_GEN_FLAGS" \
  librc_lastz.a rabbitlastz
build_lib_trainer "$PGO_GEN_FLAGS" "$PROF_DIR/trainer_pgo"

# 4. Pass 2: Train BOTH librc_lastz.a library API AND CLI rabbitlastz!
echo "=== [Pass 2/3] Training PGO on BOTH librc_lastz.a API & rabbitlastz CLI ($PGO_THREADS threads) ==="
"$PROF_DIR/trainer_pgo" "$TGT_FA" "$QRY_CLOSE_FA" "$QRY_DIST_FA" "$PGO_THREADS" >/dev/null
"$REPO_ROOT/components/lastz/rabbitlastz" \
  "${TGT_FA}[multiple][nameparse=darkspace]" "${QRY_CLOSE_FA}[nameparse=darkspace]" \
  --step=19 --hspthresh=2200 --gappedthresh=2200 --ydrop=3400 --inner=2000 \
  --format=paf:wfmash --threads="$PGO_THREADS" >/dev/null
"$REPO_ROOT/components/lastz/rabbitlastz" \
  "${TGT_FA}[multiple][nameparse=darkspace]" \
  --self --step=19 --hspthresh=3000 --gappedthresh=3000 --ydrop=3400 \
  --format=paf:wfmash --threads="$PGO_THREADS" >/dev/null

if [ "$IS_CLANG" -eq 1 ]; then
  llvm-profdata merge -output="${PROF_DIR}/merged.profdata" "${PROF_DIR}"/rc_*.profraw
  PGO_USE_FLAGS="-fprofile-instr-use=${PROF_DIR}/merged.profdata -Wno-profile-instr-unprofiled -Wno-profile-instr-out-of-date"
else
  GCDA_CNT=$(find "$PROF_DIR" -name "*.gcda" | wc -l)
  echo "[PGO-train] Collected $GCDA_CNT .gcda profile files"
  if [ "$GCDA_CNT" -eq 0 ]; then
    echo "[ERROR] No .gcda files generated during PGO training!" >&2
    exit 1
  fi
  PGO_USE_FLAGS="-fprofile-use=${PROF_DIR} -fprofile-correction -Wno-missing-profile"
fi

# 5. Pass 3: Rebuild with PGO and enforce Vectorization + Speedup Safety Gate!
echo "=== [Pass 3/3] Rebuilding PGO librc_lastz.a & enforcing zmm + library-API perf gate ==="
make -C components/lastz clean >/dev/null
make -C components/lastz -j"$JOBS" CC="$CC_BIN" ENABLE_CUDA=0 \
  EXTRA_CFLAGS="$PGO_USE_FLAGS" EXTRA_LDFLAGS="$PGO_USE_FLAGS" \
  librc_lastz.a rabbitlastz
PGO_ZMM="$(count_zmm)"
build_lib_trainer "" "$PROF_DIR/trainer_opt"
PGO_OUT="$("$PROF_DIR/trainer_opt" "$TGT_FA" "$QRY_CLOSE_FA" "$QRY_DIST_FA" "$PGO_THREADS" --bench-only)"
PGO_WALL="$(echo "$PGO_OUT" | awk '{print $1}')"
echo "[PGO Build  ] fast_cli_bridge.o zmm=${PGO_ZMM} (baseline=${BASE_ZMM}), librc_lastz_wall=${PGO_WALL}s (baseline=${BASE_WALL}s)"

PGO_ACCEPTED="$(python3 - "$BASE_ZMM" "$PGO_ZMM" "$BASE_WALL" "$PGO_WALL" <<'PY'
import sys
bz, pz = int(sys.argv[1]), int(sys.argv[2])
bw, pw = float(sys.argv[3]), float(sys.argv[4])
zmm_ok = (bz == 0) or (pz * 100 >= bz * 90)
perf_ok = (pw < bw)
print("1" if (zmm_ok and perf_ok) else "0")
PY
)"

if [ "$PGO_ACCEPTED" != "1" ]; then
  echo "[WARN] PGO gate REJECTED (zmm: ${PGO_ZMM}/${BASE_ZMM}, wall: ${PGO_WALL}s vs ${BASE_WALL}s) -> rolling back to clean -O3 -march=native!"
  make -C components/lastz clean >/dev/null
  make -C components/lastz -j"$JOBS" CC="$CC_BIN" ENABLE_CUDA=0 \
    EXTRA_CFLAGS="" EXTRA_LDFLAGS="" librc_lastz.a rabbitlastz
  echo "[Fallback -O3] Restored clean -O3 -march=native librc_lastz.a (zmm=$(count_zmm))"
else
  echo "[PASS] PGO gate ACCEPTED (zmm=${PGO_ZMM}/${BASE_ZMM}, speedup=$(python3 -c "print(f'{($BASE_WALL/$PGO_WALL - 1.0)*100:.1f}%')"))!"
fi

make -C components/paffy -j"$JOBS" CXX="$CXX_BIN" librc_paffy.a

if [ -n "$MPICXX_BIN" ]; then
  make -C components/engine -j"$JOBS" CXX="$CXX_BIN" MPICXX="$MPICXX_BIN" all mpi
  mkdir -p "$REPO_ROOT/bin"
  cp -f components/lastz/rabbitlastz components/engine/rabbit-cactus \
        components/engine/rabbit-cactus-mpi components/engine/rabbit-cactus-hal2maf-mpi \
        "$REPO_ROOT/bin/"
else
  make -C components/engine -j"$JOBS" CXX="$CXX_BIN" all
  mkdir -p "$REPO_ROOT/bin"
  cp -f components/lastz/rabbitlastz components/engine/rabbit-cactus "$REPO_ROOT/bin/"
fi

echo "=== [HPC Build COMPLETE (final zmm=$(count_zmm))] ==="
ls -lh "$REPO_ROOT/bin/rabbitlastz" "$REPO_ROOT/bin/rabbit-cactus" \
       "$REPO_ROOT/bin/rabbit-cactus-mpi" "$REPO_ROOT/bin/rabbit-cactus-hal2maf-mpi" 2>/dev/null || true
