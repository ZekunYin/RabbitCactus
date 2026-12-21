#!/usr/bin/env bash
# Phase 0.3: One-click native HPC Profile-Guided Optimization (PGO) build script for
# RabbitCactus / RabbitCactus-MPI (librc_lastz.a + rabbitlastz + rabbit-cactus + rabbit-cactus-mpi).
#
# Supports:
#   - GCC 12.2+ (nc-e Skylake-SP + Intel MPI 2022.1, BSCC-M8/M9 EPYC Zen 4/5, p3 GCC 14)
#   - Clang 14+ (with llvm-profdata)
#
# Usage (run on a target compute node so `-march=native` matches compute ISA!):
#   ./scripts/build_hpc_pgo.sh
#
# Optional environment overrides:
#   CC               C compiler for lastz (default: gcc if available on HPC, else auto)
#   CXX              C++ compiler for engine/paffy (default: g++)
#   MPICXX           MPI C++ wrapper (default: auto-detect mpicxx / mpiicpc)
#   JOBS             Parallel make jobs (default: nproc, capped at 36)
#   PGO_TRAIN_TGT    Optional real FASTA/.fa.gz target for PGO training (slices first 8 Mbp)
#   PGO_TRAIN_QRY    Optional real FASTA/.fa.gz query for PGO training (slices first 8 Mbp)
#   PGO_THREADS      Threads for training runs (default: min(16, nproc))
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
if [ "$PGO_THREADS" -gt 16 ]; then PGO_THREADS=16; fi

PROF_DIR="$(mktemp -d "${TMPDIR:-/tmp}/rc_hpc_pgo.XXXXXX")"
trap 'rm -rf "$PROF_DIR"' EXIT

echo "=== [RabbitCactus HPC Native PGO Build] ==="
echo "Host    : $(hostname) ($(lscpu 2>/dev/null | awk -F: '/Model name/{gsub(/^ +/,"",$2); print $2; exit}'))"
echo "CC      : $CC_BIN ($("$CC_BIN" --version | head -n 1))"
echo "CXX     : $CXX_BIN ($("$CXX_BIN" --version | head -n 1))"
echo "MPICXX  : ${MPICXX_BIN:-<none>}"
echo "Jobs    : $JOBS | TrainThreads: $PGO_THREADS | ProfDir: $PROF_DIR"

# 1. Prepare realistic bird-like HOXD70 training inputs (~6 Mbp target x 2 queries)
TGT_FA="$PROF_DIR/train_tgt.fa"
QRY_CLOSE_FA="$PROF_DIR/train_qry_close.fa"
QRY_DIST_FA="$PROF_DIR/train_qry_dist.fa"

python3 - "$TGT_FA" "$QRY_CLOSE_FA" "$QRY_DIST_FA" "${PGO_TRAIN_TGT:-}" "${PGO_TRAIN_QRY:-}" <<'PY'
import gzip, os, random, sys

tgt_out, close_out, dist_out, real_tgt, real_qry = sys.argv[1:6]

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
    nt = slice_fasta(real_tgt, tgt_out, 8_000_000)
    nq = slice_fasta(real_qry, close_out, 8_000_000)
    # Build a more diverged query by mutating 18% of close_out
    rng = random.Random(202612)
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
    N = 4_000_000
    alpha = "ACGT"
    # Realistic bird GC (~42%) + interspersed lowercase soft-masked repeats (~15%) + indels
    weights = [0.29, 0.21, 0.21, 0.29]
    seq = rng.choices(alpha, weights=weights, k=N)
    # Inject periodic soft-masked repeat islands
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
                    i += rng.randint(1, 6)  # deletion
                    continue
                else:
                    out.append("".join(rng.choices(alpha, k=rng.randint(1, 6))))
            c = s[i]
            if rng.random() < sub_rate and c in "ACGT":
                c = alpha[(alpha.index(c) + rng.randint(1, 3)) & 3]
            out.append(c)
            i += 1
        return "".join(out)

    q_close = mutate(tgt, 0.08, 0.002)
    q_dist  = mutate(tgt, 0.22, 0.005)
    with open(tgt_out, "w") as f:
        f.write(">chr1_train\n")
        for i in range(0, len(tgt), 100): f.write(tgt[i:i+100] + "\n")
    with open(close_out, "w") as f:
        f.write(">chr1_close\n")
        for i in range(0, len(q_close), 100): f.write(q_close[i:i+100] + "\n")
    with open(dist_out, "w") as f:
        f.write(">chr1_dist\n")
        for i in range(0, len(q_dist), 100): f.write(q_dist[i:i+100] + "\n")
    print(f"[PGO-train] Generated synthetic bird-like HOXD70 training set: {N:,} bp x 3")
PY

# 2. Pass 1: Build instrumented rabbitlastz + librc_lastz.a
echo "=== [Pass 1/3] Compiling instrumented RabbitLastz ==="
make -C components/lastz clean >/dev/null
if [ "$IS_CLANG" -eq 1 ]; then
  PGO_GEN_FLAGS="-fprofile-instr-generate=${PROF_DIR}/rc_%p.profraw"
  make -C components/lastz -j"$JOBS" CC="$CC_BIN" ENABLE_CUDA=0 \
    EXTRA_CFLAGS="$PGO_GEN_FLAGS" EXTRA_LDFLAGS="$PGO_GEN_FLAGS" \
    rabbitlastz
else
  PGO_GEN_FLAGS="-fprofile-generate=${PROF_DIR} -fprofile-update=atomic"
  make -C components/lastz -j"$JOBS" CC="$CC_BIN" ENABLE_CUDA=0 \
    EXTRA_CFLAGS="$PGO_GEN_FLAGS" EXTRA_LDFLAGS="$PGO_GEN_FLAGS" \
    rabbitlastz
fi

# 3. Run representative Cactus LASTZ training runs (close homolog, distant outgroup, self-mode)
echo "=== [Pass 2/3] Running PGO training workloads ($PGO_THREADS threads) ==="
"$REPO_ROOT/components/lastz/rabbitlastz" \
  "${TGT_FA}[multiple][nameparse=darkspace]" "${QRY_CLOSE_FA}[nameparse=darkspace]" \
  --step=19 --hspthresh=2200 --gappedthresh=2200 --ydrop=3400 --inner=2000 \
  --format=paf:wfmash --threads="$PGO_THREADS" >/dev/null

"$REPO_ROOT/components/lastz/rabbitlastz" \
  "${TGT_FA}[multiple][nameparse=darkspace]" "${QRY_DIST_FA}[nameparse=darkspace]" \
  --step=10 --hspthresh=1800 --gappedthresh=1800 --ydrop=3400 --inner=2000 \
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

# 4. Pass 2: Rebuild librc_lastz.a + rabbitlastz with PGO, then rebuild paffy + engine + MPI binaries
echo "=== [Pass 3/3] Rebuilding PGO-optimized RabbitLastz + Engine + MPI ==="
make -C components/lastz clean >/dev/null
make -C components/lastz -j"$JOBS" CC="$CC_BIN" ENABLE_CUDA=0 \
  EXTRA_CFLAGS="$PGO_USE_FLAGS" EXTRA_LDFLAGS="$PGO_USE_FLAGS" \
  librc_lastz.a rabbitlastz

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

echo "=== [HPC PGO Build COMPLETE] ==="
ls -lh "$REPO_ROOT/bin/rabbitlastz" "$REPO_ROOT/bin/rabbit-cactus" \
       "$REPO_ROOT/bin/rabbit-cactus-mpi" "$REPO_ROOT/bin/rabbit-cactus-hal2maf-mpi" 2>/dev/null || true
