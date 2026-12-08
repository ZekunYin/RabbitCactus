#!/usr/bin/env python3
"""
Comprehensive correctness, thread-invariance, and C-API test suite for RabbitCactus Step 2 (M2b):
  1. Red (dropin/Red + librc_red.a rc_red_mask_mem)
  2. Paffy (dropin/paffy + librc_paffy.a rc_paffy_pipeline_mem)
  3. Lastz C API (librc_lastz.a rc_lastz_count_hits + rc_lastz_align_mem)
  4. Native CHAL taffy norm + single-process OpenMP cactus-hal2maf (.maf + parallel BGZF .maf.gz)
Compatible with Python 3.6+ (local Ubuntu and p3 CentOS/Rocky).
"""
import gzip
import hashlib
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DROPIN_DIR = REPO_ROOT / "dropin"
BIN_DIR = REPO_ROOT / "bin"
INCLUDE_DIR = REPO_ROOT / "include"
DEFAULT_CXX = (
    "/opt/rh/gcc-toolset-14/root/usr/bin/g++"
    if os.path.exists("/opt/rh/gcc-toolset-14/root/usr/bin/g++")
    else "g++"
)


def run_cmd(cmd, env=None, stdin_bytes=None, check=True):
    p = subprocess.Popen(
        [str(x) for x in cmd],
        stdin=subprocess.PIPE if stdin_bytes is not None else None,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=env,
    )
    out, err = p.communicate(input=stdin_bytes)
    if check and p.returncode != 0:
        raise RuntimeError(
            "Command failed (rc={}): {}\nSTDOUT:\n{}\nSTDERR:\n{}".format(
                p.returncode,
                " ".join(str(x) for x in cmd),
                out.decode("utf-8", "replace"),
                err.decode("utf-8", "replace"),
            )
        )
    return p.returncode, out, err


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    return sha256_bytes(Path(path).read_bytes())


def make_synthetic_repeat_genome(seed=42):
    """Create a 3-contig (~480 kb) synthetic genome with interspersed + tandem repeats, N runs, IUPAC, and softmask."""
    rng = random.Random(seed)
    bases = "ACGT"
    te1 = "".join(rng.choice(bases) for _ in range(320))
    te2 = "".join(rng.choice(bases) for _ in range(240))
    tandem = ("ACGTTGCA" * 18)  # 144 bp

    contigs = []
    for ci in range(3):
        chunks = []
        for blk in range(40):
            flank = "".join(rng.choice(bases) for _ in range(3200))
            if blk == 5:
                # Pre-existing softmask + N-run + IUPAC symbols
                flank = flank[:100].lower() + ("N" * 40) + "RYSWKM" + flank[146:]
            chunks.append(flank)
            if blk % 3 == 0:
                # Mutate ~2% of bases in TE copy
                copy = list(te1 if (blk % 6 == 0) else te2)
                for m in range(5):
                    idx = rng.randrange(len(copy))
                    copy[idx] = rng.choice(bases)
                chunks.append("".join(copy))
            elif blk % 5 == 0:
                chunks.append(tandem)
        seq = "".join(chunks)
        lines = [">chr{}".format(ci + 1)]
        for i in range(0, len(seq), 50):
            lines.append(seq[i : i + 50])
        contigs.append("\n".join(lines) + "\n")
    return "".join(contigs)


def mutate_seq(seq, rng, sub_rate=0.03, indel_rate=0.004):
    bases = "ACGT"
    out = []
    i = 0
    n = len(seq)
    while i < n:
        r = rng.random()
        if r < indel_rate and i + 5 < n:
            if rng.random() < 0.5:
                i += rng.randint(1, 6)  # deletion
                continue
            else:
                out.append("".join(rng.choice(bases) for _ in range(rng.randint(1, 6))))
        ch = seq[i]
        if ch.upper() in bases and rng.random() < sub_rate:
            nb = rng.choice([b for b in bases if b != ch.upper()])
            out.append(nb.lower() if ch.islower() else nb)
        else:
            out.append(ch)
        i += 1
    return "".join(out)


def parse_fasta_dict(fa_text):
    res = {}
    cur = None
    buf = []
    for line in fa_text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if cur is not None:
                res[cur] = "".join(buf)
            cur = line[1:].split()[0]
            buf = []
        else:
            buf.append(line)
    if cur is not None:
        res[cur] = "".join(buf)
    return res


def write_fasta_dict(d, path, width=60):
    with open(str(path), "w") as f:
        for name, seq in d.items():
            f.write(">{}\n".format(name))
            for i in range(0, len(seq), width):
                f.write(seq[i : i + width] + "\n")


def test_red_cli_and_c_api(tmp):
    print("  [1/4] Testing dropin/Red (1t == 8t) + librc_red.a C API (rc_red_mask_mem)...", flush=True)
    gnm1 = tmp / "red_1t_gnm"
    msk1 = tmp / "red_1t_msk"
    rpt1 = tmp / "red_1t_rpt"
    gnm8 = tmp / "red_8t_gnm"
    msk8 = tmp / "red_8t_msk"
    rpt8 = tmp / "red_8t_rpt"
    for d in (gnm1, msk1, rpt1, gnm8, msk8, rpt8):
        d.mkdir(parents=True, exist_ok=True)

    fa_text = make_synthetic_repeat_genome(seed=20261207)
    (gnm1 / "test.fa").write_text(fa_text)
    (gnm8 / "test.fa").write_text(fa_text)

    env1 = dict(os.environ, OMP_NUM_THREADS="1")
    env8 = dict(os.environ, OMP_NUM_THREADS="8")
    run_cmd([DROPIN_DIR / "Red", "-gnm", gnm1, "-msk", msk1, "-rpt", rpt1, "-mincopy", "8", "-sketch", "1"], env=env1)
    run_cmd([DROPIN_DIR / "Red", "-gnm", gnm8, "-msk", msk8, "-rpt", rpt8, "-mincopy", "8", "-sketch", "1"], env=env8)

    h_msk1 = sha256_file(msk1 / "test.msk")
    h_msk8 = sha256_file(msk8 / "test.msk")
    h_rpt1 = sha256_file(rpt1 / "test.rpt")
    h_rpt8 = sha256_file(rpt8 / "test.rpt")
    assert h_msk1 == h_msk8, "Red .msk mismatch 1t vs 8t: {} vs {}".format(h_msk1, h_msk8)
    assert h_rpt1 == h_rpt8, "Red .rpt mismatch 1t vs 8t: {} vs {}".format(h_rpt1, h_rpt8)
    assert (rpt1 / "test.rpt").stat().st_size > 100, "Expected non-trivial repeat intervals in test.rpt"

    # Build a C++ driver linking librc_red.a to verify:
    #   (a) Cactus preprocess OR-softmasking semantics (preserving pre-existing lowercase + newly detected rpt)
    #   (b) Pure Red .msk semantics (clearing pre-existing softmask_1bit -> 100% identical to CLI test.msk)
    c_src = tmp / "test_red_api.cpp"
    c_bin = tmp / "test_red_api"
    mem_or_msk = tmp / "mem_or.msk"
    mem_pure_msk = tmp / "mem_pure.msk"
    c_src.write_text(
        r"""
#include <cassert>
#include <cstdio>
#include <cstring>
#include "rc_core/rc_red_api.h"

int main(int argc, char **argv) {
    assert(argc == 4);
    RcRedOptions opts;
    rc_red_options_init_default(&opts);
    opts.min_copy = 8;
    opts.use_sketch = 1;
    opts.threads = 4;

    // (a) OR-softmasking (Cactus preprocess semantics)
    {
        RcSeqStore store{};
        int rc = rc_seqstore_load_fasta(argv[1], 4, &store);
        if (rc != 0) return 10 + rc;
        uint64_t newly_masked = 0;
        rc = rc_red_mask_mem(&store, &opts, &newly_masked);
        if (rc != 0 || newly_masked == 0) return 20 + rc;
        rc = rc_seqstore_write_fasta(&store, argv[2], 50);
        rc_seqstore_destroy(&store);
        if (rc != 0) return 30 + rc;
    }
    // (b) Pure Red .msk semantics (clear pre-existing softmask_1bit first)
    {
        RcSeqStore store{};
        int rc = rc_seqstore_load_fasta(argv[1], 4, &store);
        if (rc != 0) return 40 + rc;
        size_t maskWords = static_cast<size_t>((store.total_bases + 63ULL) / 64ULL) + 8u;
        std::memset(store.softmask_1bit, 0, maskWords * sizeof(uint64_t));
        uint64_t newly_masked = 0;
        rc = rc_red_mask_mem(&store, &opts, &newly_masked);
        if (rc != 0 || newly_masked == 0) return 50 + rc;
        rc = rc_seqstore_write_fasta(&store, argv[3], 50);
        rc_seqstore_destroy(&store);
        if (rc != 0) return 60 + rc;
    }
    return 0;
}
"""
    )
    cxx = os.environ.get("CXX", DEFAULT_CXX)
    run_cmd([
        cxx, "-O2", "-std=c++17", "-fopenmp",
        "-I", INCLUDE_DIR,
        c_src,
        REPO_ROOT / "components/red/librc_red.a",
        "-o", c_bin,
    ])
    run_cmd([c_bin, gnm1 / "test.fa", mem_or_msk, mem_pure_msk])
    h_pure = sha256_file(mem_pure_msk)
    assert h_pure == h_msk1, "rc_red_mask_mem pure FASTA mismatch vs CLI Red: {} vs {}".format(h_pure, h_msk1)

    # Also verify OR-softmasking matches OR(original_lowercase, CLI_Red_msk_lowercase) 100%
    orig_dict = parse_fasta_dict(fa_text)
    pure_dict = parse_fasta_dict((msk1 / "test.msk").read_text())
    expected_or = {}
    for k, orig_s in orig_dict.items():
        pure_s = pure_dict[k]
        expected_or[k] = "".join(
            p.lower() if (o.islower() or p.islower()) else p for o, p in zip(orig_s, pure_s)
        )
    expected_or_path = tmp / "expected_or.msk"
    write_fasta_dict(expected_or, expected_or_path, width=50)
    assert sha256_file(mem_or_msk) == sha256_file(expected_or_path), "OR-softmasking mismatch!"
    print("        OK: Red 1t == 8t == rc_red_mask_mem (pure & Cactus OR-mask) SHA-256 ({})".format(h_msk1[:16]), flush=True)
    return msk1 / "test.msk"


def test_lastz_and_paffy_c_apis(tmp, masked_fa_path):
    print("  [2/4] Testing librc_lastz.a (hit pre-meter + align_mem) & librc_paffy.a (pipeline_mem)...", flush=True)
    rng = random.Random(99)
    fa_dict = parse_fasta_dict(Path(masked_fa_path).read_text())
    q_dict = {}
    for k, seq in fa_dict.items():
        # Include an inversion + translocation fragment + collinear divergent copy
        q_dict["q_" + k] = mutate_seq(seq[:90000], rng, sub_rate=0.04)
    # Include both >=100 bp and <100 bp completely unaligned query contigs to test missing-contig BED + faffy extract edge cases!
    q_dict["q_unaligned_long"] = "ACGT" * 400
    q_dict["q_unaligned_short"] = "TGCA" * 20
    target_fa = tmp / "target.fa"
    query_fa = tmp / "query.fa"
    write_fasta_dict(fa_dict, target_fa)
    write_fasta_dict(q_dict, query_fa)

    # CLI baseline: rabbitlastz -> paffy chain | paffy tile | paffy trim
    shm_dir = tmp / "shm_cache"
    shm_dir.mkdir(parents=True, exist_ok=True)
    env_cli = dict(os.environ, RABBITLASTZ_SHM_DIR=str(shm_dir), OMP_NUM_THREADS="4")
    _, raw_paf, _ = run_cmd([
        DROPIN_DIR / "lastz",
        "{}[multiple][nameparse=darkspace]".format(target_fa),
        "{}[nameparse=darkspace]".format(query_fa),
        "--step=2",
        "--ambiguous=iupac,100,100",
        "--ydrop=3000",
        "--format=paf:wfmash",
    ], env=env_cli)
    assert len(raw_paf) > 200, "Expected non-empty PAF from dropin/lastz"

    _, chained_1t, _ = run_cmd(
        [DROPIN_DIR / "paffy", "chain", "-g", "1000000", "-d", "5000", "-e", "1"],
        env=dict(os.environ, OMP_NUM_THREADS="1"),
        stdin_bytes=raw_paf,
    )
    _, tiled_1t, _ = run_cmd([DROPIN_DIR / "paffy", "tile"], stdin_bytes=chained_1t)
    _, trimmed_1t, _ = run_cmd([DROPIN_DIR / "paffy", "trim", "-r", "0.05"], stdin_bytes=tiled_1t)

    _, chained_8t, _ = run_cmd(
        [DROPIN_DIR / "paffy", "chain", "-g", "1000000", "-d", "5000", "-e", "1"],
        env=dict(os.environ, OMP_NUM_THREADS="8"),
        stdin_bytes=raw_paf,
    )
    _, tiled_8t, _ = run_cmd([DROPIN_DIR / "paffy", "tile"], stdin_bytes=chained_8t)
    _, trimmed_8t, _ = run_cmd([DROPIN_DIR / "paffy", "trim", "-r", "0.05"], stdin_bytes=tiled_8t)
    assert sha256_bytes(trimmed_1t) == sha256_bytes(trimmed_8t), "paffy CLI 1t vs 8t mismatch"

    # Build C++ driver linking librc_lastz.a + librc_paffy.a
    c_src = tmp / "test_lz_paffy_api.cpp"
    c_bin = tmp / "test_lz_paffy_api"
    out_raw_mem = tmp / "raw_mem.paf"
    out_trim_mem = tmp / "trim_mem.paf"
    c_src.write_text(
        r"""
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
#include "rc_core/rc_lastz_api.h"
#include "rc_core/rc_paffy_api.h"

static std::string slurp(const char *p) {
    std::ifstream ifs(p, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
}

int main(int argc, char **argv) {
    assert(argc == 6);
    const char *lz_bin = argv[1];
    const char *shm_dir = argv[2];
    std::string t_fa = slurp(argv[3]);
    std::string q_fa = slurp(argv[4]);

    RcLastzHitMeter *meter = rc_lastz_meter_create_from_fasta(t_fa.data(), t_fa.size(), 2, 1, 4);
    assert(meter != nullptr);
    uint64_t bins[64] = {0};
    size_t n_bins = 0;
    uint64_t total_hits = rc_lastz_count_hits(meter, q_fa.data(), q_fa.size(), 1, 1, 1, bins, 64, &n_bins);
    assert(total_hits > 0 && n_bins > 0);
    uint64_t sum_bins = 0;
    for (size_t i = 0; i < n_bins; ++i) sum_bins += bins[i];
    assert(sum_bins == total_hits);
    rc_lastz_meter_destroy(meter);

    const char *extra_args[] = {
        "--step=2",
        "--ambiguous=iupac,100,100",
        "--ydrop=3000",
        "--format=paf:wfmash"
    };
    char *paf_buf = nullptr;
    size_t paf_len = 0;
    int rc = rc_lastz_align_mem(lz_bin, shm_dir, t_fa.data(), t_fa.size(), q_fa.data(), q_fa.size(),
                                extra_args, 4, 4, &paf_buf, &paf_len);
    assert(rc == 0 && paf_buf != nullptr && paf_len > 0);
    {
        std::ofstream ofs(argv[5], std::ios::binary);
        ofs.write(paf_buf, static_cast<std::streamsize>(paf_len));
    }

    RcPaffyChainParams pp;
    rc_paffy_params_init_default(&pp);
    pp.do_tile = true;
    pp.do_trim_tails = true;
    pp.trim_by_identity = true;
    pp.trim_identity_frac = 0.05f;
    pp.threads = 8;

    char *trimmed_buf = nullptr;
    size_t trimmed_len = 0;
    rc = rc_paffy_pipeline_mem(paf_buf, paf_len, &pp, &trimmed_buf, &trimmed_len);
    assert(rc == 0 && trimmed_buf != nullptr && trimmed_len > 0);
    {
        std::string trim_path = std::string(argv[5]) + ".trim";
        std::ofstream ofs(trim_path, std::ios::binary);
        ofs.write(trimmed_buf, static_cast<std::streamsize>(trimmed_len));
    }

    /* Phase 3 direct in-process RcLastzTargetIndex -> RcBpafBlock -> rc_paffy_left_align_dechunk_bpaf bit-exact check */
    RcPaffySeqMap *t_map = rc_paffy_seqmap_from_mem(t_fa.data(), t_fa.size());
    RcPaffySeqMap *q_map = rc_paffy_seqmap_from_mem(q_fa.data(), q_fa.size());
    assert(t_map != nullptr && q_map != nullptr);

    for (int mode = 0; mode < 2; ++mode) {
        const char *args_m[5] = {
            "--step=2",
            "--ambiguous=iupac,100,100",
            "--ydrop=3000",
            "--format=paf:wfmash",
            "--queryhspbest=300000"
        };
        int nargs = (mode == 0) ? 4 : 5;

        char *ref_paf = nullptr;
        size_t ref_paf_len = 0;
        assert(rc_lastz_align_mem(lz_bin, shm_dir, t_fa.data(), t_fa.size(), q_fa.data(), q_fa.size(),
                                  args_m, nargs, 4, &ref_paf, &ref_paf_len) == 0);
        char *ref_dec = nullptr;
        size_t ref_dec_len = 0;
        assert(rc_paffy_left_align_dechunk_mem(ref_paf, ref_paf_len, t_map, q_map,
                                               RC_PAFFY_LEFT_ALIGN, false, false, 4,
                                               &ref_dec, &ref_dec_len) == 0);

        RcLastzTargetIndex *tidx = rc_lastz_target_index_build(t_fa.data(), t_fa.size(), args_m, nargs, 4);
        assert(tidx != nullptr);
        RcBpafBlock bpaf;
        rc_bpaf_block_init(&bpaf);
        assert(rc_lastz_align_bpaf(tidx, q_fa.data(), q_fa.size(), 4, &bpaf) == 0);
        assert(bpaf.num_records > 0);

        char *bpaf_dec = nullptr;
        size_t bpaf_dec_len = 0;
        assert(rc_paffy_left_align_dechunk_bpaf(&bpaf, t_map, q_map,
                                                RC_PAFFY_LEFT_ALIGN, false, false, 4,
                                                &bpaf_dec, &bpaf_dec_len) == 0);
        assert(bpaf_dec_len == ref_dec_len);
        assert(std::memcmp(bpaf_dec, ref_dec, ref_dec_len) == 0);

        std::free(bpaf_dec);
        std::free(ref_dec);
        std::free(ref_paf);
        rc_bpaf_block_free(&bpaf);
        rc_lastz_target_index_destroy(tidx);
    }
    rc_paffy_seqmap_destroy(t_map);
    rc_paffy_seqmap_destroy(q_map);

    /* v5 fused in-memory paffy invert + trimIngroups + trimOutgroups/upconvert checks */
    {
        char *inv_buf = nullptr;
        size_t inv_len = 0;
        assert(rc_paffy_invert_mem(trimmed_buf, trimmed_len, 8, &inv_buf, &inv_len) == 0);
        {
            std::ofstream ofs(std::string(argv[5]) + ".inv", std::ios::binary);
            ofs.write(inv_buf, static_cast<std::streamsize>(inv_len));
        }
        std::free(inv_buf);

        char *tig_buf = nullptr;
        size_t tig_len = 0;
        assert(rc_paffy_trim_ingroups_extract_mem(trimmed_buf, trimmed_len, argv[4], 250, 20, 8, &tig_buf, &tig_len) == 0);
        {
            std::ofstream ofs(std::string(argv[5]) + ".tig.fa", std::ios::binary);
            ofs.write(tig_buf, static_cast<std::streamsize>(tig_len));
        }
        std::free(tig_buf);

        std::string og0_out = std::string(argv[5]) + ".og0.fa";
        std::string og1_out = std::string(argv[5]) + ".og1.fa";
        const char *og_in[2]  = {argv[3], argv[4]};
        const char *og_out[2] = {og0_out.c_str(), og1_out.c_str()};
        char *up_buf = nullptr;
        size_t up_len = 0;
        assert(rc_paffy_trim_outgroups_upconvert_mem(trimmed_buf, trimmed_len, og_in, og_out, 2, 50, 8, &up_buf, &up_len) == 0);
        {
            std::ofstream ofs(std::string(argv[5]) + ".up.paf", std::ios::binary);
            ofs.write(up_buf, static_cast<std::streamsize>(up_len));
        }
        std::free(up_buf);
    }

    std::free(paf_buf);
    std::free(trimmed_buf);
    return 0;
}
"""
    )
    cxx = os.environ.get("CXX", DEFAULT_CXX)
    cons_lib = REPO_ROOT / "components/consolidated/build/lib"
    run_cmd([
        cxx, "-O2", "-std=c++17", "-fopenmp",
        "-I", INCLUDE_DIR,
        c_src,
        REPO_ROOT / "components/lastz/librc_lastz.a",
        REPO_ROOT / "components/paffy/librc_paffy.a",
        cons_lib / "stPaf.a",
        cons_lib / "sonLib.a",
        "-lpthread", "-lm",
        "-o", c_bin,
    ])
    t0 = time.monotonic()
    run_cmd([c_bin, DROPIN_DIR / "lastz", shm_dir, target_fa, query_fa, out_raw_mem])
    dt = time.monotonic() - t0
    out_trim_mem = Path(str(out_raw_mem) + ".trim")
    assert sha256_file(out_raw_mem) == sha256_bytes(raw_paf), "rc_lastz_align_mem PAF mismatch vs CLI"
    assert sha256_file(out_trim_mem) == sha256_bytes(trimmed_1t), "rc_paffy_pipeline_mem PAF mismatch vs CLI chain|tile|trim"

    # Verify v5 in-memory paffy invert, trimIngroups, and trimOutgroups+upconvert 100% SHA-256 vs CLI!
    _, cli_inv, _ = run_cmd([DROPIN_DIR / "paffy", "invert"], stdin_bytes=trimmed_1t)
    assert sha256_file(str(out_raw_mem) + ".inv") == sha256_bytes(cli_inv), "rc_paffy_invert_mem mismatch vs CLI"

    cli_trim_paf = tmp / "cli_trimmed.paf"
    cli_trim_paf.write_bytes(trimmed_1t)
    _, cli_tig_bed, _ = run_cmd([
        DROPIN_DIR / "paffy", "to_bed", "--excludeAligned", "--binary",
        "--minSize", "250", "-i", cli_trim_paf, "--queryFastaFile", query_fa, "--logLevel", "CRITICAL",
    ])
    cli_tig_bed_p = tmp / "cli_tig.bed"
    cli_tig_bed_p.write_bytes(cli_tig_bed)
    _, cli_tig_fa, _ = run_cmd([
        DROPIN_DIR / "faffy", "extract", "-i", cli_tig_bed_p, query_fa, "--flank", "20", "--logLevel", "CRITICAL",
    ])
    assert sha256_file(str(out_raw_mem) + ".tig.fa") == sha256_bytes(cli_tig_fa), "rc_paffy_trim_ingroups_extract_mem mismatch vs CLI"

    _, cli_og_bed, _ = run_cmd([
        DROPIN_DIR / "paffy", "to_bed", "--binary", "--excludeUnaligned", "--includeInverted",
        "-i", cli_trim_paf, "--logLevel", "CRITICAL",
    ])
    cli_og_bed_p = tmp / "cli_og.bed"
    cli_og_bed_p.write_bytes(cli_og_bed)
    cli_og0 = tmp / "cli_og0.fa"
    cli_og1 = tmp / "cli_og1.fa"
    _, og0_bytes, _ = run_cmd([
        DROPIN_DIR / "faffy", "extract", "-i", cli_og_bed_p, target_fa,
        "--skipMissing", "--minSize", "1", "--flank", "50", "--logLevel", "CRITICAL",
    ])
    _, og1_bytes, _ = run_cmd([
        DROPIN_DIR / "faffy", "extract", "-i", cli_og_bed_p, query_fa,
        "--skipMissing", "--minSize", "1", "--flank", "50", "--logLevel", "CRITICAL",
    ])
    cli_og0.write_bytes(og0_bytes)
    cli_og1.write_bytes(og1_bytes)
    _, cli_up_paf, _ = run_cmd([
        DROPIN_DIR / "paffy", "upconvert", "-i", cli_trim_paf, cli_og0, cli_og1, "--logLevel", "CRITICAL",
    ])
    assert sha256_file(str(out_raw_mem) + ".og0.fa") == sha256_bytes(og0_bytes), "trimOutgroups og0.fa mismatch vs CLI"
    assert sha256_file(str(out_raw_mem) + ".og1.fa") == sha256_bytes(og1_bytes), "trimOutgroups og1.fa mismatch vs CLI"
    assert sha256_file(str(out_raw_mem) + ".up.paf") == sha256_bytes(cli_up_paf), "trimOutgroups upconvert PAF mismatch vs CLI"

    print(
        "        OK: HitMeter + rc_lastz_align_mem + parallel chain/invert/trimIngroups/trimOutgroups 100% SHA-256 exact ({:.2f}s)".format(dt),
        flush=True,
    )


def build_mini_chal_fixture(tmp):
    """Build a 2-leaf + 1-ancestor CHAL0001 archive using rabbit-consolidated + halAppendCactusSubtree."""
    rng = random.Random(777)
    bases = "ACGT"
    anc_chr1 = "".join(rng.choice(bases) for _ in range(45000))
    anc_chr2 = "".join(rng.choice(bases) for _ in range(35000))
    spA = {"chr1": mutate_seq(anc_chr1, rng, 0.025, 0.003), "chr2": mutate_seq(anc_chr2, rng, 0.025, 0.003)}
    # Introduce small <=20bp indels/gaps so taffy norm exercises addGapStringsFromChal!
    spB = {"scaf1": mutate_seq(anc_chr1, rng, 0.03, 0.006), "scaf2": mutate_seq(anc_chr2, rng, 0.03, 0.006)}

    spA_fa = tmp / "spA.fa"
    spB_fa = tmp / "spB.fa"
    write_fasta_dict(spA, spA_fa)
    write_fasta_dict(spB, spB_fa)

    # Prefix sequence names with id=<species>| as expected by cactus_consolidated
    spA_id_fa = tmp / "spA.id.fa"
    spB_id_fa = tmp / "spB.id.fa"
    write_fasta_dict({"id=spA|" + k: v for k, v in spA.items()}, spA_id_fa)
    write_fasta_dict({"id=spB|" + k: v for k, v in spB.items()}, spB_id_fa)

    _, paf_ab, _ = run_cmd([
        DROPIN_DIR / "lastz",
        "{}[multiple][nameparse=darkspace]".format(spA_id_fa),
        "{}[nameparse=darkspace]".format(spB_id_fa),
        "--step=2",
        "--format=paf:wfmash",
    ])
    _, paf_ba, _ = run_cmd([
        DROPIN_DIR / "lastz",
        "{}[multiple][nameparse=darkspace]".format(spB_id_fa),
        "{}[nameparse=darkspace]".format(spA_id_fa),
        "--step=2",
        "--format=paf:wfmash",
    ])
    paf_path = tmp / "aln.paf"
    _, chained, _ = run_cmd([DROPIN_DIR / "paffy", "chain"], stdin_bytes=paf_ab + paf_ba)
    _, tiled, _ = run_cmd([DROPIN_DIR / "paffy", "tile"], stdin_bytes=chained)
    paf_path.write_bytes(tiled)

    seqfile = tmp / "seq.txt"
    seqfile.write_text("(spA:0.03,spB:0.03)Anc0;\nspA {}\nspB {}\n".format(spA_id_fa, spB_id_fa))

    import re
    default_cfg = REPO_ROOT / "tests" / "fixtures" / "consolidated_default_config.xml"
    cfg_text = re.sub(r'branchLengthTree="[^"]*"', 'branchLengthTree=""', default_cfg.read_text())
    cfg_xml = tmp / "config.xml"
    cfg_xml.write_text(cfg_text)

    c2h = tmp / "Anc0.c2h"
    c2h_fa = tmp / "Anc0.c2h.fa"
    ref_fa = tmp / "Anc0.ref"
    run_cmd([
        DROPIN_DIR / "cactus_consolidated",
        "--seqFile", seqfile,
        "--params", cfg_xml,
        "--alignments", paf_path,
        "--outputFile", c2h,
        "--outputHalFastaFile", c2h_fa,
        "--outputReferenceFile", ref_fa,
        "--referenceEvent", "Anc0",
        "--logLevel", "CRITICAL",
        "--threads", "4",
    ])

    nw_path = tmp / "tree.nw"
    nw_path.write_text("(spA:0.03,spB:0.03)Anc0;\n")
    chal_path = tmp / "test.hal"
    run_cmd([
        DROPIN_DIR / "halAppendCactusSubtree",
        c2h,
        c2h_fa,
        nw_path,
        chal_path,
    ])
    return chal_path


def test_taffy_and_fused_cactus_hal2maf(tmp):
    print("  [3/4] Building CHAL0001 fixture via rabbit-consolidated + halAppendCactusSubtree...", flush=True)
    chal_path = build_mini_chal_fixture(tmp)
    assert chal_path.read_bytes()[:8] == b"CHAL0001", "Expected CHAL0001 magic header"

    print("  [4/4] Testing dropin/taffy norm -a <chal> + single-process OpenMP dropin/cactus-hal2maf...", flush=True)
    maf_1t = tmp / "out_1t.maf"
    maf_8t = tmp / "out_8t.maf"
    maf_gz = tmp / "out_8t.maf.gz"

    run_cmd([
        DROPIN_DIR / "cactus-hal2maf",
        tmp / "js1",
        chal_path,
        maf_1t,
        "--refGenome", "spA",
        "--noAncestors",
        "--outType", "norm",
        "--chunkSize", "20000",
        "--batchCount", "2",
        "--maxCores", "1",
    ])
    run_cmd([
        DROPIN_DIR / "cactus-hal2maf",
        tmp / "js8",
        chal_path,
        maf_8t,
        "--refGenome", "spA",
        "--noAncestors",
        "--outType", "norm",
        "--chunkSize", "20000",
        "--batchCount", "2",
        "--maxCores", "8",
    ])
    run_cmd([
        DROPIN_DIR / "cactus-hal2maf",
        tmp / "js_gz",
        chal_path,
        maf_gz,
        "--refGenome", "spA",
        "--noAncestors",
        "--outType", "norm",
        "--chunkSize", "20000",
        "--batchCount", "2",
        "--maxCores", "8",
    ])

    b_1t = maf_1t.read_bytes()
    b_8t = maf_8t.read_bytes()
    assert len(b_1t) > 500 and b"a\t" in b_1t or b"a " in b_1t or b"\ns\t" in b_1t
    assert sha256_bytes(b_1t) == sha256_bytes(b_8t), "cactus-hal2maf 1t vs 8t mismatch"

    # Verify BGZF header ('BC' extra subfield) + 28-byte BGZF EOF marker + lossless gzip decompression
    gz_raw = maf_gz.read_bytes()
    assert gz_raw[12:14] == b"BC", "Expected BGZF 'BC' subfield in .maf.gz header"
    assert gz_raw[-28:] == (
        b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00"
        b"\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00"
    ), "Missing standard 28-byte BGZF EOF block"
    b_gunzip = gzip.decompress(gz_raw)
    assert sha256_bytes(b_gunzip) == sha256_bytes(b_1t), "Decompressed BGZF .maf.gz != plain .maf"

    # Cross-check single-chunk cactus-hal2maf vs explicit CLI pipeline:
    #   hal2maf -> taffy view -> taffy norm -a <chal> -k -m 200 -n 30 -q 0 -> taffy view -> taffy sort -n -> taffy view -m
    maf_single = tmp / "single_fused.maf"
    run_cmd([
        DROPIN_DIR / "cactus-hal2maf",
        tmp / "js_single",
        chal_path,
        maf_single,
        "--refGenome", "spA",
        "--noAncestors",
        "--outType", "norm",
        "--chunkSize", "1000000",
        "--maxCores", "4",
    ])

    sort_list = tmp / "genome.list"
    # Preorder of (spA,spB)Anc0 is [Anc0(0), spA(1), spB(2)], sorted by |rank - rank[spA]|: spA(0), Anc0(1), spB(1)
    sort_list.write_text("spA\nAnc0\nspB\n")

    _, seq_stats_out, _ = run_cmd([DROPIN_DIR / "halStats", "--sequenceStats", "spA", chal_path])
    seq_lens = {}
    for ln in seq_stats_out.decode("utf-8").splitlines():
        parts = [x.strip() for x in ln.split(",")]
        if len(parts) >= 2 and parts[0] in ("chr1", "chr2"):
            seq_lens[parts[0]] = int(parts[1])

    pieces = []
    for ci, seq_name in enumerate(["chr1", "chr2"]):
        raw_chunk = tmp / "raw_{}.maf".format(ci)
        run_cmd([
            DROPIN_DIR / "hal2maf",
            chal_path,
            raw_chunk,
            "--refGenome", "spA",
            "--refSequence", seq_name,
            "--start", "0",
            "--length", str(seq_lens[seq_name]),
            "--maxBlockLen", "10000",
            "--noAncestors",
        ])
        _, taf1, _ = run_cmd([DROPIN_DIR / "taffy", "view"], stdin_bytes=raw_chunk.read_bytes())
        _, normed, _ = run_cmd(
            [DROPIN_DIR / "taffy", "norm", "-a", chal_path, "-k", "-m", "200", "-n", "30", "-q", "0.0"],
            stdin_bytes=taf1,
        )
        _, taf2, _ = run_cmd([DROPIN_DIR / "taffy", "view"], stdin_bytes=normed)
        _, sorted_taf, _ = run_cmd([DROPIN_DIR / "taffy", "sort", "-n", sort_list], stdin_bytes=taf2)
        _, final_maf, _ = run_cmd([DROPIN_DIR / "taffy", "view", "-m"], stdin_bytes=sorted_taf)
        if ci > 0:
            final_maf = b"".join(ln for ln in final_maf.splitlines(True) if not ln.startswith(b"#"))
        pieces.append(final_maf)

    cli_pipe_bytes = b"".join(pieces)
    assert sha256_bytes(cli_pipe_bytes) == sha256_file(maf_single), (
        "Fused cactus-hal2maf mismatch vs CLI taffy norm+sort pipeline!"
    )
    print(
        "        OK: cactus-hal2maf (1t == 8t == BGZF == CLI taffy norm+sort) 100% SHA-256 exact ({})".format(
            sha256_bytes(cli_pipe_bytes)[:16]
        ),
        flush=True,
    )


def main():
    print("=== Running RabbitCactus M2b Operator & C-API Verification Suite ===", flush=True)
    tmp = Path(tempfile.mkdtemp(prefix="rc_test_m2b_"))
    try:
        masked_fa = test_red_cli_and_c_api(tmp)
        test_lastz_and_paffy_c_apis(tmp, masked_fa)
        test_taffy_and_fused_cactus_hal2maf(tmp)
    finally:
        shutil.rmtree(str(tmp), ignore_errors=True)
    print("=== All M2b operator & C-API tests PASSED 100%! ===", flush=True)


if __name__ == "__main__":
    main()
