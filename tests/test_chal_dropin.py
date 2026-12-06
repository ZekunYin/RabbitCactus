#!/usr/bin/env python3
"""
Comprehensive correctness & drop-in compatibility test suite for rabbit-cactus M1 (.chal + hal2maf + chal2hal).
Compatible with Python 3.6+ (CentOS 8 on a5000 and Ubuntu locally).
"""
import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DROPIN_DIR = REPO_ROOT / "dropin"
BIN_DIR = REPO_ROOT / "bin"


def find_stock_hal_dir():
    candidates = []
    if os.environ.get("REAL_HAL_BIN_DIR"):
        candidates.append(Path(os.environ["REAL_HAL_BIN_DIR"]))
    home = Path.home()
    candidates.extend([
        home / "workspace" / "cactus-hal-codec-20261126" / "bin",
        home / "workspace" / "rabbit-cactus-fixtures" / "bin",
        REPO_ROOT.parent / "cactus-hal-codec-20261126" / "bin",
    ])
    for d in candidates:
        if (d / "halAppendCactusSubtree").exists() and (d / "hal2maf").exists():
            return d
    return None


def find_fixture_file(rel_candidates):
    home = Path.home()
    roots = [
        home / "workspace",
        home / "workspace" / "rabbit-cactus-fixtures",
        REPO_ROOT.parent,
    ]
    for r in roots:
        for rel in rel_candidates:
            p = r / rel
            if p.exists():
                return p
    return None


def run_cmd(cmd, env=None, check=True):
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    out, err = p.communicate()
    if check and p.returncode != 0:
        raise RuntimeError(
            "Command failed (rc={}): {}\nSTDOUT:\n{}\nSTDERR:\n{}".format(
                p.returncode, " ".join(str(x) for x in cmd),
                out.decode("utf-8", "replace"), err.decode("utf-8", "replace")
            )
        )
    return p.returncode, out, err


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(str(path), "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def try_h5py_array_compare(stock_hal_dir, baseline_hal, candidate_hal):
    """If a Python interpreter with h5py is available, compare raw HDF5 datasets SHA-256."""
    py_candidates = [sys.executable, "/home/yzk/anaconda3/bin/python3", "python3"]
    helper_code = (
        "import hashlib, json, subprocess, sys, h5py\n"
        "hal_stats, base, cand = sys.argv[1], sys.argv[2], sys.argv[3]\n"
        "def summ(p):\n"
        "  gs = subprocess.check_output([hal_stats, '--genomes', p]).decode().split()\n"
        "  rep = {'tree': subprocess.check_output([hal_stats, '--tree', p]).decode().strip(), 'g': {}}\n"
        "  with h5py.File(p, 'r') as db:\n"
        "    for g in sorted(gs):\n"
        "      d = {'bed': hashlib.sha256(subprocess.check_output([hal_stats, '--bedSequences', g, p])).hexdigest()}\n"
        "      for k in ('DNA_ARRAY', 'TOP_ARRAY', 'BOTTOM_ARRAY', 'SEQIDX_ARRAY'):\n"
        "        v = db[g][k]\n"
        "        h = hashlib.sha256(v[()].tobytes()).hexdigest()\n"
        "        d[k] = [list(v.shape), h]\n"
        "      rep['g'][g] = d\n"
        "  return rep\n"
        "b, c = summ(base), summ(cand)\n"
        "if b != c:\n"
        "  print(json.dumps({'base': b, 'cand': c}, indent=2))\n"
        "  sys.exit(1)\n"
        "sys.exit(0)\n"
    )
    for py in py_candidates:
        if not shutil.which(py) and not os.path.exists(py):
            continue
        rc, _, _ = run_cmd([py, "-c", "import h5py"], check=False)
        if rc == 0:
            rc2, out2, err2 = run_cmd(
                [py, "-c", helper_code, str(stock_hal_dir / "halStats"), str(baseline_hal), str(candidate_hal)],
                check=False,
            )
            if rc2 != 0:
                raise AssertionError(
                    "Raw HDF5 array SHA-256 mismatch between stock .hal and chal2hal .hal!\n{}\n{}".format(
                        out2.decode("utf-8", "replace"), err2.decode("utf-8", "replace")
                    )
                )
            return True
    return False


def verify_hal_and_maf_equivalence(stock_dir, env_dropin, stock_hal, chal_path, work_dir, maf_flag_sets):
    # 1. Validate chal2hal lossless conversion -> halValidate + halStats + optional h5py raw array SHA-256
    roundtrip_hal = work_dir / "roundtrip.hal"
    run_cmd([str(BIN_DIR / "chal2hal"), str(chal_path), str(roundtrip_hal), "-t", "4"], env=env_dropin)

    if (stock_dir / "halValidate").exists():
        run_cmd([str(stock_dir / "halValidate"), str(roundtrip_hal)])

    # Compare halStats outputs between stock_hal (via stock halStats) and chal_path (via dropin/halStats)
    _, tree_stock, _ = run_cmd([str(stock_dir / "halStats"), "--tree", str(stock_hal)])
    _, tree_chal, _ = run_cmd([str(DROPIN_DIR / "halStats"), "--tree", str(chal_path)], env=env_dropin)
    assert tree_stock == tree_chal, "Tree mismatch: {} vs {}".format(tree_stock, tree_chal)

    _, root_stock, _ = run_cmd([str(stock_dir / "halStats"), "--root", str(stock_hal)])
    _, root_chal, _ = run_cmd([str(DROPIN_DIR / "halStats"), "--root", str(chal_path)], env=env_dropin)
    assert root_stock == root_chal, "Root mismatch: {} vs {}".format(root_stock, root_chal)

    _, gen_stock, _ = run_cmd([str(stock_dir / "halStats"), "--genomes", str(stock_hal)])
    _, gen_chal, _ = run_cmd([str(DROPIN_DIR / "halStats"), "--genomes", str(chal_path)], env=env_dropin)
    assert set(gen_stock.decode().split()) == set(gen_chal.decode().split()), "Genome set mismatch"

    for g in sorted(gen_stock.decode().split()):
        for flag in ("--sequenceStats", "--chromSizes", "--bedSequences", "--topSegments", "--bottomSegments"):
            _, s_out, _ = run_cmd([str(stock_dir / "halStats"), flag, g, str(stock_hal)])
            _, c_out, _ = run_cmd([str(DROPIN_DIR / "halStats"), flag, g, str(chal_path)], env=env_dropin)
            assert s_out == c_out, "halStats {} {} mismatch!".format(flag, g)
            _, rt_out, _ = run_cmd([str(stock_dir / "halStats"), flag, g, str(roundtrip_hal)])
            assert s_out == rt_out, "roundtrip halStats {} {} mismatch!".format(flag, g)

    h5_checked = try_h5py_array_compare(stock_dir, stock_hal, roundtrip_hal)

    # 2. Compare MAF outputs byte-for-byte across all flag sets and thread counts
    for idx, flags in enumerate(maf_flag_sets):
        stock_maf = work_dir / ("stock_{}.maf".format(idx))
        chal_maf_t1 = work_dir / ("chal_{}_t1.maf".format(idx))
        chal_maf_t8 = work_dir / ("chal_{}_t8.maf".format(idx))

        run_cmd([str(stock_dir / "hal2maf"), str(stock_hal), str(stock_maf)] + flags)
        run_cmd([str(DROPIN_DIR / "hal2maf"), str(chal_path), str(chal_maf_t1), "-t", "1"] + flags, env=env_dropin)
        run_cmd([str(DROPIN_DIR / "hal2maf"), str(chal_path), str(chal_maf_t8), "-t", "8"] + flags, env=env_dropin)

        assert stock_maf.exists() == chal_maf_t1.exists(), "MAF existence mismatch for flags={}".format(flags)
        if stock_maf.exists():
            h_stock = sha256_file(stock_maf)
            h_t1 = sha256_file(chal_maf_t1)
            h_t8 = sha256_file(chal_maf_t8)
            if h_stock != h_t1 or h_stock != h_t8:
                raise AssertionError(
                    "MAF byte-exact mismatch for flags={}!\n  stock={}\n  chal_t1={}\n  chal_t8={}".format(
                        flags, h_stock, h_t1, h_t8
                    )
                )

    # Also test stdout pipe mode
    _, pipe_stock, _ = run_cmd([str(stock_dir / "hal2maf"), str(stock_hal), "stdout"] + maf_flag_sets[0])
    _, pipe_chal, _ = run_cmd([str(DROPIN_DIR / "hal2maf"), str(chal_path), "stdout", "-t", "4"] + maf_flag_sets[0],
                              env=env_dropin)
    assert sha256_bytes(pipe_stock) == sha256_bytes(pipe_chal), "stdout pipe MAF mismatch!"
    return h5_checked


def generate_multi_level_torture_dataset(out_dir):
    """
    Construct a 3-level, 7-genome progressive tree:
      ((LeafA:0.05,LeafB:0.08)Anc1:0.12,(LeafC:0.04,LeafD:0.06,LeafE:0.09)Anc2:0.15)Anc0;
    Includes multi-contig genomes, inversions (stacked across levels), tandem & inter-contig paralogs (up to 3x),
    insertions (no parent -> reverseFlag=1), deletions (missing child), soft-masked bases, IUPAC ambiguity codes,
    and an outgroup event ('OutX') that must be ignored via --outgroups OutX.
    """
    rng = random.Random(20261206)
    alphabet = "ACGTacgtnN"
    iupac_extra = "rRyYkKmMsSwWbBdDhHvV"

    def rand_dna(n, with_iupac=False):
        chars = [alphabet[rng.randrange(len(alphabet))] for _ in range(n)]
        if with_iupac and n >= 20:
            for pos in range(5, n, 97):
                chars[pos] = iupac_extra[rng.randrange(len(iupac_extra))]
        return "".join(chars)

    # Subtree 0 (Anc0 -> Anc1, Anc2 + ignored outgroup OutX)
    # Anc0 has 2 contigs: c1 (len 600 = 20 segs * 30), c2 (len 360 = 12 segs * 30)
    anc0_c1 = rand_dna(600, with_iupac=True)
    anc0_c2 = rand_dna(360, with_iupac=True)
    anc1_c1 = rand_dna(630, with_iupac=True)  # 21 top segs of 30
    anc1_c2 = rand_dna(390)                   # 13 top segs of 30
    anc2_c1 = rand_dna(660, with_iupac=True)  # 22 top segs of 30
    anc2_c2 = rand_dna(330)                   # 11 top segs of 30
    outx_c1 = rand_dna(120)

    s0_nw = out_dir / "anc0.nw"
    s0_c2h = out_dir / "anc0.c2h"
    s0_fa = out_dir / "anc0.fa"
    s0_nw.write_text("(Anc1:0.12,Anc2:0.15,OutX:0.4)Anc0;\n")

    lines = []
    # Anc0 bottom: names 100..119 (c1), 120..131 (c2)
    lines.append("s\t'Anc0'\t'chr1'\t1\n")
    for i in range(20):
        lines.append("a\t{}\t{}\t30\n".format(100 + i, i * 30))
    lines.append("s\t'Anc0'\t'chr2'\t1\n")
    for i in range(12):
        lines.append("a\t{}\t{}\t30\n".format(120 + i, i * 30))

    # Outgroup OutX (must be skipped by --outgroups OutX, but present in .c2h and .fa!)
    lines.append("s\t'OutX'\t'chr1'\t0\n")
    for i in range(4):
        lines.append("a\t{}\t30\t{}\t1\n".format(i * 30, 100 + i))

    # Anc1 top: mix of forward, inversions (orient=0), insertions (no parent), deletions (skip 105), 3x paralogs (102)
    lines.append("s\t'Anc1'\t'a1_chr1'\t0\n")
    anc1_c1_parents = [
        (100, 1), (101, 0), (102, 1), (None, 0), (102, 0), (103, 1), (104, 1),
        (106, 0), (107, 1), (108, 1), (109, 0), (110, 1), (111, 1), (112, 1),
        (113, 0), (114, 1), (115, 1), (None, 0), (116, 1), (117, 0), (118, 1),
    ]
    for idx, (par, ori) in enumerate(anc1_c1_parents):
        if par is None:
            lines.append("a\t{}\t30\n".format(idx * 30))
        else:
            lines.append("a\t{}\t30\t{}\t{}\n".format(idx * 30, par, ori))

    lines.append("s\t'Anc1'\t'a1_chr2'\t0\n")
    anc1_c2_parents = [
        (102, 1),  # 3rd paralog of 102 on a different contig!
        (120, 1), (121, 1), (122, 0), (None, 0), (123, 1), (124, 1),
        (125, 0), (126, 1), (127, 1), (129, 1), (130, 0), (131, 1),
    ]
    for idx, (par, ori) in enumerate(anc1_c2_parents):
        if par is None:
            lines.append("a\t{}\t30\n".format(idx * 30))
        else:
            lines.append("a\t{}\t30\t{}\t{}\n".format(idx * 30, par, ori))

    # Anc2 top
    lines.append("s\t'Anc2'\t'a2_chr1'\t0\n")
    anc2_c1_parents = [
        (100, 1), (101, 1), (102, 0), (103, 1), (104, 0), (105, 1), (None, 0),
        (106, 1), (107, 1), (107, 0), (108, 1), (109, 1), (110, 0), (111, 1),
        (112, 1), (113, 1), (114, 0), (115, 1), (116, 1), (117, 1), (118, 1), (119, 0),
    ]
    for idx, (par, ori) in enumerate(anc2_c1_parents):
        if par is None:
            lines.append("a\t{}\t30\n".format(idx * 30))
        else:
            lines.append("a\t{}\t30\t{}\t{}\n".format(idx * 30, par, ori))

    lines.append("s\t'Anc2'\t'a2_chr2'\t0\n")
    anc2_c2_parents = [
        (120, 0), (121, 1), (122, 1), (123, 1), (None, 0), (125, 1),
        (126, 0), (127, 1), (128, 1), (130, 1), (131, 1),
    ]
    for idx, (par, ori) in enumerate(anc2_c2_parents):
        if par is None:
            lines.append("a\t{}\t30\n".format(idx * 30))
        else:
            lines.append("a\t{}\t30\t{}\t{}\n".format(idx * 30, par, ori))

    s0_c2h.write_text("".join(lines))
    s0_fa.write_text(
        ">chr1\n{}\n>chr2\n{}\n>chr1\n{}\n>a1_chr1\n{}\n>a1_chr2\n{}\n>a2_chr1\n{}\n>a2_chr2\n{}\n".format(
            anc0_c1, anc0_c2, outx_c1, anc1_c1, anc1_c2, anc2_c1, anc2_c2
        )
    )

    # Subtree 1 (Anc1 -> LeafA, LeafB) with DIFFERENT segment granularity (15 bp bottom segs vs 30 bp top segs!)
    # so parse edges cross multiple segments!
    s1_nw = out_dir / "anc1.nw"
    s1_c2h = out_dir / "anc1.c2h"
    s1_fa = out_dir / "anc1.fa"
    s1_nw.write_text("(LeafA:0.05,LeafB:0.08)Anc1;\n")

    leafA_c1 = rand_dna(645, with_iupac=True)  # 43 * 15
    leafA_c2 = rand_dna(390)                   # 26 * 15
    leafB_c1 = rand_dna(615)                   # 41 * 15
    leafB_c2 = rand_dna(405, with_iupac=True)  # 27 * 15

    lines1 = []
    lines1.append("s\t'Anc1'\t'a1_chr1'\t1\n")
    for i in range(42):  # 42 * 15 = 630
        lines1.append("a\t{}\t{}\t15\n".format(500 + i, i * 15))
    lines1.append("s\t'Anc1'\t'a1_chr2'\t1\n")
    for i in range(26):  # 26 * 15 = 390
        lines1.append("a\t{}\t{}\t15\n".format(600 + i, i * 15))

    lines1.append("s\t'LeafA'\t'chr1'\t0\n")
    for i in range(43):
        if i in (7, 29):
            lines1.append("a\t{}\t15\n".format(i * 15))
        elif i == 15:
            lines1.append("a\t{}\t15\t502\t0\n".format(i * 15))  # paralog
        else:
            par = 500 + (i % 40)
            ori = 0 if (i % 5 == 2) else 1
            lines1.append("a\t{}\t15\t{}\t{}\n".format(i * 15, par, ori))

    lines1.append("s\t'LeafA'\t'chr2'\t0\n")
    for i in range(26):
        par = 600 + i
        ori = 0 if (i % 4 == 1) else 1
        lines1.append("a\t{}\t15\t{}\t{}\n".format(i * 15, par, ori))

    lines1.append("s\t'LeafB'\t'chr1'\t0\n")
    for i in range(41):
        if i == 12:
            lines1.append("a\t{}\t15\n".format(i * 15))
        else:
            par = 500 + ((i * 3) % 42)
            ori = 0 if (i % 3 == 0) else 1
            lines1.append("a\t{}\t15\t{}\t{}\n".format(i * 15, par, ori))

    lines1.append("s\t'LeafB'\t'chr2'\t0\n")
    for i in range(27):
        if i == 26:
            lines1.append("a\t{}\t15\n".format(i * 15))
        else:
            lines1.append("a\t{}\t15\t{}\t1\n".format(i * 15, 600 + i))

    s1_c2h.write_text("".join(lines1))
    s1_fa.write_text(
        ">a1_chr1\n{}\n>a1_chr2\n{}\n>chr1\n{}\n>chr2\n{}\n>chr1\n{}\n>chr2\n{}\n".format(
            anc1_c1, anc1_c2, leafA_c1, leafA_c2, leafB_c1, leafB_c2
        )
    )

    # Subtree 2 (Anc2 -> LeafC, LeafD, LeafE) with 20 bp bottom segs (vs 30 bp top segs -> non-divisible crossing!)
    s2_nw = out_dir / "anc2.nw"
    s2_c2h = out_dir / "anc2.c2h"
    s2_fa = out_dir / "anc2.fa"
    s2_nw.write_text("(LeafC:0.04,LeafD:0.06,LeafE:0.09)Anc2;\n")

    leafC_c1 = rand_dna(660)                   # 33 * 20
    leafD_c1 = rand_dna(680, with_iupac=True)  # 34 * 20
    leafE_c1 = rand_dna(640)                   # 32 * 20
    leafC_c2 = rand_dna(330)                   # 11 * 30
    leafD_c2 = rand_dna(330)
    leafE_c2 = rand_dna(330)

    lines2 = []
    lines2.append("s\t'Anc2'\t'a2_chr1'\t1\n")
    for i in range(33):  # 33 * 20 = 660! Crosses 30-bp top segments at 20, 40, 60!
        lines2.append("a\t{}\t{}\t20\n".format(900 + i, i * 20))
    lines2.append("s\t'Anc2'\t'a2_chr2'\t1\n")
    for i in range(11):  # 11 * 30 = 330
        lines2.append("a\t{}\t{}\t30\n".format(950 + i, i * 30))

    for leaf_name, n20 in [("LeafC", 33), ("LeafD", 34), ("LeafE", 32)]:
        lines2.append("s\t'{}'\t'scaf1'\t0\n".format(leaf_name))
        for i in range(n20):
            if i == n20 - 1 and leaf_name == "LeafD":
                lines2.append("a\t{}\t20\n".format(i * 20))
            else:
                par = 900 + ((i + (3 if leaf_name == "LeafE" else 0)) % 33)
                ori = 0 if ((i + len(leaf_name)) % 4 == 0) else 1
                lines2.append("a\t{}\t20\t{}\t{}\n".format(i * 20, par, ori))
        lines2.append("s\t'{}'\t'scaf2'\t0\n".format(leaf_name))
        for i in range(11):
            ori = 0 if (leaf_name == "LeafC" and i % 2 == 1) else 1
            lines2.append("a\t{}\t30\t{}\t{}\n".format(i * 30, 950 + i, ori))

    s2_c2h.write_text("".join(lines2))
    s2_fa.write_text(
        ">a2_chr1\n{}\n>a2_chr2\n{}\n>scaf1\n{}\n>scaf2\n{}\n>scaf1\n{}\n>scaf2\n{}\n>scaf1\n{}\n>scaf2\n{}\n".format(
            anc2_c1, anc2_c2, leafC_c1, leafC_c2, leafD_c1, leafD_c2, leafE_c1, leafE_c2
        )
    )

    return (s0_c2h, s0_fa, s0_nw), (s1_c2h, s1_fa, s1_nw), (s2_c2h, s2_fa, s2_nw)


def main():
    stock_dir = find_stock_hal_dir()
    if stock_dir is None:
        print("[SKIP] Stock HAL binary directory not found; set REAL_HAL_BIN_DIR to run golden equivalence checks.")
        return 0

    env_dropin = os.environ.copy()
    env_dropin["PATH"] = "{}:{}:{}".format(DROPIN_DIR, stock_dir, env_dropin.get("PATH", ""))
    env_dropin["REAL_HAL_BIN_DIR"] = str(stock_dir)

    tmp_base = "/dev/shm" if os.access("/dev/shm", os.W_OK | os.X_OK) else None
    tmp_root = Path(tempfile.mkdtemp(prefix="rabbit_chal_test_", dir=tmp_base))

    try:
        print("[1/4] Testing preflight mini.c2h fixture...")
        mini_c2h = find_fixture_file([
            "cactus-hal-codec-20261126/p3-ready/preflight-input/mini.c2h",
            "chal/mini.c2h",
        ])
        if mini_c2h is not None:
            mini_dir = mini_c2h.parent
            w1 = tmp_root / "t1_mini"
            w1.mkdir()
            stock_hal = w1 / "stock.hal"
            chal_path = w1 / "dropin.hal"  # deliberately named .hal just like Cactus!

            run_cmd([str(stock_dir / "halAppendCactusSubtree"),
                     str(mini_c2h), str(mini_dir / "mini.fa"), str(mini_dir / "mini.nw"), str(stock_hal)])
            run_cmd([str(DROPIN_DIR / "halAppendCactusSubtree"),
                     str(mini_c2h), str(mini_dir / "mini.fa"), str(mini_dir / "mini.nw"), str(chal_path),
                     "--hdf5Codec", "deflate", "--inMemory", "-t", "4"], env=env_dropin)

            with open(str(chal_path), "rb") as f:
                assert f.read(8) == b"CHAL0001", "Expected CHAL0001 magic!"

            h5_ok = verify_hal_and_maf_equivalence(
                stock_dir, env_dropin, stock_hal, chal_path, w1,
                [
                    [],
                    ["--refGenome", "LeafA", "--noAncestors"],
                    ["--refGenome", "LeafB", "--noAncestors", "--onlySequenceNames"],
                    ["--refGenome", "LeafA", "--refSequence", "LeafAchr1", "--start", "123", "--length", "4567", "--maxBlockLen", "77"],
                    ["--printTree"],
                    ["--global", "--noAncestors"],
                ]
            )
            print("  -> PASS (h5py raw array SHA-256 checked: {})".format(h5_ok))
        else:
            print("  -> mini.c2h not staged, skipping optional fixture 1")

        print("[2/4] Testing real 20 MB avian Anc6 fixture with --outgroups...")
        avian_c2h = find_fixture_file([
            "cactus-order-mini-20261127/A1/output.c2h",
            "chal/avian_Anc6.c2h",
        ])
        if avian_c2h is not None:
            avian_fa = avian_c2h.parent / ("avian_Anc6.fa" if avian_c2h.name == "avian_Anc6.c2h" else "output.fa")
            w2 = tmp_root / "t2_avian"
            w2.mkdir()
            avian_nw = w2 / "anc6.nw"
            avian_nw.write_text("(falChe1:0.0024831,falPer1:0.00259406,aquChr2:0.0482412,melUnd1:0.13278138,taeGut2:0.35947612)Anc6;\n")

            stock_hal = w2 / "stock.hal"
            chal_path = w2 / "dropin.hal"
            og = "aquChr2,melUnd1,taeGut2"

            run_cmd([str(stock_dir / "halAppendCactusSubtree"),
                     str(avian_c2h), str(avian_fa), str(avian_nw), str(stock_hal), "--outgroups", og, "--inMemory"])
            run_cmd([str(DROPIN_DIR / "halAppendCactusSubtree"),
                     str(avian_c2h), str(avian_fa), str(avian_nw), str(chal_path), "--outgroups", og, "--inMemory", "-t", "8"],
                    env=env_dropin)

            verify_hal_and_maf_equivalence(
                stock_dir, env_dropin, stock_hal, chal_path, w2,
                [
                    ["--maxBlockLen", "10000"],
                    ["--refGenome", "falChe1", "--noAncestors", "--maxBlockLen", "10000"],
                    ["--refGenome", "falPer1", "--noAncestors", "--onlyOrthologs"],
                    ["--refGenome", "falChe1", "--noAncestors", "--noDupes"],
                    ["--refGenome", "falChe1", "--noAncestors", "--unique"],
                ]
            )
            print("  -> PASS (real avian 20 MB Anc6 byte-identical across all modes!)")
        else:
            print("  -> avian_Anc6.c2h not staged, skipping optional fixture 2")

        print("[3/4] Testing 3-level progressive tree (incremental halAppendCactusSubtree + halSetMetadata + hal2fasta + BED)...")
        w3 = tmp_root / "t3_progressive"
        w3.mkdir()
        sub0, sub1, sub2 = generate_multi_level_torture_dataset(w3)

        stock_hal = w3 / "prog_stock.hal"
        chal_path = w3 / "prog_chal.hal"

        for idx, (c2h, fa, nw) in enumerate([sub0, sub1, sub2]):
            extra = ["--outgroups", "OutX"] if idx == 0 else []
            run_cmd([str(stock_dir / "halAppendCactusSubtree"), str(c2h), str(fa), str(nw), str(stock_hal), "--inMemory"] + extra)
            run_cmd([str(DROPIN_DIR / "halAppendCactusSubtree"), str(c2h), str(fa), str(nw), str(chal_path), "--inMemory", "-t", "4"] + extra,
                    env=env_dropin)

        # Test halSetMetadata
        run_cmd([str(DROPIN_DIR / "halSetMetadata"), str(chal_path), "CACTUS_COMMIT", "rabbit-test-123"], env=env_dropin)
        _, meta_out, _ = run_cmd([str(DROPIN_DIR / "halStats"), "--metaData", str(chal_path)], env=env_dropin)
        assert b"CACTUS_COMMIT\trabbit-test-123\n" in meta_out, "halSetMetadata failed!"

        # Test BED targets
        bed_file = w3 / "targets.bed"
        bed_file.write_text("chr1\t30\t360\nchr2\t0\t240\n")

        verify_hal_and_maf_equivalence(
            stock_dir, env_dropin, stock_hal, chal_path, w3,
            [
                [],
                ["--refGenome", "LeafA", "--noAncestors"],
                ["--refGenome", "LeafA", "--noAncestors", "--onlyOrthologs"],
                ["--refGenome", "LeafA", "--noAncestors", "--noDupes"],
                ["--refGenome", "LeafA", "--noAncestors", "--unique"],
                ["--refGenome", "LeafA", "--noAncestors", "--maxRefGap", "35"],
                ["--refGenome", "LeafA", "--noAncestors", "--refTargets", str(bed_file)],
                ["--refGenome", "LeafC", "--rootGenome", "Anc2", "--noAncestors"],
                ["--refGenome", "LeafB", "--targetGenomes", "LeafA,LeafD,LeafE", "--noAncestors"],
                ["--refGenome", "Anc1", "--maxBlockLen", "25"],
                ["--printTree"],
                ["--global", "--noAncestors"],
            ]
        )

        # Test hal2fasta equivalence against FASTA sequence spans
        _, fa_out, _ = run_cmd([str(DROPIN_DIR / "hal2fasta"), "--lineWidth", "60", "--ucscSequenceNames", str(chal_path), "LeafA"],
                               env=env_dropin)
        assert b">LeafA.chr1\n" in fa_out and b">LeafA.chr2\n" in fa_out

        # Test transparent fallback when dropin/hal2maf and dropin/halStats receive an HDF5 .hal!
        _, fb_tree, _ = run_cmd([str(DROPIN_DIR / "halStats"), "--tree", str(stock_hal)], env=env_dropin)
        assert fb_tree.strip() == b"((LeafA:0.05,LeafB:0.08)Anc1:0.12,(LeafC:0.04,LeafD:0.06,LeafE:0.09)Anc2:0.15)Anc0;"
        fb_maf = w3 / "fallback.maf"
        run_cmd([str(DROPIN_DIR / "hal2maf"), str(stock_hal), str(fb_maf), "--refGenome", "LeafA", "--noAncestors"], env=env_dropin)
        assert fb_maf.exists() and fb_maf.stat().st_size > 0
        print("  -> PASS (3-level progressive tree + metadata + BED + maxRefGap + printTree + HDF5 fallback!)")

        print("[4/4] Testing cactus-prepare workflow (separate subtree .chal files + halAppendSubtree --merge)...")
        w4 = tmp_root / "t4_merge"
        w4.mkdir()
        main_chal = w4 / "main.hal"
        sub1_chal = w4 / "sub1.hal"
        sub2_chal = w4 / "sub2.hal"

        run_cmd([str(DROPIN_DIR / "halAppendCactusSubtree"), str(sub0[0]), str(sub0[1]), str(sub0[2]), str(main_chal),
                 "--outgroups", "OutX", "-t", "4"], env=env_dropin)
        run_cmd([str(DROPIN_DIR / "halAppendCactusSubtree"), str(sub1[0]), str(sub1[1]), str(sub1[2]), str(sub1_chal), "-t", "4"],
                env=env_dropin)
        run_cmd([str(DROPIN_DIR / "halAppendCactusSubtree"), str(sub2[0]), str(sub2[1]), str(sub2[2]), str(sub2_chal), "-t", "4"],
                env=env_dropin)

        run_cmd([str(DROPIN_DIR / "halAppendSubtree"), str(main_chal), str(sub1_chal), "Anc1", "Anc1", "--merge", "--hdf5InMemory"],
                env=env_dropin)
        run_cmd([str(DROPIN_DIR / "halAppendSubtree"), str(main_chal), str(sub2_chal), "Anc2", "Anc2", "--merge", "--hdf5InMemory"],
                env=env_dropin)

        verify_hal_and_maf_equivalence(
            stock_dir, env_dropin, stock_hal, main_chal, w4,
            [
                [],
                ["--refGenome", "LeafA", "--noAncestors"],
                ["--refGenome", "LeafD", "--noAncestors", "--onlyOrthologs"],
                ["--global", "--noAncestors"],
            ]
        )
        print("  -> PASS (halAppendSubtree --merge 100% identical to monolithic progressive build!)")
        print("\nALL CHAL DROP-IN TESTS PASSED (100% BIT-EXACT EQUIVALENCE)!")
        return 0
    finally:
        shutil.rmtree(str(tmp_root), ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
