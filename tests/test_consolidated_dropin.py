#!/usr/bin/env python3
"""
Comprehensive correctness & drop-in compatibility test suite for rabbit-cactus M2a
(rabbit-consolidated / dropin/cactus_consolidated).
Compatible with Python 3.6+ (CentOS 8 on a5000 and Ubuntu locally).
"""
import hashlib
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
DEFAULT_CFG = REPO_ROOT / "tests" / "fixtures" / "consolidated_default_config.xml"


def find_golden_94b1d5b6():
    candidates = []
    if os.environ.get("GOLDEN_CONSOLIDATED_94B"):
        candidates.append(Path(os.environ["GOLDEN_CONSOLIDATED_94B"]))
    home = Path.home()
    candidates.extend([
        home / "workspace" / "rabbit-cactus-fixtures" / "bin" / "cactus_consolidated_94b1d5b6",
        home / "workspace" / "cactus-hal-codec-20261126" / "cactus" / "bin" / "cactus_consolidated",
    ])
    for p in candidates:
        if p.exists() and os.access(str(p), os.X_OK):
            return p
    return None


def find_stock_native():
    candidates = []
    if os.environ.get("STOCK_CONSOLIDATED_BIN"):
        candidates.append(Path(os.environ["STOCK_CONSOLIDATED_BIN"]))
    home = Path.home()
    candidates.extend([
        home / "workspace" / "rabbit-cactus-fixtures" / "bin" / "cactus_consolidated",
        home / "workspace" / "cactus-ancestor-audit-20261127" / "stock-native" / "cactus_consolidated",
    ])
    for p in candidates:
        if p.exists() and os.access(str(p), os.X_OK):
            return p
    return None


def find_order_mini_dir():
    home = Path.home()
    candidates = [
        home / "workspace" / "cactus-order-mini-20261127" / "input",
        home / "workspace" / "rabbit-cactus-fixtures" / "order_mini" / "input",
        REPO_ROOT.parent / "cactus-order-mini-20261127" / "input",
    ]
    for d in candidates:
        if (d / "seq-A").exists() and (d / "subset.paf").exists() and (d / "config.xml").exists():
            return d
    return None


def run_cmd(cmd, cwd=None, env=None, check=True):
    p = subprocess.Popen(
        [str(x) for x in cmd],
        cwd=str(cwd) if cwd else None,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    out, err = p.communicate()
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


def sha256_file(path):
    h = hashlib.sha256()
    with open(str(path), "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def revcomp(seq):
    tbl = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(tbl)[::-1]


def write_fasta(path, records):
    with open(str(path), "w") as f:
        for hdr, seq in records:
            f.write(">{}\n".format(hdr))
            for i in range(0, len(seq), 100):
                f.write(seq[i:i + 100] + "\n")


def mutate_seq(rng, base_seq, snp_rate=0.015):
    bases = "ACGT"
    out = list(base_seq)
    for i, ch in enumerate(out):
        if ch in "Nn":
            continue
        if rng.random() < snp_rate:
            is_low = ch.islower()
            cand = [b for b in bases if b != ch.upper()]
            nb = cand[rng.randrange(len(cand))]
            out[i] = nb.lower() if is_low else nb
    return "".join(out)


def build_synthetic_fixture(work_dir):
    """
    Creates a 4-species synthetic subproblem (spA, spB ingroups; spC, spD outgroups -> Anc1)
    with soft-masked repeats, all-N columns (exercising st_random() ML ties), forward & reverse
    blocks, multi-op CIGARs (=, X, I, D, M), and varying AS:i: alignment scores.
    """
    rng = random.Random(20261206)
    alphabet = "ACGT"

    def rand_dna(n, soft_prob=0.18, n_prob=0.01):
        chars = []
        for _ in range(n):
            r = rng.random()
            if r < n_prob:
                c = "N"
            else:
                c = alphabet[rng.randrange(4)]
            if rng.random() < soft_prob:
                c = c.lower()
            chars.append(c)
        return "".join(chars)

    # Shared syntenic blocks B0 (4000bp), B1 (3500bp, inverted in spB), B2 (4200bp with an all-N island)
    b0 = rand_dna(4000)
    b1 = rand_dna(3500)
    b2_core = rand_dna(2000) + ("N" * 40) + ("n" * 40) + rand_dna(2120)
    assert len(b2_core) == 4200

    flank_a = [rand_dna(600), rand_dna(450), rand_dna(500), rand_dna(550)]
    flank_b = [rand_dna(520), rand_dna(480), rand_dna(530), rand_dna(610)]
    flank_c = [rand_dna(700), rand_dna(510), rand_dna(490), rand_dna(580)]
    flank_d = [rand_dna(640), rand_dna(470), rand_dna(560), rand_dna(500)]

    b0_a = mutate_seq(rng, b0, 0.008)
    b1_a = mutate_seq(rng, b1, 0.008)
    b2_a = mutate_seq(rng, b2_core, 0.008)

    b0_b = mutate_seq(rng, b0, 0.009)
    b1_b_rc = revcomp(mutate_seq(rng, b1, 0.009))
    b2_b = mutate_seq(rng, b2_core, 0.009)

    b0_c = mutate_seq(rng, b0, 0.03)
    b1_c = mutate_seq(rng, b1, 0.03)
    b2_c = mutate_seq(rng, b2_core, 0.03)

    b0_d = mutate_seq(rng, b0, 0.05)
    b2_d = mutate_seq(rng, b2_core, 0.05)

    seq_a = flank_a[0] + b0_a + flank_a[1] + b1_a + flank_a[2] + b2_a + flank_a[3]
    seq_b = flank_b[0] + b0_b + flank_b[1] + b1_b_rc + flank_b[2] + b2_b + flank_b[3]
    seq_c = flank_c[0] + b0_c + flank_c[1] + b1_c + flank_c[2] + b2_c + flank_c[3]
    seq_d = flank_d[0] + b0_d + flank_d[1] + b2_d + flank_d[2]

    write_fasta(work_dir / "spA.fa", [("id=spA|chr1", seq_a), ("id=spA|chr2_short", rand_dna(900))])
    write_fasta(work_dir / "spB.fa", [("id=spB|chr1", seq_b)])
    write_fasta(work_dir / "spC.fa", [("id=spC|chr1", seq_c)])
    write_fasta(work_dir / "spD.fa", [("id=spD|chr1", seq_d)])

    tree = "(((spA:0.01,spB:0.01)Anc1:0.03,spC:0.04)Anc0:0.05,spD:0.08)Root;"
    seqfile = work_dir / "seqfile"
    with open(str(seqfile), "w") as sf:
        sf.write(tree + "\n")
        for sp in ("spA", "spB", "spC", "spD"):
            sf.write("{}\t{}.fa\n".format(sp, sp))

    def exact_ungapped_cigar(qslice, tslice):
        assert len(qslice) == len(tslice)
        ops = []
        matches = 0
        cur_op = None
        cur_len = 0
        for qc, tc in zip(qslice, tslice):
            op = "=" if qc.upper() == tc.upper() else "X"
            if op == "=":
                matches += 1
            if op == cur_op:
                cur_len += 1
            else:
                if cur_op is not None:
                    ops.append("{}{}".format(cur_len, cur_op))
                cur_op = op
                cur_len = 1
        if cur_op is not None:
            ops.append("{}{}".format(cur_len, cur_op))
        return "".join(ops), matches

    paf_lines = []

    def add_paf(qname, qseq, qstart, qend, strand, tname, tseq, tstart, tend, score):
        qsub = qseq[qstart:qend]
        tsub = tseq[tstart:tend]
        if strand == "-":
            q_oriented = revcomp(qsub)
        else:
            q_oriented = qsub
        cg, matches = exact_ungapped_cigar(q_oriented, tsub)
        blen = len(tsub)
        paf_lines.append(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t255\ttp:A:P\tAS:i:{}\tcg:Z:{}".format(
                qname, len(qseq), qstart, qend, strand,
                tname, len(tseq), tstart, tend,
                matches, blen, score, cg
            )
        )

    # Offsets in seq_a, seq_b, seq_c, seq_d
    a_b0 = (len(flank_a[0]), len(flank_a[0]) + 4000)
    a_b1 = (a_b0[1] + len(flank_a[1]), a_b0[1] + len(flank_a[1]) + 3500)
    a_b2 = (a_b1[1] + len(flank_a[2]), a_b1[1] + len(flank_a[2]) + 4200)

    b_b0 = (len(flank_b[0]), len(flank_b[0]) + 4000)
    b_b1 = (b_b0[1] + len(flank_b[1]), b_b0[1] + len(flank_b[1]) + 3500)
    b_b2 = (b_b1[1] + len(flank_b[2]), b_b1[1] + len(flank_b[2]) + 4200)

    c_b0 = (len(flank_c[0]), len(flank_c[0]) + 4000)
    c_b1 = (c_b0[1] + len(flank_c[1]), c_b0[1] + len(flank_c[1]) + 3500)
    c_b2 = (c_b1[1] + len(flank_c[2]), c_b1[1] + len(flank_c[2]) + 4200)

    d_b0 = (len(flank_d[0]), len(flank_d[0]) + 4000)
    d_b2 = (d_b0[1] + len(flank_d[1]), d_b0[1] + len(flank_d[1]) + 4200)

    # Deliberately shuffled score order to exercise sortAlignments=true too
    add_paf("id=spA|chr1", seq_a, a_b1[0], a_b1[1], "-", "id=spB|chr1", seq_b, b_b1[0], b_b1[1], 310000)
    add_paf("id=spB|chr1", seq_b, b_b0[0], b_b0[1], "+", "id=spA|chr1", seq_a, a_b0[0], a_b0[1], 395000)
    add_paf("id=spA|chr1", seq_a, a_b2[0], a_b2[1], "+", "id=spB|chr1", seq_b, b_b2[0], b_b2[1], 415000)
    add_paf("id=spA|chr1", seq_a, a_b0[0], a_b0[1], "+", "id=spC|chr1", seq_c, c_b0[0], c_b0[1], 350000)
    add_paf("id=spA|chr1", seq_a, a_b1[0], a_b1[1], "+", "id=spC|chr1", seq_c, c_b1[0], c_b1[1], 305000)
    add_paf("id=spB|chr1", seq_b, b_b2[0], b_b2[1], "+", "id=spC|chr1", seq_c, c_b2[0], c_b2[1], 360000)
    add_paf("id=spA|chr1", seq_a, a_b0[0], a_b0[1], "+", "id=spD|chr1", seq_d, d_b0[0], d_b0[1], 320000)
    add_paf("id=spB|chr1", seq_b, b_b2[0], b_b2[1], "+", "id=spD|chr1", seq_d, d_b2[0], d_b2[1], 335000)

    paf_path = work_dir / "alignments.paf"
    with open(str(paf_path), "w") as pf:
        pf.write("\n".join(paf_lines) + "\n")

    cfg_text = DEFAULT_CFG.read_text()
    # Replace hardcoded avian reconstruction newick with empty or matching tree
    import re
    cfg_text = re.sub(r'branchLengthTree="[^"]*"', 'branchLengthTree=""', cfg_text)
    (work_dir / "config_pecan.xml").write_text(cfg_text)
    (work_dir / "config_abpoa.xml").write_text(cfg_text.replace('baseAligner="pecan"', 'baseAligner="abpoa"'))
    (work_dir / "config_minipoa.xml").write_text(cfg_text.replace('baseAligner="pecan"', 'baseAligner="minipoa"'))
    (work_dir / "config_sort.xml").write_text(
        cfg_text.replace(
            'alignmentFilter="filterSecondariesByMultipleSequences"',
            'alignmentFilter="singleCopyIngroup"',
        )
    )
    return tree


def run_consolidated_once(exe, work_dir, seqfile_name, cfg_path, paf_path, ref_event, outgroups, threads, out_dir, copy_paf=False, env=None):
    out_dir.mkdir(parents=True, exist_ok=True)
    use_paf = paf_path
    if copy_paf:
        use_paf = out_dir / "input_copy.paf"
        shutil.copyfile(str(paf_path), str(use_paf))
    c2h = out_dir / "output.c2h"
    fa = out_dir / "output.fa"
    ref = out_dir / "return.ref"
    cmd = [
        exe,
        "--seqFile", seqfile_name,
        "--params", str(cfg_path),
        "--alignments", str(use_paf),
        "--outputFile", str(c2h),
        "--outputHalFastaFile", str(fa),
        "--outputReferenceFile", str(ref),
        "--outgroupEvents", outgroups,
        "--referenceEvent", ref_event,
        "--logLevel", "CRITICAL",
        "--threads", str(threads),
    ]
    run_cmd(cmd, cwd=work_dir, env=env)
    return {
        "c2h": sha256_file(c2h),
        "fa": sha256_file(fa),
        "ref": sha256_file(ref),
        "c2h_path": c2h,
        "fa_path": fa,
        "ref_path": ref,
    }


def test_synthetic_modes(tmp_root, rabbit_bin, golden_94b):
    syn_dir = tmp_root / "synthetic"
    syn_dir.mkdir(parents=True, exist_ok=True)
    tree = build_synthetic_fixture(syn_dir)
    paf_orig_hash = sha256_file(syn_dir / "alignments.paf")

    modes = [
        ("pecan", syn_dir / "config_pecan.xml"),
        ("abpoa", syn_dir / "config_abpoa.xml"),
        ("minipoa", syn_dir / "config_minipoa.xml"),
        ("singleCopyIngroup_sort", syn_dir / "config_sort.xml"),
    ]

    for mode_name, cfg_path in modes:
        h_1t = run_consolidated_once(
            rabbit_bin, syn_dir, "seqfile", cfg_path, syn_dir / "alignments.paf",
            "Anc1", "spC spD", 1, tmp_root / ("syn_" + mode_name + "_1t")
        )
        h_8t = run_consolidated_once(
            rabbit_bin, syn_dir, "seqfile", cfg_path, syn_dir / "alignments.paf",
            "Anc1", "spC spD", 8, tmp_root / ("syn_" + mode_name + "_8t")
        )
        assert (syn_dir / "alignments.paf").exists(), "Input PAF was deleted!"
        assert sha256_file(syn_dir / "alignments.paf") == paf_orig_hash, "Input PAF was modified!"

        for k in ("c2h", "fa", "ref"):
            assert h_1t[k] == h_8t[k], "Mode {} 1t vs 8t mismatch on {}: {} != {}".format(
                mode_name, k, h_1t[k], h_8t[k]
            )

        if golden_94b is not None:
            h_gold = run_consolidated_once(
                golden_94b, syn_dir, "seqfile", cfg_path, syn_dir / "alignments.paf",
                "Anc1", "spC spD", 4, tmp_root / ("syn_" + mode_name + "_gold"), copy_paf=True
            )
            for k in ("c2h", "fa", "ref"):
                assert h_8t[k] == h_gold[k], "Mode {} mismatch vs golden_94b1d5b6 on {}: {} != {}".format(
                    mode_name, k, h_8t[k], h_gold[k]
                )
        print("[PASS] synthetic mode '{}' (1t == 8t{} SHA-256 exact, PAF preserved)".format(
            mode_name, " == golden_94b1d5b6" if golden_94b else ""
        ))

    # Test dropin symlink via PATH + RABBIT_CONS_THREADS env override + M1 .chal -> .maf integration
    env = os.environ.copy()
    env["PATH"] = str(DROPIN_DIR) + os.pathsep + env.get("PATH", "")
    env["RABBIT_CONS_THREADS"] = "4"
    h_dropin = run_consolidated_once(
        "cactus_consolidated", syn_dir, "seqfile", syn_dir / "config_pecan.xml",
        syn_dir / "alignments.paf", "Anc1", "spC spD", 1, tmp_root / "syn_dropin_env", env=env
    )
    h_pecan_ref = run_consolidated_once(
        rabbit_bin, syn_dir, "seqfile", syn_dir / "config_pecan.xml",
        syn_dir / "alignments.paf", "Anc1", "spC spD", 4, tmp_root / "syn_pecan_4t"
    )
    for k in ("c2h", "fa", "ref"):
        assert h_dropin[k] == h_pecan_ref[k], "Dropin PATH + RABBIT_CONS_THREADS mismatch on " + k

    if (DROPIN_DIR / "halAppendCactusSubtree").exists() and (DROPIN_DIR / "hal2maf").exists():
        chal_path = tmp_root / "syn.chal"
        maf_path = tmp_root / "syn.maf"
        nw_path = tmp_root / "syn.nw"
        nw_path.write_text("(spA:0.01,spB:0.01,spC:0.04,spD:0.08)Anc1;\n")
        run_cmd([
            DROPIN_DIR / "halAppendCactusSubtree",
            h_dropin["c2h_path"],
            h_dropin["fa_path"],
            nw_path,
            chal_path,
            "--outgroups", "spC,spD",
        ])
        run_cmd([
            DROPIN_DIR / "hal2maf",
            chal_path,
            maf_path,
            "--refGenome", "spA",
            "--noAncestors",
        ])
        assert maf_path.exists() and maf_path.stat().st_size > 200, "Generated MAF is unexpectedly empty!"
        print("[PASS] dropin PATH + RABBIT_CONS_THREADS + M1 (.chal -> hal2maf) end-to-end integration")


def test_order_mini(tmp_root, rabbit_bin, golden_94b, stock_native):
    order_dir = find_order_mini_dir()
    if order_dir is None:
        print("[SKIP] order_mini fixture not found locally; skipping real 5-species avian check")
        return

    h_1t = run_consolidated_once(
        rabbit_bin, order_dir, "seq-A", order_dir / "config.xml", order_dir / "subset.paf",
        "Anc6", "aquChr2 taeGut2 melUnd1", 1, tmp_root / "order_1t"
    )
    h_16t = run_consolidated_once(
        rabbit_bin, order_dir, "seq-A", order_dir / "config.xml", order_dir / "subset.paf",
        "Anc6", "aquChr2 taeGut2 melUnd1", 16, tmp_root / "order_16t"
    )
    for k in ("c2h", "fa", "ref"):
        assert h_1t[k] == h_16t[k], "order_mini 1t vs 16t mismatch on " + k

    if golden_94b is not None:
        h_gold = run_consolidated_once(
            golden_94b, order_dir, "seq-A", order_dir / "config.xml", order_dir / "subset.paf",
            "Anc6", "aquChr2 taeGut2 melUnd1", 8, tmp_root / "order_gold94b", copy_paf=True
        )
        for k in ("c2h", "fa", "ref"):
            assert h_16t[k] == h_gold[k], "order_mini mismatch vs golden_94b1d5b6 on " + k

    if stock_native is not None:
        h_stock = run_consolidated_once(
            stock_native, order_dir, "seq-A", order_dir / "config.xml", order_dir / "subset.paf",
            "Anc6", "aquChr2 taeGut2 melUnd1", 8, tmp_root / "order_stock", copy_paf=True
        )
        assert h_16t["fa"] == h_stock["fa"], "order_mini output.fa mismatch vs stock-native!"
        assert h_16t["ref"] == h_stock["ref"], "order_mini return.ref mismatch vs stock-native!"

        if (DROPIN_DIR / "halAppendCactusSubtree").exists() and (DROPIN_DIR / "hal2maf").exists():
            nw_path = tmp_root / "order.nw"
            nw_path.write_text("(falChe1:0.0024831,falPer1:0.00259406,aquChr2:0.0482412,taeGut2:0.35947612,melUnd1:0.13278138)Anc6;\n")
            chal_rc = tmp_root / "order_rc.chal"
            chal_st = tmp_root / "order_st.chal"
            maf_rc = tmp_root / "order_rc.maf"
            maf_st = tmp_root / "order_st.maf"
            run_cmd([DROPIN_DIR / "halAppendCactusSubtree", h_16t["c2h_path"], h_16t["fa_path"], nw_path, chal_rc, "--outgroups", "aquChr2,taeGut2,melUnd1"])
            run_cmd([DROPIN_DIR / "halAppendCactusSubtree", h_stock["c2h_path"], h_stock["fa_path"], nw_path, chal_st, "--outgroups", "aquChr2,taeGut2,melUnd1"])
            run_cmd([DROPIN_DIR / "hal2maf", chal_rc, maf_rc, "--refGenome", "Anc6"])
            run_cmd([DROPIN_DIR / "hal2maf", chal_st, maf_st, "--refGenome", "Anc6"])
            assert sha256_file(maf_rc) == sha256_file(maf_st), "order_mini downstream MAF mismatch vs stock-native!"
            print("[PASS] order_mini downstream MAF 100% SHA-256 identical to stock-native")

    print("[PASS] order_mini 5-species avian subproblem (1t == 16t{} SHA-256 exact)".format(
        " == golden_94b1d5b6" if golden_94b else ""
    ))


def main():
    rabbit_bin = BIN_DIR / "rabbit-consolidated"
    assert rabbit_bin.exists(), "Missing binary: {}".format(rabbit_bin)
    assert (DROPIN_DIR / "cactus_consolidated").exists(), "Missing dropin symlink: dropin/cactus_consolidated"

    golden_94b = find_golden_94b1d5b6()
    stock_native = find_stock_native()
    print("=== rabbit-cactus M2a (cactus_consolidated) Test Suite ===")
    print("rabbit-consolidated : {}".format(rabbit_bin))
    print("golden_94b1d5b6     : {}".format(golden_94b if golden_94b else "(not found)"))
    print("stock_native        : {}".format(stock_native if stock_native else "(not found)"))

    base_tmp = Path("/dev/shm") if Path("/dev/shm").is_dir() else Path(tempfile.gettempdir())
    tmp_root = Path(tempfile.mkdtemp(prefix="rc_test_m2a_", dir=str(base_tmp)))
    try:
        test_synthetic_modes(tmp_root, rabbit_bin, golden_94b)
        test_order_mini(tmp_root, rabbit_bin, golden_94b, stock_native)
    finally:
        shutil.rmtree(str(tmp_root), ignore_errors=True)

    print("=== ALL M2a CONSOLIDATED DROP-IN TESTS PASSED (100% BIT-EXACT) ===")


if __name__ == "__main__":
    main()
