#!/usr/bin/env python3
"""
L1 Reference & L2 Boundary + Randomized Fuzz Equivalence Test Suite for RabbitLastz (Mode 1A).

Verifies 100% byte-for-bit equivalence (cmp == 0 / SHA-256 exact) of both:
  - Raw ungapped HSP lists (--ungapped --format=general:...)
  - Full gapped PAF output (--format=paf:wfmash)
between:
  - L1 Reference Oracle: external stock Cactus v4.0.0 `lastz` binary (if present) AND built-in
    verbatim stock C engine (`RC_LASTZ_FORCE_STOCK_REF=1`)
  - `bin/rabbitlastz` across `-t 1`, `-t 4`, and `-t 16`

Covers all L2 boundary classes specified in the v6/v7 equivalence plan:
  1. N-runs and all IUPAC ambiguity codes (--ambiguous=iupac,100,100, CLS_SENTINEL fallback)
  2. Lowercase softmasking
  3. Ultra-short sequences & vector-tail lengths (1..129 bp)
  4. L2 16 Kbp sub-bin, 64 Kbp MT threshold, and 256 Kbp super-tile boundaries
  5. High-repeat tandem arrays & exact zero-sum X-drop tie-breaking (strict `>`)
  6. Engineered `diag_tab` 65536-periodic hash-collision diagonals
  7. Multi-contig `Q_cat` short-query batching & NUL partition boundaries
  8. `--self` single-contig mode (self_mode 1 & 2, palindromes & tandem repeats)
  9. `[multiple] --self` partitioned mode (self_mode 1 & 3, cli_self_part_lim1)
  10. `RABBITLASTZ_STATS=1` G0 observer zero-perturbation & exact ungapped HSP count cross-check
  11. Randomized L2 fuzzing across random seeds, steps, transition flags, and topologies.
"""
import argparse
import hashlib
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
RABBITLASTZ = REPO_ROOT / "bin" / "rabbitlastz"
P3_STOCK_LASTZ = Path(
    "/home/user_home/yzk/workspace/cactus-birds-p3-20261126/software/cactus-bin-v4.0.0/bin/lastz"
)


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def run_bin(cmd, env_extra=None):
    env = os.environ.copy()
    env.pop("RABBITLASTZ_STATS", None)
    env.pop("RC_LASTZ_FORCE_STOCK_REF", None)
    if env_extra:
        env.update(env_extra)
    p = subprocess.Popen(
        [str(x) for x in cmd],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=env,
    )
    out, err = p.communicate()
    if p.returncode != 0:
        raise RuntimeError(
            "Command failed (rc={}): {}\nSTDERR:\n{}".format(
                p.returncode,
                " ".join(str(x) for x in cmd),
                err.decode("utf-8", "replace"),
            )
        )
    return out, err


def write_fasta(records, path):
    lines = []
    for name, seq in records:
        lines.append(">" + name)
        for i in range(0, max(1, len(seq)), 80):
            if seq:
                lines.append(seq[i : i + 80])
    Path(path).write_text("\n".join(lines) + "\n")


def rand_dna(rng, length, alphabet="ACGT"):
    return "".join(rng.choice(alphabet) for _ in range(length))


def revcomp(seq):
    tbl = str.maketrans("ACGTacgtNnRYSWKMBDHV", "TGCAtgcaNnYRSWMKVHDB")
    return seq.translate(tbl)[::-1]


def mutate(seq, rng, sub_rate=0.05, indel_rate=0.005):
    bases = "ACGT"
    out = []
    i = 0
    n = len(seq)
    while i < n:
        if indel_rate > 0 and rng.random() < indel_rate and i + 4 < n:
            if rng.random() < 0.5:
                i += rng.randint(1, 4)
                continue
            out.append(rand_dna(rng, rng.randint(1, 4)))
        c = seq[i]
        if c.upper() in bases and rng.random() < sub_rate:
            nb = rng.choice([b for b in bases if b != c.upper()])
            out.append(nb.lower() if c.islower() else nb)
        else:
            out.append(c)
        i += 1
    return "".join(out)


def verify_equivalence(label, target_spec, query_spec, extra_args, stock_bin=None, thread_list=(1, 4, 16)):
    # 1. Built-in verbatim stock C reference engine (RC_LASTZ_FORCE_STOCK_REF=1)
    cmd_base = [RABBITLASTZ, target_spec] + ([query_spec] if query_spec else []) + list(extra_args)
    ref_out, _ = run_bin(cmd_base, env_extra={"RC_LASTZ_FORCE_STOCK_REF": "1"})
    ref_sha = sha256_bytes(ref_out)

    # 2. External stock Cactus v4.0.0 lastz binary if available
    if stock_bin is not None:
        ext_cmd = [stock_bin, target_spec] + ([query_spec] if query_spec else []) + list(extra_args)
        ext_out, _ = run_bin(ext_cmd)
        ext_sha = sha256_bytes(ext_out)
        if ext_sha != ref_sha:
            raise AssertionError(
                "[{}] Stock binary vs RC_LASTZ_FORCE_STOCK_REF mismatch: {} != {}".format(
                    label, ext_sha, ref_sha
                )
            )

    # 3. Fast engine across thread counts
    for nth in thread_list:
        fast_cmd = cmd_base + ["-t", str(nth)]
        fast_out, _ = run_bin(fast_cmd)
        fast_sha = sha256_bytes(fast_out)
        if fast_sha != ref_sha:
            raise AssertionError(
                "[{}] Mismatch at -t {}: fast={} ({} B) vs L1_ref={} ({} B)\nCmd: {}".format(
                    label, nth, fast_sha, len(fast_out), ref_sha, len(ref_out),
                    " ".join(str(x) for x in fast_cmd),
                )
            )
    return ref_out


def run_boundary_suite(tmp, stock_bin):
    print("  [L1/L2-A] Running 10 deterministic adversarial boundary checks...", flush=True)
    rng = random.Random(20261209)
    ungapped_fmt = [
        "--ungapped",
        "--format=general-:name1,zstart1,end1,name2,strand2,zstart2+,end2+,score",
    ]
    paf_fmt = ["--format=paf:wfmash"]
    ug_args = ["--step=1", "--ambiguous=iupac,100,100", "--hspthresh=2200"] + ungapped_fmt
    std_args = ["--step=1", "--ambiguous=iupac,100,100", "--ydrop=4000", "--hspthresh=2200", "--gappedthresh=2400"]

    # 1. IUPAC & N runs
    t1 = tmp / "b1_t.fa"
    q1 = tmp / "b1_q.fa"
    core = rand_dna(rng, 180)
    flank_iupac = "RYSWKMBDHVN" * 6
    s_t1 = rand_dna(rng, 2500) + flank_iupac + core + ("N" * 45) + flank_iupac + rand_dna(rng, 2500)
    s_q1 = rand_dna(rng, 2200) + "RYSWKM" * 11 + mutate(core, rng, 0.03, 0.0) + ("N" * 30) + rand_dna(rng, 2200)
    write_fasta([("t1", s_t1)], t1)
    write_fasta([("q1", s_q1)], q1)
    verify_equivalence("01_iupac_ungapped", f"{t1}[multiple]", str(q1), ug_args, stock_bin)
    verify_equivalence("01_iupac_paf", f"{t1}[multiple]", str(q1), std_args + paf_fmt, stock_bin)

    # 2. Lowercase softmasking
    t2, q2 = tmp / "b2_t.fa", tmp / "b2_q.fa"
    hom = rand_dna(rng, 240)
    s_t2 = rand_dna(rng, 3000).lower() + hom[:25] + hom[25:180].lower() + hom[180:] + rand_dna(rng, 3000)
    s_q2 = rand_dna(rng, 2600) + mutate(hom, rng, 0.04, 0.0) + rand_dna(rng, 2600).lower()
    write_fasta([("t2", s_t2)], t2)
    write_fasta([("q2", s_q2)], q2)
    verify_equivalence("02_softmask_ungapped", f"{t2}[multiple]", str(q2), ug_args, stock_bin)
    verify_equivalence("02_softmask_paf", f"{t2}[multiple]", str(q2), std_args + paf_fmt, stock_bin)

    # 3. Short & vector-tail lengths (1..129 bp)
    t3, q3 = tmp / "b3_t.fa", tmp / "b3_q.fa"
    lens = [1, 18, 19, 20, 31, 32, 33, 63, 64, 65, 95, 96, 97, 127, 128, 129]
    t3_recs, q3_recs = [], []
    for idx, ln in enumerate(lens):
        sq = rand_dna(rng, ln)
        t3_recs.append((f"ts_{idx}_{ln}", sq))
        q3_recs.append((f"qs_{idx}_{ln}", sq if ln < 40 else mutate(sq, rng, 0.02, 0.0)))
    write_fasta(t3_recs, t3)
    write_fasta(q3_recs, q3)
    verify_equivalence("03_short_tails", f"{t3}[multiple]", str(q3), ["--step=1", "--hspthresh=1500"] + paf_fmt, stock_bin)

    # 4. L2 16 Kbp sub-bin, 64 Kbp MT threshold & 256 Kbp super-tile boundaries (>128 Kbp CSR MT!)
    t4, q4 = tmp / "b4_t.fa", tmp / "b4_q.fa"
    base_t4 = list(rand_dna(rng, 300000))
    base_q4 = list(rand_dna(rng, 300000))
    for boundary in (40, 16370, 65525, 131060, 262130, 299800):
        seg = rand_dna(rng, 160)
        base_t4[boundary : boundary + 160] = list(seg)
        qpos = max(10, min(299820, boundary - 17))
        base_q4[qpos : qpos + 160] = list(mutate(seg, rng, 0.04, 0.0))
    write_fasta([("t4_big", "".join(base_t4))], t4)
    write_fasta([("q4_big", "".join(base_q4))], q4)
    verify_equivalence("04_tile_boundaries_ungapped", f"{t4}[multiple]", str(q4), ug_args, stock_bin)
    verify_equivalence("04_tile_boundaries_paf", f"{t4}[multiple]", str(q4), std_args + paf_fmt, stock_bin)

    # 5. High-repeat tandem arrays & zero-sum plateau tie-breaking
    t5, q5 = tmp / "b5_t.fa", tmp / "b5_q.fa"
    unit = "ACGTACGTACGTTGCAACGT"  # 20 bp
    tandem = unit * 45
    # Under HOXD70, A-A=+91, C-C=+91, A-G=-31 (transition), A-C=-114; test repeated peaks of identical score
    seed_core = "ACGT" * 10  # 40 bp exact match
    s_t5 = rand_dna(rng, 2000) + tandem + rand_dna(rng, 800) + seed_core + "AAAA" + seed_core[:4] + rand_dna(rng, 2000)
    s_q5 = rand_dna(rng, 1800) + mutate(tandem, rng, 0.03, 0.0) + rand_dna(rng, 800) + seed_core + "CCCC" + seed_core[:4] + rand_dna(rng, 1800)
    write_fasta([("t5", s_t5)], t5)
    write_fasta([("q5", s_q5)], q5)
    verify_equivalence("05_tandem_tiebreak_ungapped", f"{t5}[multiple]", str(q5), ug_args, stock_bin)

    # 6. Engineered 65536-periodic diag_tab hash-collision diagonals!
    # Diagonal d0: pos1 = 10000, pos2 = 5000 => diag = +5000
    # Diagonal d1: pos1 = 75576, pos2 = 5040 => diag = +70536 = 5000 + 65536 (SAME hDiag = 5000 & 0xFFFF!)
    # Hit on d0 spans pos2=[5000..5220], setting oldDiagEnd >= 5220 in hDiag, which collides with d1 at pos2=[5040..5260]!
    t6, q6 = tmp / "b6_t.fa", tmp / "b6_q.fa"
    bt6 = list(rand_dna(rng, 145000))
    bq6 = list(rand_dna(rng, 85000))
    hom_a = rand_dna(rng, 220)
    hom_b = rand_dna(rng, 240)
    bt6[10000 : 10220] = list(hom_a)
    bq6[5000 : 5220] = list(hom_a)
    bt6[75576 : 75816] = list(hom_b)
    bq6[5040 : 5280] = list(mutate(hom_b, rng, 0.03, 0.0))
    # Add a second colliding hit just past oldDiagEnd so stop_l_pos truncates its left extension!
    hom_c = rand_dna(rng, 200)
    bt6[75776 : 75976] = list(hom_c)
    bq6[5240 : 5440] = list(hom_c)
    write_fasta([("t6_coll", "".join(bt6))], t6)
    write_fasta([("q6_coll", "".join(bq6))], q6)
    verify_equivalence("06_hash_collision_65536_ungapped", f"{t6}[multiple]", str(q6), ug_args, stock_bin)
    verify_equivalence("06_hash_collision_65536_paf", f"{t6}[multiple]", str(q6), std_args + paf_fmt, stock_bin)

    # 7. Multi-contig Q_cat short-query batch (600 queries touching contig start 0 & contig end len)
    t7, q7 = tmp / "b7_t.fa", tmp / "b7_q.fa"
    t7_seq = rand_dna(rng, 140000)
    write_fasta([("t7_ref", t7_seq)], t7)
    q7_recs = []
    for qi in range(600):
        ln = rng.choice([24, 63, 64, 65, 140, 320, 750])
        if qi % 3 == 0:
            pos = rng.randrange(0, len(t7_seq) - ln)
            sub_s = mutate(t7_seq[pos : pos + ln], rng, 0.03, 0.0)
            if qi % 6 == 0:
                sub_s = revcomp(sub_s)
        else:
            sub_s = rand_dna(rng, ln)
        q7_recs.append((f"q7_{qi}", sub_s))
    write_fasta(q7_recs, q7)
    verify_equivalence("07_qcat_short_batch", f"{t7}[multiple]", str(q7), std_args + paf_fmt, stock_bin)

    # 8. --self single-contig mode (self_mode 1 & 2)
    t8 = tmp / "b8_self.fa"
    rep_f = rand_dna(rng, 260)
    rep_rc = revcomp(rand_dna(rng, 240))
    pal_half = rand_dna(rng, 110)
    s8 = (
        rand_dna(rng, 25000)
        + rep_f
        + rand_dna(rng, 18000)
        + mutate(rep_f, rng, 0.03, 0.0)
        + rand_dna(rng, 15000)
        + pal_half
        + revcomp(pal_half)
        + rand_dna(rng, 15000)
        + rep_rc
        + rand_dna(rng, 12000)
        + revcomp(mutate(rep_rc, rng, 0.03, 0.0))
        + rand_dna(rng, 10000)
    )
    write_fasta([("self_chr1", s8)], t8)
    verify_equivalence("08_self_single_s1", str(t8), None, ["--self"] + std_args + paf_fmt, stock_bin)
    verify_equivalence(
        "08_self_single_s2_notrans",
        str(t8),
        None,
        ["--self", "--step=2", "--notransition", "--ydrop=3000"] + paf_fmt,
        stock_bin,
    )

    # 9. [multiple] --self partitioned mode (self_mode 1 & 3)
    t9 = tmp / "b9_self_mult.fa"
    c_shared = rand_dna(rng, 220)
    recs9 = []
    for ci in range(8):
        body = rand_dna(rng, 14000)
        if ci in (1, 4):
            body = body[:5000] + mutate(c_shared, rng, 0.02, 0.0) + body[5220:]
        elif ci in (2, 6):
            body = body[:7000] + revcomp(mutate(c_shared, rng, 0.02, 0.0)) + body[7220:]
        recs9.append((f"scaf_{ci}", body))
    write_fasta(recs9, t9)
    verify_equivalence("09_self_multiple_s1", f"{t9}[multiple]", None, ["--self"] + std_args + paf_fmt, stock_bin)

    # 10. RABBITLASTZ_STATS=1 observer zero-perturbation & exact HSP count check
    ug_ref = verify_equivalence("10_stats_base", f"{t4}[multiple]", str(q4), ug_args, stock_bin, thread_list=(8,))
    st_out, st_err = run_bin(
        [RABBITLASTZ, f"{t4}[multiple]", str(q4)] + ug_args + ["-t", "8"],
        env_extra={"RABBITLASTZ_STATS": "1"},
    )
    assert sha256_bytes(st_out) == sha256_bytes(ug_ref), "RABBITLASTZ_STATS=1 altered output bytes!"
    err_txt = st_err.decode("utf-8", "replace")
    m = re.search(r"\[M::rabbitlastz_g0_stats\] (\{.*\})", err_txt)
    assert m is not None, f"Missing [M::rabbitlastz_g0_stats] in stderr:\n{err_txt}"
    g0 = json.loads(m.group(1))
    actual_hsp_lines = len([ln for ln in st_out.splitlines() if ln.strip() and not ln.startswith(b"#")])
    assert g0["N3_emitted_hsps"] == actual_hsp_lines, (
        f"Observer N3_emitted_hsps ({g0['N3_emitted_hsps']}) != actual ungapped HSP lines ({actual_hsp_lines})!"
    )
    print(
        "        OK: All 10 boundary checks + RABBITLASTZ_STATS exact HSP cross-check ({} HSPs) PASSED 100%!".format(
            actual_hsp_lines
        ),
        flush=True,
    )


def run_fuzz_suite(tmp, stock_bin, iters):
    print(f"  [L1/L2-B] Running {iters} randomized L2 fuzz iterations (L1 stock ref vs -t 1, 4, 16)...", flush=True)
    for it in range(iters):
        rng = random.Random(900000 + it)
        is_self = (it % 5 == 4)
        use_mult_t = (it % 3 != 0) or is_self
        use_mult_q = (it % 4 == 1) and not is_self
        step = rng.choice([1, 1, 2, 3, 4])
        notrans = rng.choice([False, False, True])
        ungapped = (it % 2 == 0)

        n_t = rng.randint(1, 5) if use_mult_t else 1
        total_t = rng.choice([6000, 24000, 90000, 150000])
        per_t = max(200, total_t // n_t)
        motifs = [rand_dna(rng, rng.randint(80, 260)) for _ in range(4)]

        def gen_contig(ln):
            s = list(rand_dna(rng, ln))
            for _ in range(rng.randint(1, 4)):
                mf = rng.choice(motifs)
                if len(mf) + 20 < ln:
                    p = rng.randrange(0, ln - len(mf))
                    piece = mutate(mf, rng, rng.uniform(0.01, 0.08), 0.004)
                    if rng.random() < 0.4:
                        piece = revcomp(piece)
                    s[p : p + len(piece)] = list(piece[: ln - p])
            # Sprinkle softmask, N-island, and occasional IUPAC
            if ln > 300 and rng.random() < 0.6:
                p = rng.randrange(0, ln - 50)
                for k in range(p, p + 35):
                    s[k] = s[k].lower()
            if ln > 300 and rng.random() < 0.5:
                p = rng.randrange(0, ln - 25)
                for k in range(p, p + 12):
                    s[k] = rng.choice("NNNRYSWKM")
            return "".join(s)

        t_fa = tmp / f"fz_{it}_t.fa"
        t_recs = [(f"t_{it}_{c}", gen_contig(per_t)) for c in range(n_t)]
        write_fasta(t_recs, t_fa)

        args = [f"--step={step}", "--ambiguous=iupac,100,100", "--hspthresh=2200"]
        if notrans:
            args.append("--notransition")
        if ungapped:
            args += ["--ungapped", "--format=general-:name1,zstart1,end1,name2,strand2,zstart2+,end2+,score"]
        else:
            args += ["--ydrop=3500", "--gappedthresh=2400", "--format=paf:wfmash"]

        t_spec = f"{t_fa}[multiple]" if use_mult_t else str(t_fa)
        if is_self:
            args.insert(0, "--self")
            q_spec = None
        else:
            q_fa = tmp / f"fz_{it}_q.fa"
            n_q = rng.randint(1, 40 if not use_mult_q else 6)
            per_q = max(60, (total_t // max(1, n_q)))
            q_recs = [(f"q_{it}_{c}", gen_contig(per_q)) for c in range(n_q)]
            write_fasta(q_recs, q_fa)
            q_spec = f"{q_fa}[multiple]" if use_mult_q else str(q_fa)

        verify_equivalence(f"fuzz_{it:02d}", t_spec, q_spec, args, stock_bin, thread_list=(1, 4, 16))

    print(f"        OK: All {iters} randomized L2 fuzz iterations PASSED 100% SHA-256 exact!", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fuzz-iters", type=int, default=int(os.environ.get("RC_FUZZ_ITERS", "16")))
    ap.add_argument("--stock-bin", type=str, default=os.environ.get("STOCK_LASTZ_BIN", ""))
    args = ap.parse_args()

    if not RABBITLASTZ.is_file():
        raise SystemExit(f"Missing binary: {RABBITLASTZ}")

    stock_bin = None
    if args.stock_bin and Path(args.stock_bin).is_file():
        stock_bin = Path(args.stock_bin)
    elif P3_STOCK_LASTZ.is_file():
        stock_bin = P3_STOCK_LASTZ

    print("=== Running RabbitLastz L1/L2 Equivalence & Fuzz Suite ===", flush=True)
    print(
        "    L1 Oracle : RC_LASTZ_FORCE_STOCK_REF=1"
        + (f" + external stock ({stock_bin})" if stock_bin else ""),
        flush=True,
    )
    tmp = Path(tempfile.mkdtemp(prefix="rc_l1_l2_fuzz_"))
    try:
        run_boundary_suite(tmp, stock_bin)
        run_fuzz_suite(tmp, stock_bin, args.fuzz_iters)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("=== ALL L1/L2 EQUIVALENCE & FUZZ CHECKS PASSED (100% BIT-EXACT) ===", flush=True)


if __name__ == "__main__":
    main()
