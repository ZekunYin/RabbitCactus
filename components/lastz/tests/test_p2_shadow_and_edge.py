#!/usr/bin/env python3
"""
P2 L3 Shadow-Mode & Adversarial Mode 1A Equivalence Test Suite.

Tests both:
  - RC_P2_SHADOW=1 (L3 shadow mode: v6 vs P2 side-by-side per-HSP & dropped-hit verification)
  - RC_P2_ENABLE=1 (P2 direct mode vs RC_LASTZ_FORCE_STOCK_REF=1 stock oracle)
across forced small 2D tile sizes (RC_P2_T_BLOCK=16384, RC_P2_Q_SUPER=16384, W=32/64/128)
and adversarial boundary/collision/Q_cat/--self/CLS_SENTINEL inputs.
"""
import hashlib
import os
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

LASTZ_DIR = Path(__file__).resolve().parent.parent
REPO_ROOT = LASTZ_DIR.parent.parent
BIN = REPO_ROOT / "bin" / "rabbitlastz"
if not BIN.is_file():
    BIN = LASTZ_DIR / "rabbitlastz"


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def rand_dna(rng: random.Random, n: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(n))


def revcomp(s: str) -> str:
    tbl = str.maketrans("ACGTacgtNnRYSWKMBDHV", "TGCAtgcaNnYRSWMKVHDB")
    return s.translate(tbl)[::-1]


def mutate(s: str, rng: random.Random, sub_rate: float = 0.04) -> str:
    out = []
    for c in s:
        if c.upper() in "ACGT" and rng.random() < sub_rate:
            nb = rng.choice([b for b in "ACGT" if b != c.upper()])
            out.append(nb.lower() if c.islower() else nb)
        else:
            out.append(c)
    return "".join(out)


def write_fa(records, path: Path):
    with open(path, "w") as f:
        for name, seq in records:
            f.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i : i + 80] + "\n")


def run_lz(args, env_extra=None):
    env = os.environ.copy()
    for k in ("RC_P2_SHADOW", "RC_P2_ENABLE", "RC_LASTZ_FORCE_STOCK_REF",
              "RC_P2_T_BLOCK", "RC_P2_Q_SUPER", "RC_P2_W", "RABBITLASTZ_STATS"):
        env.pop(k, None)
    if env_extra:
        env.update(env_extra)
    p = subprocess.run([str(BIN), *args], stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    if p.returncode != 0:
        raise AssertionError(
            f"Command failed (rc={p.returncode}): {BIN} {' '.join(args)}\n"
            f"env={env_extra}\nSTDERR:\n{p.stderr.decode('utf-8', 'replace')}"
        )
    return p.stdout


def verify_case(label: str, base_args, thread_list=(1, 4)):
    ref_out = run_lz(base_args, {"RC_LASTZ_FORCE_STOCK_REF": "1"})
    ref_sha = sha256_bytes(ref_out)

    for w_sz in ("64", "32", "128"):
        tile_env = {
            "RC_P2_T_BLOCK": "16384",
            "RC_P2_Q_SUPER": "16384",
            "RC_P2_W": w_sz,
        }
        # 1. L3 Shadow Mode (runs v6 + P2 side-by-side and asserts 0 diffs inside C engine)
        for th in thread_list:
            sh_env = dict(tile_env)
            sh_env["RC_P2_SHADOW"] = "1"
            sh_out = run_lz(base_args + ["-t", str(th)], sh_env)
            assert sha256_bytes(sh_out) == ref_sha, (
                f"[{label}] L3 shadow output mismatch vs stock ref at W={w_sz}, -t {th}"
            )

        # 2. Direct P2 mode (without v6 driver) vs stock ref
        for th in thread_list:
            p2_env = dict(tile_env)
            p2_env["RC_P2_ENABLE"] = "1"
            p2_out = run_lz(base_args + ["-t", str(th)], p2_env)
            assert sha256_bytes(p2_out) == ref_sha, (
                f"[{label}] P2 direct output mismatch vs stock ref at W={w_sz}, -t {th}"
            )

    print(f"  [PASS] {label}: L3 shadow + P2 direct (W=32/64/128, t={thread_list}) 0 diffs ({len(ref_out)} B)", flush=True)


def main():
    assert BIN.is_file(), f"Missing rabbitlastz binary: {BIN}"
    rng = random.Random(20261210)
    tmp = Path(tempfile.mkdtemp(prefix="rc_p2_shadow_"))
    try:
        ug_fmt = ["--ungapped", "--format=general-:name1,zstart1,end1,name2,strand2,zstart2+,end2+,score"]
        std_paf = ["--step=1", "--ambiguous=iupac,100,100", "--ydrop=4000", "--hspthresh=2200", "--gappedthresh=2400", "--format=paf:wfmash"]
        std_ug = ["--step=1", "--ambiguous=iupac,100,100", "--hspthresh=2200"] + ug_fmt

        # Case 1: T_block=16384 & Q_super=16384 straddling seeds + cross-Q_super long-left-clamp + 65536 collision!
        # Target = 160 Kbp (10 T_blocks of 16384); Query = 48 Kbp (3 Q_supers of 16384)
        bt = list(rand_dna(rng, 160_000))
        bq = list(rand_dna(rng, 48_000))

        # 1a. Straddle T_block boundary 16384 and Q_super boundary 16384
        seg_strad = rand_dna(rng, 220)
        bt[16300 : 16520] = list(seg_strad)
        bq[16300 : 16520] = list(mutate(seg_strad, rng, 0.03))

        # 1b. Distant isolated hit in Q_super 0 (pos2 ~ 14000, diag = +2000 -> pos1 ~ 16000 in T_block 0)
        #     clamping a 3500-bp long alignment in Q_super 1 (pos2 ~ 17200, diag = +2000 + 65536 = +67536 -> pos1 ~ 84736 in T_block 5)!
        #     This tests BOTH 65536-periodic collision across T_blocks AND cross-Q_super long-left-clamp!
        iso_hit = rand_dna(rng, 32)  # short exact island (< 2200 score: 32*91=2912? Wait: 22 bp = 2002 < 2200!)
        bt[15980 : 16002] = list(iso_hit)
        bq[13980 : 14002] = list(iso_hit)
        # Long 3500-bp homologous block starting at q=13900..17400 (crosses q=14002 where iso_hit collided on hDiag=2000!)
        long_hom = rand_dna(rng, 3500)
        bt[81436 : 84936] = list(long_hom)  # diag = 81436 - 13900 = +67536 = 2000 + 65536!
        # Corrupt the left part slightly? No, exact match ensures left scan tries to cross q=14002 and MUST be clamped by iso_hit!
        # Put a 40bp mismatch gap at q=14002..14100? Actually keep strong match around 16500..17400 and solid match back to 13900
        bq[13900 : 17400] = list(mutate(long_hom, rng, 0.02))
        # Re-restore iso_hit at q=13980..14002 so iso_hit is a real 22-bp isolated hit on diag=2000 while long_hom is on diag=67536
        bq[13980 : 14002] = list(iso_hit)

        # 1c. Intra-Q_super distant isolated hit (q=22000, diag=5000) clamping HSP at q=22500 on diag=5000+65536
        iso2 = rand_dna(rng, 22)
        bt[27000 : 27022] = list(iso2)
        bq[22000 : 22022] = list(iso2)
        hom2 = rand_dna(rng, 700)
        bt[92400 : 93100] = list(hom2)
        bq[21864 : 22564] = list(mutate(hom2, rng, 0.01))
        bq[22000 : 22022] = list(iso2)

        # 1d. IUPAC CLS_SENTINEL & softmask near tile boundary 32768
        s_iup = rand_dna(rng, 120) + "RYSWKMBDHV" + rand_dna(rng, 120)
        bt[32700 : 32700 + len(s_iup)] = list(s_iup)
        bq[32700 : 32700 + len(s_iup)] = list(s_iup)

        t1, q1 = tmp / "c1_t.fa", tmp / "c1_q.fa"
        write_fa([("t1", "".join(bt))], t1)
        write_fa([("q1", "".join(bq))], q1)
        verify_case("01_boundaries_65536_cross_qsuper_clamp_ug", [f"{t1}[multiple]", str(q1)] + std_ug)
        verify_case("01_boundaries_65536_cross_qsuper_clamp_paf", [f"{t1}[multiple]", str(q1)] + std_paf)

        # Case 2: Q_cat short-query batch (200 queries spanning multiple Q_supers + both strands + NUL boundaries)
        qcat = tmp / "c2_qcat.fa"
        qcat_recs = []
        for qi in range(200):
            ln = rng.choice([25, 64, 150, 400, 1100])
            if qi % 2 == 0:
                pos = rng.randrange(0, len(bt) - ln)
                sub = mutate("".join(bt[pos : pos + ln]), rng, 0.03)
                if qi % 4 == 0:
                    sub = revcomp(sub)
            else:
                sub = rand_dna(rng, ln)
            qcat_recs.append((f"qc_{qi}", sub))
        write_fa(qcat_recs, qcat)
        verify_case("02_qcat_short_batch_paf", [f"{t1}[multiple]", str(qcat)] + std_paf, thread_list=(1, 4))

        # Case 3: --self single-contig (self_mode 1 & 2) & [multiple] --self (self_mode 1 & 3)
        t_self1 = tmp / "c3_self_single.fa"
        bt_s1 = list(rand_dna(rng, 45_000))
        dup_s1 = rand_dna(rng, 260)
        bt_s1[3000 : 3260] = list(dup_s1)
        bt_s1[16300 : 16560] = list(mutate(dup_s1, rng, 0.02))
        bt_s1[32700 : 32960] = list(revcomp(mutate(dup_s1, rng, 0.02)))
        write_fa([("self_one", "".join(bt_s1))], t_self1)

        t_self = tmp / "c3_self_mult.fa"
        shared = rand_dna(rng, 260)
        recs_s = []
        for ci in range(6):
            body = list(rand_dna(rng, 22_000))
            body[4000 : 4260] = list(mutate(shared, rng, 0.02))
            body[16300 : 16560] = list(revcomp(mutate(shared, rng, 0.02)))
            recs_s.append((f"sc_{ci}", "".join(body)))
        write_fa(recs_s, t_self)
        verify_case("03_self_single_ug", [str(t_self1), "--self"] + std_ug)
        verify_case("03_self_single_paf", [str(t_self1), "--self"] + std_paf)
        verify_case("03_self_multiple_paf", [f"{t_self}[multiple]", "--self"] + std_paf)

        # Case 4: --notransition & --step=2
        verify_case("04_notrans_step2_paf", [f"{t1}[multiple]", str(q1), "--step=2", "--notransition", "--ambiguous=iupac,100,100", "--ydrop=3500", "--format=paf:wfmash"])

        # Case 5: >65536 MT stress (non-power-of-two threads 1, 4, 12 + --self + softmasking + 65536 collisions)
        bt5 = list(rand_dna(rng, 220_000))
        bq5 = list(rand_dna(rng, 140_000))
        for off_q in (500, 16350, 49100, 65500, 98250, 131000):
            seg5 = rand_dna(rng, 300)
            pos_t = (off_q + 2000) % 140_000
            bt5[pos_t : pos_t + 300] = list(seg5)
            bt5[pos_t + 65536 : pos_t + 65536 + 300] = list(mutate(seg5, rng, 0.02))
            bq5[off_q : off_q + 300] = list(mutate(seg5, rng, 0.03))
        t5, q5 = tmp / "c5_t.fa", tmp / "c5_q.fa"
        write_fa([("t5", "".join(bt5))], t5)
        write_fa([("q5", "".join(bq5))], q5)
        verify_case("05_mt_long_query_paf", [f"{t5}[multiple]", str(q5)] + std_paf, thread_list=(1, 4, 12))
        verify_case("05_mt_long_self_paf", [str(t5), "--self"] + std_paf, thread_list=(1, 4, 12))

        # Case 6: High thread counts (-t 73, 144, 160) on p2_search_csr_mt (q_len >= 65536, n_t_seeds >= 4096)
        # Exercises BOTH default Stage-2 b16l (no RC_P2_W override) and L3 shadow across 73..160 threads.
        ref5 = run_lz([f"{t5}[multiple]", str(q5)] + std_paf, {"RC_LASTZ_FORCE_STOCK_REF": "1"})
        ref5_sha = sha256_bytes(ref5)
        for th in (73, 144, 160):
            p2_out = run_lz([f"{t5}[multiple]", str(q5)] + std_paf + ["-t", str(th)], {"RC_P2_ENABLE": "1"})
            assert sha256_bytes(p2_out) == ref5_sha, f"[06_high_threads_csr_mt] P2 direct mismatch at -t {th}"
            sh_out = run_lz([f"{t5}[multiple]", str(q5)] + std_paf + ["-t", str(th)], {"RC_P2_SHADOW": "1"})
            assert sha256_bytes(sh_out) == ref5_sha, f"[06_high_threads_csr_mt] L3 shadow mismatch at -t {th}"
        print(f"  [PASS] 06_high_threads_csr_mt_73_144_160: default b16l + L3 shadow at -t (73, 144, 160) 0 diffs ({len(ref5)} B)", flush=True)

        print("=== ALL P2 L3 SHADOW & EDGE-CASE TESTS PASSED (0 DIFFS) ===")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    main()
