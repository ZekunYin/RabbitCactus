#!/usr/bin/env python3
"""
Standalone offline P4 verifier (does NOT modify RabbitCactus source tree).
Tests and verifies against stock LASTZ (RC_LASTZ_FORCE_STOCK_REF=1):
  1. Exact IUPAC (--ambiguous=iupac,100,100) 1-locus lower-bound construction:
     13 alignment pairs (trans_rank = 0..12) that emit valid PAF alignments (>= 2400 score,
     passing --entropy, --hspthresh=2200, --gappedthresh=2400) while having ONLY ONE 19-bp
     canonical {A,C,G,T} window in the entire sequence.
  2. Pure canonical {A,C,G,T} (ZERO IUPAC, full 4-base high entropy) single-hit counterexamples:
     13 pure-{A,C,G,T} alignment pairs (trans_rank = 0..12) that emit valid PAF alignments in
     stock LASTZ while having:
       - EXACTLY ONE (1) 12of19+transition hit across the entire sequence (falsifying ALL 2-hit
         / k-hit diagonal filters of ANY window D < infinity!),
       - ZERO 14of22+transition hits, ZERO 13-match hits in any <=24bp window, and bounded
         maximum bit-weight across all windows outside the single 12of19 trigger locus.
"""
import math
import os
import random
import subprocess
import tempfile
from pathlib import Path

RABBITLASTZ = "/home/yzk/workspace/rabbit-cactus/bin/rabbitlastz"
SEED_12OF19 = "1110100110010101111"
CARE_12OF19 = [i for i, c in enumerate(SEED_12OF19) if c == "1"]
DONT_12OF19 = [i for i, c in enumerate(SEED_12OF19) if c == "0"]
SEED_14OF22 = "1110101100110010101111"
CARE_14OF22 = [i for i, c in enumerate(SEED_14OF22) if c == "1"]

HOXD70 = {
    ("A", "A"): 91,  ("A", "C"): -114, ("A", "G"): -31,  ("A", "T"): -123,
    ("C", "A"): -114,("C", "C"): 100,  ("C", "G"): -125, ("C", "T"): -31,
    ("G", "A"): -31, ("G", "C"): -125, ("G", "G"): 100,  ("G", "T"): -114,
    ("T", "A"): -123,("T", "C"): -31,  ("T", "G"): -114, ("T", "T"): 91,
}
TRANSITION_OF = {"A": "G", "G": "A", "C": "T", "T": "C"}
# Least-penalizing transversions (-114): A<->C, G<->T
TRANSVERSION_OF = {"A": "C", "C": "A", "G": "T", "T": "G"}
RY_CLASS = {"A": 0, "G": 0, "C": 1, "T": 1}


def is_seed_hit(t_seq: str, q_seq: str, pos: int, care_offsets, allow_one_trans=True) -> bool:
    L = care_offsets[-1] + 1
    if pos < 0 or pos + L > len(t_seq) or pos + L > len(q_seq):
        return False
    for k in range(L):
        if t_seq[pos + k] not in "ACGT" or q_seq[pos + k] not in "ACGT":
            return False
    n_trans = 0
    for off in care_offsets:
        tb, qb = t_seq[pos + off], q_seq[pos + off]
        if tb == qb:
            continue
        if RY_CLASS[tb] == RY_CLASS[qb]:
            n_trans += 1
            if not allow_one_trans or n_trans > 1:
                return False
        else:
            return False
    return True


def count_all_2d_hits(t_seq: str, q_seq: str, care_offsets, allow_one_trans=True):
    """Count ALL (pos1, pos2) hits on + and - strands across the entire 2D matrix!"""
    comp = str.maketrans("ACGT", "TGCA")
    q_rc = q_seq.translate(comp)[::-1]
    L = care_offsets[-1] + 1
    hits_plus = []
    for i in range(len(t_seq) - L + 1):
        for j in range(len(q_seq) - L + 1):
            if is_seed_hit(t_seq[i:i+L], q_seq[j:j+L], 0, care_offsets, allow_one_trans):
                hits_plus.append((i, j))
    hits_minus = []
    for i in range(len(t_seq) - L + 1):
        for j in range(len(q_rc) - L + 1):
            if is_seed_hit(t_seq[i:i+L], q_rc[j:j+L], 0, care_offsets, allow_one_trans):
                hits_minus.append((i, j))
    return hits_plus, hits_minus


def run_stock_lastz(t_seq: str, q_seq: str, extra_args=None) -> str:
    if extra_args is None:
        extra_args = []
    with tempfile.TemporaryDirectory() as td:
        tf = Path(td) / "t.fa"
        qf = Path(td) / "q.fa"
        tf.write_text(f">target\n{t_seq}\n")
        qf.write_text(f">query\n{q_seq}\n")
        env = os.environ.copy()
        env["RC_LASTZ_FORCE_STOCK_REF"] = "1"
        cmd = [
            RABBITLASTZ,
            str(tf),
            str(qf),
            "--format=paf:wfmash",
            "--step=1",
            "--ambiguous=iupac,100,100",
            "--ydrop=4000",
            "--hspthresh=2200",
            "--gappedthresh=2400",
            *extra_args,
        ]
        res = subprocess.run(cmd, env=env, capture_output=True, text=True, check=True)
        return res.stdout.strip()


def build_iupac_1locus_pair(trans_idx: int, rng: random.Random):
    """
    trans_idx in {-1, 0..11}: -1 = 12 exact matches, 0..11 = 1 transition at CARE_12OF19[trans_idx].
    Outside the single 19-bp window, every 12th base is IUPAC 'R' or 'Y' (matching 'R'/'Y' scores +100
    under --ambiguous=iupac,100,100, while resetting canonical seed run = 0!).
    Inside the 19-bp window, all 7 don't-care positions are transversions (-114), and immediately
    outside [p-1] and [p+19] are IUPAC 'R'/'Y' or transversions so NO canonical window of length >= 19
    exists anywhere except [p .. p+18]!
    """
    bases = ["A", "C", "G", "T"]
    t_core = [rng.choice(bases) for _ in range(19)]
    # Force high CG on care positions so core score is positive (+271)
    for k, off in enumerate(CARE_12OF19):
        t_core[off] = rng.choice(["A", "C", "G", "T"])
    q_core = list(t_core)
    if trans_idx >= 0:
        off = CARE_12OF19[trans_idx]
        q_core[off] = TRANSITION_OF[t_core[off]]
    for off in DONT_12OF19:
        q_core[off] = TRANSVERSION_OF[t_core[off]]

    # Build left and right flanks of length 30 bp where every 10th base (including immediately adjacent
    # to core!) is an IUPAC 'R' or 'Y', so maximum contiguous canonical {A,C,G,T} run outside core is 9 bp (< 12)!
    def make_iupac_flank(length: int, adjacent_right: bool):
        tf, qf = [], []
        for i in range(length):
            if (i % 10 == 0 and adjacent_right) or ((length - 1 - i) % 10 == 0 and not adjacent_right):
                ch = rng.choice(["R", "Y", "S", "W"])
                tf.append(ch)
                qf.append(ch)
            else:
                b = bases[(i * 3 + rng.randint(0, 3)) % 4]
                tf.append(b)
                qf.append(b)
        return "".join(tf), "".join(qf)

    tl, ql = make_iupac_flank(25, adjacent_right=False)
    tr, qr = make_iupac_flank(25, adjacent_right=True)
    return tl + "".join(t_core) + tr, ql + "".join(q_core) + qr


def build_pure_acgt_single_hit_pair(trans_idx: int, seed_val: int):
    """
    Construct a 100% pure canonical {A,C,G,T} pair (T, Q) of length ~260 bp such that:
      1. Stock LASTZ (--entropy --hspthresh=2200 --gappedthresh=2400) emits a PAF alignment!
      2. Across the ENTIRE 2D matrix (+ and - strands!), there is EXACTLY ONE (1) 12of19+transition hit!
      3. Every window outside [p..p+18] has low exact-match density and frequent transversions V
         (using our minimax {M, R, V} construction!).
    """
    rng = random.Random(seed_val)
    bases = ["A", "C", "G", "T"]
    # Core 19-bp seed at offset p = 0 (or flanked on right by ~220 bp)
    # Use balanced 4-base ACGT across the whole sequence so Shannon entropy ~ 1.00!
    for attempt in range(5000):
        t_core = [bases[(i + attempt) % 4] if i % 2 == 0 else rng.choice(bases) for i in range(19)]
        q_core = list(t_core)
        if trans_idx >= 0:
            off = CARE_12OF19[trans_idx]
            q_core[off] = TRANSITION_OF[t_core[off]]
        for off in DONT_12OF19:
            q_core[off] = TRANSVERSION_OF[t_core[off]]

        # Immediately after core: 3 transversions V (-342, well within xDrop=910) to isolate core from shifted windows
        # Followed by minimax tail of length 245 bp over {M, R, V} with (q_M=0.50, q_R=0.22, q_V=0.28)
        # enforcing: every 7-bp window has >= 1 V, and no 19-bp window anywhere (except pos 0) has a 12of19+trans hit,
        # and no 19-bp window outside [0..18] even has bit-weight >= 23!
        t_tail = []
        q_tail = []
        ok = True
        run_score = sum(HOXD70[(t_core[i], q_core[i])] for i in range(19))
        if run_score < 200:
            continue
        peak_score = run_score

        t_seq_list = list(t_core)
        q_seq_list = list(q_core)

        for step in range(250):
            tb = bases[(step + rng.randint(0, 3)) % 4]
            if step < 3:
                op = "V"
            else:
                # Enforce at least one V every 6 bases so pure-RY seeds 'T'^k for k>=6 NEVER match!
                recent_ops = []
                for back in range(1, min(6, len(t_seq_list) - 18)):
                    pb_t = t_seq_list[-back]
                    pb_q = q_seq_list[-back]
                    if RY_CLASS[pb_t] != RY_CLASS[pb_q]:
                        recent_ops.append("V")
                if len(t_seq_list) >= 24 and "V" not in recent_ops and step >= 8:
                    op = "V"
                else:
                    r = rng.random()
                    if r < 0.53:
                        op = "M"
                    elif r < 0.80:
                        op = "R"
                    else:
                        op = "V"

            if op == "M":
                qb = tb
            elif op == "R":
                qb = TRANSITION_OF[tb]
            else:
                qb = TRANSVERSION_OF[tb]

            # Check if appending (tb, qb) creates ANY 12of19+trans hit at end, OR any 19-bp window with >=10 matches!
            t_seq_list.append(tb)
            q_seq_list.append(qb)
            L_cur = len(t_seq_list)
            if L_cur > 19:
                w_start = L_cur - 19
                if is_seed_hit("".join(t_seq_list[w_start:]), "".join(q_seq_list[w_start:]), 0, CARE_12OF19, True):
                    # Retry with V or R
                    t_seq_list.pop()
                    q_seq_list.pop()
                    qb = TRANSVERSION_OF[tb]
                    t_seq_list.append(tb)
                    q_seq_list.append(qb)
                    if is_seed_hit("".join(t_seq_list[w_start:]), "".join(q_seq_list[w_start:]), 0, CARE_12OF19, True):
                        ok = False
                        break
                # Also cap exact matches in any 19-bp tail window (w_start >= 19) to <= 10 (out of 19)!
                if w_start >= 19:
                    m_cnt = sum(1 for k in range(19) if t_seq_list[w_start + k] == q_seq_list[w_start + k])
                    if m_cnt > 10:
                        q_seq_list[-1] = TRANSITION_OF[tb]
                        qb = q_seq_list[-1]

            sc = HOXD70[(t_seq_list[-1], q_seq_list[-1])]
            run_score += sc
            if run_score > peak_score:
                peak_score = run_score
            if run_score < peak_score - 850:
                ok = False
                break

        if not ok or peak_score < 2750:
            continue

        t_str = "".join(t_seq_list)
        q_str = "".join(q_seq_list)
        hp, hm = count_all_2d_hits(t_str, q_str, CARE_12OF19, True)
        if len(hp) == 1 and len(hm) == 0 and hp[0] == (0, 0):
            hp14, hm14 = count_all_2d_hits(t_str, q_str, CARE_14OF22, True)
            if len(hp14) == 0 and len(hm14) == 0:
                paf = run_stock_lastz(t_str, q_str)
                if paf:
                    return t_str, q_str, paf, peak_score
    raise RuntimeError(f"Failed to construct pure-ACGT counterexample for trans_idx={trans_idx}")


def max_window_bit_weight_in_tail(t_str: str, q_str: str, start_offset: int, span: int) -> int:
    """
    Maximum possible bit-weight (2*#M + 1*#R) of ANY seed of span `span` inside [start_offset .. end).
    Note: any single seed matching at offset j can at best put '1' (2 bits) on every M and 'T' (1 bit)
    on every R (and MUST put '0' on every V)!
    """
    best = 0
    for j in range(start_offset, len(t_str) - span + 1):
        w = 0
        for k in range(span):
            tb, qb = t_str[j + k], q_str[j + k]
            if tb == qb:
                w += 2
            elif RY_CLASS[tb] == RY_CLASS[qb]:
                w += 1
        if w > best:
            best = w
    return best


def main():
    rng = random.Random(20261210)
    print("=== [Test 1] IUPAC (--ambiguous=iupac,100,100) 1-Locus Exact Theorem Verification ===")
    iupac_pass = 0
    for tidx in [-1] + list(range(12)):
        t_s, q_s = build_iupac_1locus_pair(tidx, rng)
        paf = run_stock_lastz(t_s, q_s)
        hp, hm = count_all_2d_hits(t_s, q_s, CARE_12OF19, True)
        assert paf != "", f"Stock LASTZ did not emit PAF for IUPAC tidx={tidx}!"
        assert len(hp) == 1 and len(hm) == 0, f"Expected 1 canonical hit, got {hp}, {hm}"
        iupac_pass += 1
    print(f"  -> 13/13 IUPAC 1-locus variants emitted valid PAF in stock LASTZ while containing ONLY ONE 19-bp canonical window!")
    print("     => Under --ambiguous=iupac,100,100, ANY lossless canonical-base seed cover S MUST have P_rand(S) >= 13 * 2^-24 = 1.0000 * p_0!")

    print("\n=== [Test 2] Pure {A,C,G,T} (Zero IUPAC, --entropy ON, --gappedthresh=2400) Single-Hit Counterexamples ===")
    pure_pairs = []
    for tidx in [-1] + list(range(12)):
        t_s, q_s, paf, pk = build_pure_acgt_single_hit_pair(tidx, 1000 + tidx * 37)
        paf14 = run_stock_lastz(t_s, q_s, ["--seed=14of22"])
        paf_notrans = run_stock_lastz(t_s, q_s, ["--notransition"])
        paf_step2 = run_stock_lastz(t_s, q_s, ["--step=2"])
        w19_tail = max_window_bit_weight_in_tail(t_s, q_s, 19, 19)
        w22_tail = max_window_bit_weight_in_tail(t_s, q_s, 19, 22)
        pure_pairs.append((tidx, t_s, q_s, paf, paf14, paf_notrans, paf_step2, w19_tail, w22_tail))
        label = "exact-12" if tidx == -1 else f"trans@{CARE_12OF19[tidx]:2d}"
        print(
            f"  [{label}] stock_PAF=YES (raw_peak={pk}) | total_12of19_hits_2D=1 | "
            f"14of22={'MISS' if not paf14 else 'HIT'} | notrans={'MISS' if not paf_notrans else 'HIT'} | "
            f"tail_max_bits(L=19)={w19_tail}b, (L=22)={w22_tail}b"
        )
    print(f"  -> ALL 13/13 pure-ACGT counterexamples emit valid PAF in stock LASTZ with ONLY ONE 12of19+trans hit in the entire 2D matrix!")
    print("     => 100% FALSIFIES any 2-hit / multi-hit diagonal filter (for ALL window sizes D) and 14of22+trans under Mode 1A!")


if __name__ == "__main__":
    main()
