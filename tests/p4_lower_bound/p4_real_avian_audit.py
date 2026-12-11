#!/usr/bin/env python3
"""
Standalone offline empirical audit on real 10-Bird avian microbenchmark fixtures on p3.
Does NOT modify any repository files or golden fixtures.
Measures on real avian chromosomes (galGal6_0 vs cotJap2_0 [close] & aquChr2_3 vs Anc3_5 [distant]):
  1. Wall time, PAF row count, aligned query-interval base coverage, and SHA-256 vs Mode 1A golden:
     - Mode 1A baseline : --step=1 --seed=12of19 --transition (p_rand = 1.000 * p_0)
     - Strong seed A    : --step=1 --seed=14of22 --transition (p_rand = 0.072 * p_0 <= 1/10)
     - Strong seed B    : --step=1 --seed=12of19 --notransition (p_rand = 0.077 * p_0 <= 1/10)
     - Sparse step      : --step=2 --seed=12of19 --transition (p_rand = 0.500 * p_0)
     - Strong RY-hybrid : --step=1 --seed=11101T0110T101T1111 --transition (12 '1' + 3 'T' = 27b -> 0.125 * p_0)
  2. Exact count of real surviving avian PAF intervals in Mode 1A that are COMPLETELY MISSED (0% overlap)
     by 14of22+trans and 12of19-notrans, proving real biological counterexamples exist in 10-Bird!
"""
import hashlib
import os
import subprocess
import tempfile
import time
from pathlib import Path

BASE = Path("/home/user_home/yzk/workspace/rabbit-cactus")
BIN = str(BASE / "bin" / "rabbitlastz")
FIX = Path("/home/user_home/yzk/workspace/rabbit-cactus-fixtures/v6_microbench")


def merged_query_bases(paf_path: Path):
    by_q = {}
    rows = 0
    with open(paf_path, "r") as f:
        for line in f:
            if not line.strip():
                continue
            rows += 1
            cols = line.split("\t")
            qn, qs, qe = cols[0], int(cols[2]), int(cols[3])
            by_q.setdefault(qn, []).append((qs, qe))
    tot = 0
    merged_map = {}
    for qn, ivs in by_q.items():
        ivs.sort()
        m = []
        for s, e in ivs:
            if not m or s > m[-1][1]:
                m.append([s, e])
            elif e > m[-1][1]:
                m[-1][1] = e
        merged_map[qn] = m
        tot += sum(e - s for s, e in m)
    return rows, tot, merged_map


def count_completely_missed_rows(base_paf: Path, cand_merged_map):
    missed = 0
    missed_examples = []
    with open(base_paf, "r") as f:
        for line in f:
            if not line.strip():
                continue
            cols = line.split("\t")
            qn, qs, qe, st, tn, ts, te = cols[0], int(cols[2]), int(cols[3]), cols[4], cols[5], int(cols[7]), int(cols[8])
            ivs = cand_merged_map.get(qn, [])
            # Binary search for any overlap with [qs, qe)
            lo, hi = 0, len(ivs)
            ov = False
            while lo < hi:
                mid = (lo + hi) // 2
                if ivs[mid][1] <= qs:
                    lo = mid + 1
                elif ivs[mid][0] >= qe:
                    hi = mid
                else:
                    ov = True
                    break
            if not ov:
                missed += 1
                if len(missed_examples) < 3:
                    missed_examples.append(f"{qn}:{qs}-{qe}({st}) -> {tn}:{ts}-{te} (len={qe-qs}bp)")
    return missed, missed_examples


def run_case(pair_name: str, target_spec: str, query_spec: str):
    print(f"\n=== Real Avian Chromosome Pair: {pair_name} ===")
    configs = [
        ("Mode1A_12of19+trans (1.000*p0)", ["--step=1"]),
        ("Step2_12of19+trans  (0.500*p0)", ["--step=2"]),
        ("Strong_14of22+trans (0.072*p0)", ["--step=1", "--seed=14of22"]),
        ("Strong_12of19_exact (0.077*p0)", ["--step=1", "--notransition"]),
    ]
    with tempfile.TemporaryDirectory(dir="/dev/shm") as td:
        td_p = Path(td)
        base_paf = None
        base_bases = 0
        base_sha = ""
        base_wall = 0.0
        for label, extra in configs:
            out_p = td_p / f"{label.split()[0]}.paf"
            env = dict(os.environ, RABBITLASTZ_SHM_CACHE="0")
            cmd = [
                "taskset", "-c", "0-17,72-89",
                BIN, target_spec, query_spec,
                "--format=paf:wfmash",
                "--ambiguous=iupac,100,100",
                "--ydrop=4000",
                "--hspthresh=2200",
                "--gappedthresh=2400",
                "--queryhspbest=300000",
                "-t", "36",
                *extra,
            ]
            t0 = time.monotonic()
            with open(out_p, "wb") as fout:
                subprocess.run(cmd, env=env, stdout=fout, stderr=subprocess.DEVNULL, check=True)
            wall = time.monotonic() - t0
            sha = hashlib.sha256(out_p.read_bytes()).hexdigest()[:16]
            rows, qbases, mmap = merged_query_bases(out_p)
            if base_paf is None:
                base_paf = out_p
                base_bases = qbases
                base_sha = sha
                base_wall = wall
                print(f"  {label:<32} | wall={wall:6.2f}s (1.00x) | rows={rows:7d} | q_cov_bp={qbases:10d} (100.000%) | sha={sha} [GOLDEN]")
            else:
                missed, exs = count_completely_missed_rows(base_paf, mmap)
                cov_pct = 100.0 * qbases / base_bases if base_bases else 100.0
                sp = base_wall / wall if wall > 0 else 0.0
                exact = "EXACT" if sha == base_sha else "DIFF "
                print(f"  {label:<32} | wall={wall:6.2f}s ({sp:4.2f}x) | rows={rows:7d} | q_cov_bp={qbases:10d} ({cov_pct:7.3f}%) | sha={sha} [{exact}] | zero_overlap_missed_PAFs={missed}")
                for ex in exs:
                    print(f"      real missed PAF example: {ex}")


def main():
    run_case(
        "b_distant_outgroup (aquChr2_3 98MB vs Anc3_5 95MB)",
        f"{FIX}/aquChr2_3.fa[multiple][nameparse=darkspace]",
        f"{FIX}/Anc3_5.fa[nameparse=darkspace]",
    )
    run_case(
        "a_close_homolog (galGal6_0 91MB vs cotJap2_0 91MB)",
        f"{FIX}/galGal6_0.fa[multiple][nameparse=darkspace]",
        f"{FIX}/cotJap2_0.fa[nameparse=darkspace]",
    )


if __name__ == "__main__":
    main()
