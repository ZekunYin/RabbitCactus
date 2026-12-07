#!/usr/bin/env python3
"""
End-to-end verification suite for RabbitCactus Step 3 (M3a / Stage D2):
  Native C++20 Progressive DAG Engine (`bin/rabbit-cactus` / `dropin/cactus`) + `dropin/cactus-hal2maf`.
Tests:
  1. 4-species 3-ancestor progressive phylogeny with unlabeled internal nodes (`Anc0, Anc1, Anc2`),
     `.fa.gz` compressed inputs, multi-outgroup `trimIngroups` + `trimOutgroups`, Red masking, and `--validate`.
  2. Strict thread-count invariance (`--maxCores 1` == `--maxCores 8` 100% SHA-256 identical `.chal` & `.maf`).
  3. 3-child multifurcation tree (`multifurcationPairSecondaries` + `sharedSpecies` CAF secondary filter).
  4. `--root` subtree alignment mode.
"""
import gzip
import hashlib
import os
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
DROPIN_DIR = REPO_ROOT / "dropin"


def run_cmd(cmd, env=None):
    p = subprocess.Popen([str(x) for x in cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    out, err = p.communicate()
    if p.returncode != 0:
        raise RuntimeError(
            "Command failed (rc={}): {}\nSTDOUT:\n{}\nSTDERR:\n{}".format(
                p.returncode,
                " ".join(str(x) for x in cmd),
                out.decode("utf-8", "replace"),
                err.decode("utf-8", "replace"),
            )
        )
    return out, err


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha256_file(p):
    return sha256_bytes(Path(p).read_bytes())


def mutate_seq(seq, rng, sub_rate=0.025, indel_rate=0.003):
    bases = "ACGT"
    out = []
    i = 0
    n = len(seq)
    while i < n:
        if rng.random() < indel_rate and i + 5 < n:
            if rng.random() < 0.5:
                i += rng.randint(1, 5)
                continue
            else:
                out.append("".join(rng.choice(bases) for _ in range(rng.randint(1, 5))))
        c = seq[i]
        if c.upper() in bases and rng.random() < sub_rate:
            nb = rng.choice([b for b in bases if b != c.upper()])
            out.append(nb.lower() if c.islower() else nb)
        else:
            out.append(c)
        i += 1
    return "".join(out)


def write_fasta(d, path, gzipped=False):
    lines = []
    for name, seq in d.items():
        lines.append(">" + name)
        for i in range(0, len(seq), 60):
            lines.append(seq[i : i + 60])
    raw = ("\n".join(lines) + "\n").encode("utf-8")
    if gzipped:
        with gzip.open(str(path), "wb") as gf:
            gf.write(raw)
    else:
        Path(path).write_bytes(raw)


def main():
    print("=== Running RabbitCactus M3a Native C++20 Progressive Engine Test Suite ===", flush=True)
    tmp = Path(tempfile.mkdtemp(prefix="rc_test_engine_"))
    try:
        rng = random.Random(20261207)
        bases = "ACGT"
        te = "".join(rng.choice(bases) for _ in range(220))
        chunks1, chunks2 = [], []
        for b in range(25):
            chunks1.append("".join(rng.choice(bases) for _ in range(2500)))
            chunks2.append("".join(rng.choice(bases) for _ in range(2000)))
            if b % 3 == 0:
                chunks1.append(te)
                chunks2.append(te)
        root_c1 = "".join(chunks1)
        root_c2 = "".join(chunks2)

        anc1_c1 = mutate_seq(root_c1, rng, 0.02, 0.002)
        anc1_c2 = mutate_seq(root_c2, rng, 0.02, 0.002)
        anc2_c1 = mutate_seq(root_c1, rng, 0.02, 0.002)
        anc2_c2 = mutate_seq(root_c2, rng, 0.02, 0.002)

        spA = {"chr1": "RYKMSWBDHVrykmswbdhv" + mutate_seq(anc1_c1, rng, 0.02), "chr2": mutate_seq(anc1_c2, rng, 0.02)}
        spB = {"scaf1": mutate_seq(anc1_c1, rng, 0.025), "scaf2": mutate_seq(anc1_c2, rng, 0.025)}
        spC = {"ctg1": mutate_seq(anc2_c1, rng, 0.025), "ctg2": mutate_seq(anc2_c2, rng, 0.025)}
        spD = {"seq1": mutate_seq(anc2_c1, rng, 0.03), "seq2": mutate_seq(anc2_c2, rng, 0.03)}

        faA = tmp / "spA.fa.gz"  # Exercise native gzipped FASTA ingestion!
        faB = tmp / "spB.fa"
        faC = tmp / "spC.fa.gz"
        faD = tmp / "spD.fa"
        write_fasta(spA, faA, gzipped=True)
        write_fasta(spB, faB, gzipped=False)
        write_fasta(spC, faC, gzipped=True)
        write_fasta(spD, faD, gzipped=False)

        seqfile4 = tmp / "4way.txt"
        seqfile4.write_text(
            "((spA:0.025,spB:0.025):0.02,(spC:0.025,spD:0.03):0.02);\n"
            "*spA {}\n"
            "spB {}\n"
            "*spC {}\n"
            "spD {}\n".format(faA, faB, faC, faD)
        )

        print("  [1/3] Testing 4-species progressive tree (1c == 8c SHA-256 exact + .fa.gz + --validate)...", flush=True)
        hal_1c = tmp / "4way_1c.hal"
        hal_8c = tmp / "4way_8c.hal"
        maf_1c = tmp / "4way_1c.maf"
        maf_8c = tmp / "4way_8c.maf.gz"

        run_cmd([DROPIN_DIR / "cactus", tmp / "js1", seqfile4, hal_1c, "--maxCores", "1", "--validate"])
        run_cmd([DROPIN_DIR / "cactus", tmp / "js8", seqfile4, hal_8c, "--maxCores", "8", "--consCores", "4", "--validate"])

        assert hal_1c.read_bytes()[:8] == b"CHAL0001"
        assert sha256_file(hal_1c) == sha256_file(hal_8c), "4-way .chal mismatch between 1c and 8c!"

        tree_out, _ = run_cmd([DROPIN_DIR / "halStats", "--tree", hal_8c])
        tree_str = tree_out.decode("utf-8").strip()
        assert "Anc0" in tree_str and "Anc1" in tree_str and "Anc2" in tree_str, f"Unexpected tree: {tree_str}"

        run_cmd([DROPIN_DIR / "cactus-hal2maf", tmp / "jsm1", hal_1c, maf_1c, "--refGenome", "spA", "--noAncestors", "--maxCores", "1"])
        run_cmd([DROPIN_DIR / "cactus-hal2maf", tmp / "jsm8", hal_8c, maf_8c, "--refGenome", "spA", "--noAncestors", "--maxCores", "8"])
        maf_8c_raw = gzip.decompress(maf_8c.read_bytes())
        assert sha256_file(maf_1c) == sha256_bytes(maf_8c_raw), "4-way MAF mismatch 1c vs 8c!"
        assert b"s\tspA.chr1" in maf_8c_raw and b"s\tspD.seq" in maf_8c_raw
        print("        OK: 4-way progressive CHAL + MAF 100% SHA-256 identical (1c == 8c)!", flush=True)

        print("  [2/3] Testing --root subtree reconstruction (Anc1)...", flush=True)
        hal_sub = tmp / "sub_anc1.hal"
        run_cmd([DROPIN_DIR / "cactus", tmp / "js_sub", seqfile4, hal_sub, "--root", "Anc1", "--maxCores", "4", "--validate"])
        genomes_out, _ = run_cmd([DROPIN_DIR / "halStats", "--genomes", hal_sub])
        genomes = set(genomes_out.decode("utf-8").split())
        assert genomes == {"Anc1", "spA", "spB"}, f"Unexpected genomes in --root Anc1 HAL: {genomes}"
        print("        OK: --root Anc1 subtree reconstructed cleanly ({})!".format(sorted(genomes)), flush=True)

        print("  [3/3] Testing 3-child multifurcation tree (multifurcationPairSecondaries)...", flush=True)
        seqfile_star = tmp / "star3.txt"
        seqfile_star.write_text(
            "(spA:0.025,spB:0.025,spC:0.03)Star0;\n"
            "spA {}\n"
            "spB {}\n"
            "spC {}\n".format(faA, faB, faC)
        )
        hal_star = tmp / "star3.hal"
        run_cmd([DROPIN_DIR / "cactus", tmp / "js_star", seqfile_star, hal_star, "--maxCores", "4", "--validate"])
        maf_star = tmp / "star3.maf"
        run_cmd([DROPIN_DIR / "cactus-hal2maf", tmp / "jsm_star", hal_star, maf_star, "--refGenome", "spA", "--noAncestors", "--maxCores", "4"])
        assert b"s\tspC.ctg" in maf_star.read_bytes()
        print("        OK: 3-child multifurcation tree passed!", flush=True)
    finally:
        shutil.rmtree(str(tmp), ignore_errors=True)

    print("=== All M3a Native C++20 Progressive Engine tests PASSED 100%! ===", flush=True)


if __name__ == "__main__":
    main()
