#!/usr/bin/env python3
"""
72-core benchmark comparing stock HDF5 HAL (halAppendCactusSubtree + hal2maf)
against rabbit-cactus Scheme 3B (.chal + parallel Interval-Run dropin/hal2maf).
Compatible with Python 3.6+.
"""
import argparse
import hashlib
import json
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


def find_stock_hal_dir():
    candidates = []
    if os.environ.get("REAL_HAL_BIN_DIR"):
        candidates.append(Path(os.environ["REAL_HAL_BIN_DIR"]))
    home = Path.home()
    candidates.extend([
        home / "workspace" / "rabbit-cactus-fixtures" / "bin",
        home / "workspace" / "cactus-hal-codec-20261126" / "bin",
        REPO_ROOT.parent / "cactus-hal-codec-20261126" / "bin",
    ])
    for d in candidates:
        if (d / "halAppendCactusSubtree").exists() and (d / "hal2maf").exists():
            return d
    raise RuntimeError("Stock HAL binaries not found; set REAL_HAL_BIN_DIR.")


def run_timed(cmd, env=None):
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    out, err = p.communicate()
    dt = time.perf_counter() - t0
    if p.returncode != 0:
        raise RuntimeError(
            "Command failed (rc={}): {}\nSTDERR:\n{}".format(
                p.returncode, " ".join(str(x) for x in cmd), err.decode("utf-8", "replace")
            )
        )
    return dt, out, err


def sha256_file(path):
    h = hashlib.sha256()
    with open(str(path), "rb") as f:
        while True:
            b = f.read(4 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def generate_10species_progressive_c2h(work_dir, genome_bp, seg_bp=100, num_contigs=4):
    """
    Build a 10-leaf balanced/caterpillar avian-like progressive tree (9 internal nodes Anc0..Anc8, 10 leaves Sp0..Sp9):
      Anc0 -> (Anc1, Anc2)
      Anc1 -> (Anc3, Anc4), Anc2 -> (Anc5, Anc6)
      Anc3 -> (Anc7, Sp0), Anc4 -> (Anc8, Sp1), Anc5 -> (Sp2, Sp3), Anc6 -> (Sp4, Sp5)
      Anc7 -> (Sp6, Sp7), Anc8 -> (Sp8, Sp9)
    Total = 19 genomes. BFS order of internal subtrees: Anc0, Anc1, Anc2, Anc3, Anc4, Anc5, Anc6, Anc7, Anc8.
    """
    subtrees = [
        ("Anc0", [("Anc1", 0.05), ("Anc2", 0.06)]),
        ("Anc1", [("Anc3", 0.04), ("Anc4", 0.04)]),
        ("Anc2", [("Anc5", 0.05), ("Anc6", 0.05)]),
        ("Anc3", [("Anc7", 0.03), ("Sp0", 0.02)]),
        ("Anc4", [("Anc8", 0.03), ("Sp1", 0.02)]),
        ("Anc5", [("Sp2", 0.03), ("Sp3", 0.03)]),
        ("Anc6", [("Sp4", 0.03), ("Sp5", 0.03)]),
        ("Anc7", [("Sp6", 0.01), ("Sp7", 0.01)]),
        ("Anc8", [("Sp8", 0.01), ("Sp9", 0.01)]),
    ]

    contig_bp = (genome_bp // num_contigs // seg_bp) * seg_bp
    segs_per_contig = contig_bp // seg_bp
    actual_genome_bp = contig_bp * num_contigs

    rng = random.Random(42)
    tile = "".join("ACGTacgt"[rng.randrange(8)] for _ in range(4096))
    repeats = (contig_bp // len(tile)) + 2
    master_seq = (tile * repeats)[:contig_bp]

    all_genomes = ["Anc{}".format(i) for i in range(9)] + ["Sp{}".format(i) for i in range(10)]
    genome_seqs = {}
    for g_idx, g in enumerate(all_genomes):
        rot = (g_idx * 137) % 1024
        rot_seq = (master_seq[rot:] + master_seq[:rot])[:contig_bp]
        genome_seqs[g] = [("{}_chr{}".format(g, c + 1), rot_seq) for c in range(num_contigs)]

    bundles = []
    next_seg_name = 1

    for step_idx, (parent, children) in enumerate(subtrees):
        nw_path = work_dir / ("step_{}_{}.nw".format(step_idx, parent))
        c2h_path = work_dir / ("step_{}_{}.c2h".format(step_idx, parent))
        fa_path = work_dir / ("step_{}_{}.fa".format(step_idx, parent))

        nw_str = "({}){};\n".format(
            ",".join("{}:{}".format(c, bl) for c, bl in children), parent
        )
        nw_path.write_text(nw_str)

        # Vary bottom segment size slightly on odd steps (e.g. half-segments) so parse edges cross segments realistically
        bot_seg_bp = seg_bp if (step_idx % 2 == 0) else (seg_bp // 2)
        bot_per_contig = contig_bp // bot_seg_bp

        c2h_parts = []
        fa_parts = []
        parent_contig_names = []

        for c_idx, (seq_name, seq_dna) in enumerate(genome_seqs[parent]):
            c2h_parts.append("s\t'{}'\t'{}'\t1\n".format(parent, seq_name))
            fa_parts.append(">{}\n{}\n".format(seq_name, seq_dna))
            seg_ids = []
            body = []
            for s in range(bot_per_contig):
                nm = next_seg_name
                next_seg_name += 1
                seg_ids.append(nm)
                body.append("a\t{}\t{}\t{}\n".format(nm, s * bot_seg_bp, bot_seg_bp))
            c2h_parts.append("".join(body))
            parent_contig_names.append(seg_ids)

        for child_slot, (child, _) in enumerate(children):
            for c_idx, (seq_name, seq_dna) in enumerate(genome_seqs[child]):
                c2h_parts.append("s\t'{}'\t'{}'\t0\n".format(child, seq_name))
                fa_parts.append(">{}\n{}\n".format(seq_name, seq_dna))
                p_ids = parent_contig_names[c_idx]
                body = []
                for s in range(bot_per_contig):
                    pos = s * bot_seg_bp
                    m = (s + step_idx * 7 + child_slot * 13) % 64
                    if m == 17:
                        # Insertion (no parent)
                        body.append("a\t{}\t{}\n".format(pos, bot_seg_bp))
                    elif m == 33 and s > 0:
                        # Tandem duplication (paralog of s - 1)
                        body.append("a\t{}\t{}\t{}\t{}\n".format(
                            pos, bot_seg_bp, p_ids[s - 1], 0 if (s & 1) else 1
                        ))
                    elif m in (9, 10):
                        # Inversion block
                        body.append("a\t{}\t{}\t{}\t0\n".format(pos, bot_seg_bp, p_ids[s]))
                    else:
                        body.append("a\t{}\t{}\t{}\t1\n".format(pos, bot_seg_bp, p_ids[s]))
                c2h_parts.append("".join(body))

        c2h_path.write_text("".join(c2h_parts))
        fa_path.write_text("".join(fa_parts))
        bundles.append((c2h_path, fa_path, nw_path))

    return bundles, actual_genome_bp


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome-mb", type=float, default=8.0,
                    help="Size per genome in Mbp for 19-genome (10-leaf, 9-ancestor) progressive benchmark [default: 8.0 -> 152 Mbp total]")
    ap.add_argument("--threads", type=int, default=32,
                    help="Thread count for rabbit-cactus multi-threaded run [default: 32]")
    ap.add_argument("--skip-default-hdf5", action="store_true",
                    help="Skip stock halAppendCactusSubtree without --inMemory if too slow")
    args = ap.parse_args()

    stock_dir = find_stock_hal_dir()
    env_dropin = os.environ.copy()
    env_dropin["PATH"] = "{}:{}:{}".format(DROPIN_DIR, stock_dir, env_dropin.get("PATH", ""))
    env_dropin["REAL_HAL_BIN_DIR"] = str(stock_dir)

    shm_base = "/dev/shm" if os.access("/dev/shm", os.W_OK | os.X_OK) else None
    work_dir = Path(tempfile.mkdtemp(prefix="rabbit_chal_bench_", dir=shm_base))

    try:
        genome_bp = int(args.genome_mb * 1_000_000)
        print("[bench] Generating 10-species (19-genome, 9-subtree) progressive fixture (~{:.1f} Mbp/genome)...".format(
            genome_bp / 1e6))
        t_gen0 = time.perf_counter()
        bundles, actual_bp = generate_10species_progressive_c2h(work_dir, genome_bp)
        print("[bench] Generated 9 subtree (.c2h+.fa+.nw) bundles in {:.2f}s (total DNA across 19 genomes = {:.2f} Mbp)".format(
            time.perf_counter() - t_gen0, (actual_bp * 19) / 1e6))

        # 1. Stock halAppendCactusSubtree (--inMemory, which Cactus uses in cactus_align.py / progressive)
        stock_hal_mem = work_dir / "stock_inmem.hal"
        t_stock_append_mem = 0.0
        for c2h, fa, nw in bundles:
            dt, _, _ = run_timed([str(stock_dir / "halAppendCactusSubtree"),
                                  str(c2h), str(fa), str(nw), str(stock_hal_mem), "--inMemory"])
            t_stock_append_mem += dt

        t_stock_append_disk = None
        if not args.skip_default_hdf5 and actual_bp <= 2_000_000:
            stock_hal_disk = work_dir / "stock_disk.hal"
            t_stock_append_disk = 0.0
            for c2h, fa, nw in bundles:
                dt, _, _ = run_timed([str(stock_dir / "halAppendCactusSubtree"),
                                      str(c2h), str(fa), str(nw), str(stock_hal_disk)])
                t_stock_append_disk += dt

        # 2. rabbit-cactus dropin/halAppendCactusSubtree (.chal)
        chal_file = work_dir / "rabbit.chal"
        t_chal_append = 0.0
        for c2h, fa, nw in bundles:
            dt, _, _ = run_timed([str(DROPIN_DIR / "halAppendCactusSubtree"),
                                  str(c2h), str(fa), str(nw), str(chal_file),
                                  "-t", str(args.threads)], env=env_dropin)
            t_chal_append += dt

        # 3. MAF export: Stock hal2maf vs rabbit-cactus dropin/hal2maf (-t 1 and -t threads)
        maf_flags = ["--refGenome", "Sp0", "--noAncestors", "--maxBlockLen", "10000"]
        stock_maf = work_dir / "stock.maf"
        chal_maf_t1 = work_dir / "chal_t1.maf"
        chal_maf_mt = work_dir / "chal_mt.maf"

        t_stock_maf, _, _ = run_timed([str(stock_dir / "hal2maf"), str(stock_hal_mem), str(stock_maf)] + maf_flags)
        t_chal_maf_t1, _, _ = run_timed([str(DROPIN_DIR / "hal2maf"), str(chal_file), str(chal_maf_t1), "-t", "1"] + maf_flags,
                                        env=env_dropin)
        t_chal_maf_mt, _, _ = run_timed([str(DROPIN_DIR / "hal2maf"), str(chal_file), str(chal_maf_mt),
                                         "-t", str(args.threads)] + maf_flags, env=env_dropin)

        h_stock = sha256_file(stock_maf)
        h_t1 = sha256_file(chal_maf_t1)
        h_mt = sha256_file(chal_maf_mt)
        assert h_stock == h_t1 == h_mt, "MAF SHA-256 mismatch! {} vs {} vs {}".format(h_stock, h_t1, h_mt)

        hal_bytes = stock_hal_mem.stat().st_size
        chal_bytes = chal_file.stat().st_size
        maf_bytes = stock_maf.stat().st_size

        results = {
            "genome_bp": actual_bp,
            "total_dna_bp": actual_bp * 19,
            "threads": args.threads,
            "hal_size_mib": round(hal_bytes / (1024 * 1024), 2),
            "chal_size_mib": round(chal_bytes / (1024 * 1024), 2),
            "maf_size_mib": round(maf_bytes / (1024 * 1024), 2),
            "stock_append_inmem_sec": round(t_stock_append_mem, 4),
            "stock_append_disk_sec": round(t_stock_append_disk, 4) if t_stock_append_disk is not None else None,
            "chal_append_sec": round(t_chal_append, 4),
            "append_speedup_vs_inmem": round(t_stock_append_mem / max(t_chal_append, 1e-6), 2),
            "stock_hal2maf_sec": round(t_stock_maf, 4),
            "chal_hal2maf_t1_sec": round(t_chal_maf_t1, 4),
            "chal_hal2maf_mt_sec": round(t_chal_maf_mt, 4),
            "hal2maf_t1_speedup": round(t_stock_maf / max(t_chal_maf_t1, 1e-6), 2),
            "hal2maf_mt_speedup": round(t_stock_maf / max(t_chal_maf_mt, 1e-6), 2),
            "end_to_end_stock_sec": round(t_stock_append_mem + t_stock_maf, 4),
            "end_to_end_chal_sec": round(t_chal_append + t_chal_maf_mt, 4),
            "end_to_end_speedup": round((t_stock_append_mem + t_stock_maf) / max(t_chal_append + t_chal_maf_mt, 1e-6), 2),
            "maf_sha256_exact": True,
            "maf_sha256": h_stock,
        }
        print(json.dumps(results, indent=2))
        return 0
    finally:
        shutil.rmtree(str(work_dir), ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
