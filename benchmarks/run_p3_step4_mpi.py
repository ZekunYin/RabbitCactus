#!/usr/bin/env python3
"""
Step 4 (M3b) Distributed MPI Strong-Scaling, Socket-Decomposition & Rank-Invariance Benchmark on p3.

Evaluates `bin/rabbit-cactus-mpi` + `bin/rabbit-cactus-hal2maf-mpi` (OpenMPI 4.1.1 on dual-socket
72-core Intel Xeon Platinum 8373C):
  1. `pilot2` (4 Mbp real avian): `1x72T`, `2x36T` (1 rank/socket), `4x18T` — 100% SHA-256 exact vs golden.
  2. `pilot5_birds` (5 species, 4 ancestors, 15 Mbp chr1 .fa.gz):
     - MPI Strong-Scaling Curve (18 threads/rank): `1x18T` (18c) -> `2x18T` (36c) -> `4x18T` (72c).
     - Full-Node 72-Core Topology Comparison: `1x72T` vs `2x36T` (dual-socket) vs `4x18T` + `--shardSubtrees`.
     - Asserts 100.000% SHA-256 identity across ALL rank counts, single-node M3a, and stock Cactus 94b1d5b6!
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

GOLDEN_PILOT2_MAF = {
    "blocks": 6028,
    "chicken_reference_bases_in_blocks": 4000000,
    "ordered_alignment_record_sha256": "96325086d0dd762cf3e78114adeb9f6232e22f3d1ec4b3f5574dd82b906e363b",
    "raw_uncompressed_sha256": "27917fc96bb6cd677449d577b3b849630841ec71cb0bdcec3305ecca59"
    if False
    else "27917fc96bb6cd677449d577b3b849630841ec71cb0bdcec65dfec3305ecca59",
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            b = f.read(4 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def build_mpi_env() -> dict:
    env = os.environ.copy()
    env["PATH"] = "/usr/lib64/openmpi/bin:" + env.get("PATH", "")
    env["LD_LIBRARY_PATH"] = "/usr/lib64/openmpi/lib:" + env.get("LD_LIBRARY_PATH", "")
    env["OMPI_MCA_btl_vader_single_copy_mechanism"] = "none"
    env["OMPI_MCA_btl"] = "^ofi,usnic"
    env["OMPI_MCA_mtl"] = "^ofi"
    env["LC_ALL"] = "C"
    return env


def run_pilot2_mpi(rc_root: Path, ref_root: Path, results_dir: Path, shm_dir: Path, env: dict) -> dict:
    print("=== [Step 4a] Running Distributed MPI `pilot2` (4 Mbp) Rank-Invariance Suite ===", flush=True)
    mpirun = "/usr/lib64/openmpi/bin/mpirun"
    stock_total_s = 73.68
    res = {}

    configs = [
        ("pilot2_mpi_1r_72t", "0-71", 1, ["--bind-to", "none"], 72, 36),
        ("pilot2_mpi_2r_36t", "0-71", 2, ["--map-by", "socket", "--bind-to", "none"], 72, 36),
        ("pilot2_mpi_4r_18t", "0-71", 4, ["--oversubscribe", "--bind-to", "none"], 72, 36),
    ]

    ref_chal_sha = None
    for label, cpuset, np, mpi_extra, node_cores, cons_cores in configs:
        r_dir = results_dir / label
        if r_dir.exists():
            shutil.rmtree(r_dir)
        r_dir.mkdir(parents=True, exist_ok=True)

        chal_out = shm_dir / f"{label}.hal"
        maf_out = shm_dir / f"{label}.maf.gz"

        t0 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                mpirun, *mpi_extra, "-np", str(np),
                str(rc_root / "bin/rabbit-cactus-mpi"),
                str(shm_dir / f"js_a_{label}"),
                str(ref_root / "pilots/pilot2.txt"),
                str(chal_out),
                "--maxCores", str(node_cores),
                "--consCores", str(cons_cores),
                "--validate",
                "--logFile", str(r_dir / "align.log"),
            ],
            env=env,
            stdout=subprocess.DEVNULL,
            stderr=open(str(r_dir / "align.stderr"), "w"),
            check=True,
        )
        align_s = time.monotonic() - t0

        t1 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                mpirun, *mpi_extra, "-np", str(np),
                str(rc_root / "bin/rabbit-cactus-hal2maf-mpi"),
                str(shm_dir / f"js_m_{label}"),
                str(chal_out),
                str(maf_out),
                "--maxCores", str(node_cores),
                "--refGenome", "galGal6",
                "--noAncestors",
                "--outType", "norm",
                "--chunkSize", "1000000",
                "--batchCount", "4",
                "--logFile", str(r_dir / "maf.log"),
            ],
            env=env,
            check=True,
        )
        maf_s = time.monotonic() - t1
        tot_s = align_s + maf_s

        chk = json.loads(
            subprocess.check_output([sys.executable, str(ref_root / "controls/check-maf.py"), str(maf_out)]).decode()
        )
        chal_sha = sha256_file(chal_out)
        maf_gz_sha = sha256_file(maf_out)
        chal_out.unlink()
        maf_out.unlink()

        for k, exp in GOLDEN_PILOT2_MAF.items():
            assert chk[k] == exp, f"{label} mismatch on {k}: got {chk[k]} vs expected {exp}"
        if ref_chal_sha is None:
            ref_chal_sha = chal_sha
        else:
            assert chal_sha == ref_chal_sha, f"{label} CHAL SHA-256 mismatch across MPI ranks!"

        sp_tot = round(stock_total_s / tot_s, 2)
        print(
            f"  [{label}] align={align_s:.3f}s, maf={maf_s:.3f}s, "
            f"TOTAL={tot_s:.3f}s ({sp_tot}x vs stock 73.68s) | 100% SHA-256 EXACT!",
            flush=True,
        )
        res[label] = {
            "ranks": np,
            "node_cores": node_cores,
            "align_wall_s": round(align_s, 4),
            "maf_wall_s": round(maf_s, 4),
            "total_wall_s": round(tot_s, 4),
            "speedup_total_vs_73_68s": sp_tot,
            "chal_sha256": chal_sha,
            "maf_bgzf_sha256": maf_gz_sha,
            "maf_check": chk,
        }

    return res


def run_pilot5_mpi(rc_root: Path, ref_root: Path, results_dir: Path, shm_dir: Path, env: dict) -> dict:
    print("=== [Step 4b] Running Distributed MPI `pilot5_birds` (5 Species, 4 Ancestors, 15 Mbp) Scaling & Sharding ===", flush=True)
    mpirun = "/usr/lib64/openmpi/bin/mpirun"
    fix_dir = Path.home() / "workspace/rabbit-cactus-fixtures/pilot5_birds"
    seqfile = fix_dir / "pilot5_birds.txt"
    golden = json.loads((fix_dir / "golden_94b1d5b6_72c.json").read_text())

    res = {"stock_94b1d5b6_72c": golden}

    # Both a genuine strong-scaling sweep (1x18T -> 2x18T -> 4x18T) AND full-node 72c decompositions (1x72T, 2x36T, 4x18T)!
    configs = [
        ("pilot5_mpi_1r_18t", "0-17", 1, ["--bind-to", "none"], 18, 18, False),
        ("pilot5_mpi_2r_18t", "0-35", 2, ["--bind-to", "none"], 36, 18, False),
        ("pilot5_mpi_4r_18t", "0-71", 4, ["--oversubscribe", "--bind-to", "none"], 72, 36, True),
        ("pilot5_mpi_1r_72t", "0-71", 1, ["--bind-to", "none"], 72, 36, False),
        ("pilot5_mpi_2r_36t", "0-71", 2, ["--map-by", "socket", "--bind-to", "none"], 72, 36, False),
    ]

    ref_chal_sha = None
    ref_bgzf_sha = None
    for label, cpuset, np, mpi_extra, node_cores, cons_cores, check_shards in configs:
        r_dir = results_dir / label
        if r_dir.exists():
            shutil.rmtree(r_dir)
        r_dir.mkdir(parents=True, exist_ok=True)

        chal_out = shm_dir / f"{label}.hal"
        maf_out = shm_dir / f"{label}.maf.gz"
        shard_dir = shm_dir / f"{label}_shards"

        align_cmd = [
            "taskset", "-c", cpuset,
            mpirun, *mpi_extra, "-np", str(np),
            str(rc_root / "bin/rabbit-cactus-mpi"),
            str(shm_dir / f"js_a_{label}"),
            str(seqfile),
            str(chal_out),
            "--maxCores", str(node_cores),
            "--consCores", str(cons_cores),
            "--validate",
            "--logFile", str(r_dir / "align.log"),
        ]
        if check_shards:
            align_cmd.extend(["--shardSubtrees", str(shard_dir)])

        t0 = time.monotonic()
        subprocess.run(
            align_cmd,
            env=env,
            stdout=subprocess.DEVNULL,
            stderr=open(str(r_dir / "align.stderr"), "w"),
            check=True,
        )
        align_s = time.monotonic() - t0

        t1 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                mpirun, *mpi_extra, "-np", str(np),
                str(rc_root / "bin/rabbit-cactus-hal2maf-mpi"),
                str(shm_dir / f"js_m_{label}"),
                str(chal_out),
                str(maf_out),
                "--maxCores", str(node_cores),
                "--refGenome", "galGal6",
                "--noAncestors",
                "--outType", "norm",
                "--chunkSize", "1000000",
                "--batchCount", "3",
                "--logFile", str(r_dir / "maf.log"),
            ],
            env=env,
            check=True,
        )
        maf_s = time.monotonic() - t1
        tot_s = align_s + maf_s

        chk = json.loads(
            subprocess.check_output([sys.executable, str(ref_root / "controls/check-maf.py"), str(maf_out)]).decode()
        )
        chal_sha = sha256_file(chal_out)
        bgzf_sha = sha256_file(maf_out)
        chal_out.unlink()
        maf_out.unlink()

        shard_summary = None
        if check_shards:
            mf = json.loads((shard_dir / "manifest.json").read_text())
            shard_sizes = {}
            for entry in mf["shards"]:
                sf = shard_dir / entry["file"]
                assert sf.is_file() and sf.read_bytes()[:8] == b"CHAL0001"
                shard_sizes[entry["ancestor"]] = sf.stat().st_size
            shard_summary = {"root": mf["root"], "shard_bytes": shard_sizes}
            shutil.rmtree(shard_dir, ignore_errors=True)

        for k in ("blocks", "chicken_reference_bases_in_blocks", "ordered_alignment_record_sha256", "raw_uncompressed_sha256"):
            assert chk[k] == golden["maf_check"][k], (
                f"{label} mismatch on {k}: got {chk[k]} vs stock {golden['maf_check'][k]}"
            )
        if ref_chal_sha is None:
            ref_chal_sha = chal_sha
            ref_bgzf_sha = bgzf_sha
        else:
            assert chal_sha == ref_chal_sha, f"{label} CHAL0001 SHA-256 mismatch!"
            assert bgzf_sha == ref_bgzf_sha, f"{label} BGZF .maf.gz SHA-256 mismatch!"

        sp_tot = round(golden["total_wall_s"] / tot_s, 2)
        sp_aln = round(golden["align_wall_s"] / align_s, 2)
        sp_maf = round(golden["maf_wall_s"] / maf_s, 1)
        print(
            f"  [{label}] align={align_s:.2f}s ({sp_aln}x), maf={maf_s:.3f}s ({sp_maf}x), "
            f"TOTAL={tot_s:.2f}s ({sp_tot}x vs stock 72c {golden['total_wall_s']:.2f}s) | 100% SHA-256 EXACT!",
            flush=True,
        )
        res[label] = {
            "ranks": np,
            "total_cores_budget": node_cores,
            "threads_per_rank_nominal": node_cores // np,
            "align_wall_s": round(align_s, 4),
            "maf_wall_s": round(maf_s, 4),
            "total_wall_s": round(tot_s, 4),
            "speedup_align_vs_stock_72c": sp_aln,
            "speedup_maf_vs_stock_72c": sp_maf,
            "speedup_total_vs_stock_72c": sp_tot,
            "chal_sha256": chal_sha,
            "maf_bgzf_sha256": bgzf_sha,
            "shard_subtrees": shard_summary,
            "maf_check": chk,
        }

    # Compute strong-scaling speedup relative to 1r_18t
    t_1r18 = res["pilot5_mpi_1r_18t"]["total_wall_s"]
    res["strong_scaling_18t_per_rank"] = {
        "1r_18t_s": t_1r18,
        "2r_18t_s": res["pilot5_mpi_2r_18t"]["total_wall_s"],
        "4r_18t_s": res["pilot5_mpi_4r_18t"]["total_wall_s"],
        "speedup_2r_vs_1r": round(t_1r18 / res["pilot5_mpi_2r_18t"]["total_wall_s"], 2),
        "speedup_4r_vs_1r": round(t_1r18 / res["pilot5_mpi_4r_18t"]["total_wall_s"], 2),
    }
    print(
        f"  [Strong Scaling @ 18T/rank] 1R={t_1r18:.2f}s -> "
        f"2R={res['pilot5_mpi_2r_18t']['total_wall_s']:.2f}s ({res['strong_scaling_18t_per_rank']['speedup_2r_vs_1r']}x) -> "
        f"4R={res['pilot5_mpi_4r_18t']['total_wall_s']:.2f}s ({res['strong_scaling_18t_per_rank']['speedup_4r_vs_1r']}x)",
        flush=True,
    )
    return res


def prepare_scale60m_fixture(ref_root: Path, fix_dir: Path):
    """Create 5-bird x 12 Mbp chr1 = 60 Mbp multi-chunk fixture (chunkSize=3 Mbp -> 4 chunks/genome = 16 pairs/align)."""
    seqfile = fix_dir / "scale5_60m.txt"
    cfgfile = fix_dir / "cactus_chunk3m.xml"
    if not seqfile.is_file():
        fix_dir.mkdir(parents=True, exist_ok=True)
        species = ["galGal6", "cotJap2", "melGal5", "ficAlb2", "taeGut2"]
        target_bp = 12_000_000
        import gzip

        for sp in species:
            src_gz = ref_root / "data" / f"{sp}.fa.gz"
            dst_gz = fix_dir / f"{sp}.chr1_12m.fa.gz"
            header = None
            bases = []
            cur_bp = 0
            with gzip.open(str(src_gz), "rt", errors="replace") as fin:
                for line in fin:
                    line = line.rstrip("\r\n")
                    if not line:
                        continue
                    if line.startswith(">"):
                        if header is None:
                            header = line
                        else:
                            break
                    elif header is not None:
                        need = target_bp - cur_bp
                        if need <= 0:
                            break
                        seg = line[:need]
                        bases.append(seg)
                        cur_bp += len(seg)
            seq = "".join(bases)
            with gzip.open(str(dst_gz), "wt") as fout:
                fout.write(header + "\n")
                for i in range(0, len(seq), 60):
                    fout.write(seq[i : i + 60] + "\n")

        tree = "(((galGal6:0.0407994,cotJap2:0.075032):0.00678692,melGal5:0.0460563):0.18512923,(ficAlb2:0.0640719,taeGut2:0.0592747):0.19778008);"
        lines = [tree] + [f"{sp} {fix_dir / (sp + '.chr1_12m.fa.gz')}" for sp in species]
        seqfile.write_text("\n".join(lines) + "\n")

    if not cfgfile.is_file():
        # Extract embedded default config from rc_default_config.h and set chunkSize="3000000" (4 chunks/genome)
        hdr = (Path.home() / "workspace/rabbit-cactus/components/engine/rc_default_config.h").read_text()
        xml = hdr.split('R"RCXML(', 1)[1].split(')RCXML"', 1)[0]
        xml = xml.replace('chunkSize="90000000"', 'chunkSize="3000000"', 1)
        cfgfile.write_text(xml)

    return seqfile, cfgfile


def run_scale60m_strong_scaling(rc_root: Path, ref_root: Path, results_dir: Path, shm_dir: Path, env: dict) -> dict:
    print("=== [Step 4c] Running 60 Mbp Multi-Chunk Avian MPI Strong-Scaling Benchmark (1R -> 2R -> 4R x 18T) ===", flush=True)
    mpirun = "/usr/lib64/openmpi/bin/mpirun"
    fix_dir = Path.home() / "workspace/rabbit-cactus-fixtures/scale5_60m"
    seqfile, cfgfile = prepare_scale60m_fixture(ref_root, fix_dir)
    res = {}

    # 1. Single-node 72c reference
    sn_chal = shm_dir / "s60m_sn72.hal"
    sn_maf = shm_dir / "s60m_sn72.maf.gz"
    t0 = time.monotonic()
    subprocess.run(
        [
            "taskset", "-c", "0-71",
            str(rc_root / "dropin/cactus"),
            str(shm_dir / "js_sn72"),
            str(seqfile),
            str(sn_chal),
            "--configFile", str(cfgfile),
            "--maxCores", "72",
            "--consCores", "36",
            "--validate",
        ],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=True,
    )
    sn_align_s = time.monotonic() - t0
    t1 = time.monotonic()
    subprocess.run(
        [
            "taskset", "-c", "0-71",
            str(rc_root / "dropin/cactus-hal2maf"),
            str(shm_dir / "jsm_sn72"),
            str(sn_chal),
            str(sn_maf),
            "--maxCores", "72",
            "--refGenome", "galGal6",
            "--noAncestors",
            "--outType", "norm",
            "--chunkSize", "1000000",
            "--batchCount", "4",
        ],
        check=True,
    )
    sn_maf_s = time.monotonic() - t1
    ref_chk = json.loads(
        subprocess.check_output([sys.executable, str(ref_root / "controls/check-maf.py"), str(sn_maf)]).decode()
    )
    ref_chal_sha = sha256_file(sn_chal)
    ref_bgzf_sha = sha256_file(sn_maf)
    sn_chal.unlink()
    sn_maf.unlink()
    print(
        f"  [s60m_single_node_72c] align={sn_align_s:.2f}s, maf={sn_maf_s:.3f}s, TOTAL={sn_align_s + sn_maf_s:.2f}s "
        f"(blocks={ref_chk['blocks']}, ref_bp={ref_chk['chicken_reference_bases_in_blocks']})",
        flush=True,
    )
    res["single_node_72c"] = {
        "align_wall_s": round(sn_align_s, 4),
        "maf_wall_s": round(sn_maf_s, 4),
        "total_wall_s": round(sn_align_s + sn_maf_s, 4),
        "chal_sha256": ref_chal_sha,
        "maf_bgzf_sha256": ref_bgzf_sha,
        "maf_check": ref_chk,
    }

    configs = [
        ("s60m_mpi_1r_18t", "0-17", 1, ["--bind-to", "none"], 18, 18),
        ("s60m_mpi_2r_18t", "0-35", 2, ["--bind-to", "none"], 36, 18),
        ("s60m_mpi_4r_18t", "0-71", 4, ["--oversubscribe", "--bind-to", "none"], 72, 36),
        ("s60m_mpi_2r_36t", "0-71", 2, ["--map-by", "socket", "--bind-to", "none"], 72, 36),
    ]

    for label, cpuset, np, mpi_extra, node_cores, cons_cores in configs:
        r_dir = results_dir / label
        r_dir.mkdir(parents=True, exist_ok=True)
        chal_out = shm_dir / f"{label}.hal"
        maf_out = shm_dir / f"{label}.maf.gz"

        t0 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                mpirun, *mpi_extra, "-np", str(np),
                str(rc_root / "bin/rabbit-cactus-mpi"),
                str(shm_dir / f"js_a_{label}"),
                str(seqfile),
                str(chal_out),
                "--configFile", str(cfgfile),
                "--maxCores", str(node_cores),
                "--consCores", str(cons_cores),
                "--validate",
                "--logFile", str(r_dir / "align.log"),
            ],
            env=env,
            stdout=subprocess.DEVNULL,
            stderr=open(str(r_dir / "align.stderr"), "w"),
            check=True,
        )
        align_s = time.monotonic() - t0

        t1 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                mpirun, *mpi_extra, "-np", str(np),
                str(rc_root / "bin/rabbit-cactus-hal2maf-mpi"),
                str(shm_dir / f"js_m_{label}"),
                str(chal_out),
                str(maf_out),
                "--maxCores", str(node_cores),
                "--refGenome", "galGal6",
                "--noAncestors",
                "--outType", "norm",
                "--chunkSize", "1000000",
                "--batchCount", "4",
            ],
            env=env,
            check=True,
        )
        maf_s = time.monotonic() - t1
        tot_s = align_s + maf_s

        chk = json.loads(
            subprocess.check_output([sys.executable, str(ref_root / "controls/check-maf.py"), str(maf_out)]).decode()
        )
        chal_sha = sha256_file(chal_out)
        bgzf_sha = sha256_file(maf_out)
        chal_out.unlink()
        maf_out.unlink()

        assert chal_sha == ref_chal_sha, f"{label} CHAL SHA-256 mismatch!"
        assert bgzf_sha == ref_bgzf_sha, f"{label} BGZF MAF SHA-256 mismatch!"
        assert chk == ref_chk, f"{label} MAF check mismatch!"

        print(
            f"  [{label}] align={align_s:.2f}s, maf={maf_s:.3f}s, TOTAL={tot_s:.2f}s | 100% SHA-256 EXACT!",
            flush=True,
        )
        res[label] = {
            "ranks": np,
            "total_cores_budget": node_cores,
            "align_wall_s": round(align_s, 4),
            "maf_wall_s": round(maf_s, 4),
            "total_wall_s": round(tot_s, 4),
            "chal_sha256": chal_sha,
            "maf_bgzf_sha256": bgzf_sha,
        }

    t1r = res["s60m_mpi_1r_18t"]["total_wall_s"]
    t2r = res["s60m_mpi_2r_18t"]["total_wall_s"]
    t4r = res["s60m_mpi_4r_18t"]["total_wall_s"]
    res["strong_scaling_summary"] = {
        "1r_18t_s": t1r,
        "2r_18t_s": t2r,
        "4r_18t_s": t4r,
        "speedup_2r_vs_1r": round(t1r / t2r, 2),
        "efficiency_2r_pct": round(100.0 * (t1r / t2r) / 2.0, 1),
        "speedup_4r_vs_1r": round(t1r / t4r, 2),
        "efficiency_4r_pct": round(100.0 * (t1r / t4r) / 4.0, 1),
    }
    print(
        f"  [60 Mbp Multi-Chunk Strong Scaling] 1R={t1r:.2f}s -> "
        f"2R={t2r:.2f}s ({res['strong_scaling_summary']['speedup_2r_vs_1r']}x, {res['strong_scaling_summary']['efficiency_2r_pct']}%) -> "
        f"4R={t4r:.2f}s ({res['strong_scaling_summary']['speedup_4r_vs_1r']}x, {res['strong_scaling_summary']['efficiency_4r_pct']}%)",
        flush=True,
    )
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["all", "pilot2", "pilot5", "scale60m"], default="all")
    args = ap.parse_args()

    rc_root = Path.home() / "workspace/rabbit-cactus"
    ref_root = Path.home() / "workspace/cactus-birds-p3-20261126"
    results_dir = rc_root / "results/p3_step4"
    results_dir.mkdir(parents=True, exist_ok=True)
    shm_dir = Path("/dev/shm/rc_p3_step4")
    if shm_dir.exists():
        shutil.rmtree(shm_dir)
    shm_dir.mkdir(parents=True, exist_ok=True)

    env = build_mpi_env()
    summary_path = results_dir / "step4_mpi_summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.is_file() else {}
    try:
        if args.suite in ("all", "pilot2"):
            summary["pilot2_mpi"] = run_pilot2_mpi(rc_root, ref_root, results_dir, shm_dir, env)
            summary_path.write_text(json.dumps(summary, indent=2) + "\n")
        if args.suite in ("all", "pilot5"):
            summary["pilot5_mpi"] = run_pilot5_mpi(rc_root, ref_root, results_dir, shm_dir, env)
            summary_path.write_text(json.dumps(summary, indent=2) + "\n")
        if args.suite in ("all", "scale60m"):
            summary["scale60m_mpi"] = run_scale60m_strong_scaling(rc_root, ref_root, results_dir, shm_dir, env)
            summary_path.write_text(json.dumps(summary, indent=2) + "\n")
        leaked = list(Path("/dev/shm").glob("rc_mpi_*"))
        assert not leaked, f"Leaked /dev/shm directories detected: {leaked}"
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)
    print(f"=== Step 4 MPI suite '{args.suite}' PASSED 100%! Summary at {summary_path} ===", flush=True)


if __name__ == "__main__":
    main()
