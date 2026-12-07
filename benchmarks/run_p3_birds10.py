#!/usr/bin/env python3
"""
10-Bird Whole-Genome (11.19 Gbp, 10 assemblies, 9 ancestors) End-to-End Benchmark on p3.

Apples-to-apples comparison against stock Progressive Cactus v4.0.0 on p3 (`cpuset=0-71`, 72 physical cores):
  - Stock v4.0.0 baseline (from p3:~/workspace/cactus-birds-p3-20261126/report.md):
      * Stage 1 (FASTA -> HAL): 61,958.94 s (17.21 h)
      * Stage 2 (HAL -> MAF)  :    348.72 s
      * Total Wall Time       : 62,307.66 s (17.31 h)
      * Total CPU Core-Seconds: 2,916,159.14 core-s (avg 46.80 cores)
      * Chicken ref bases     : 1,065,365,425 bp (galGal6)
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

STOCK_BASELINE = {
    "version": "Progressive Cactus v4.0.0",
    "cpuset": "0-71 (72 physical cores)",
    "align_wall_s": 61958.94,
    "maf_wall_s": 348.72,
    "total_wall_s": 62307.66,
    "total_cpu_core_s": 2916159.14,
    "avg_cores": 46.80,
    "optimized_toil_v4_total_wall_s": 50932.34,
    "chicken_reference_bases_in_blocks": 1065365425,
    "stock_maf_blocks_v400": 2324828,
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            b = f.read(8 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def parse_gnu_time_v(path: Path) -> dict:
    out = {}
    if not path.is_file():
        return out
    mapping = {
        "User time (seconds)": "user_s",
        "System time (seconds)": "sys_s",
        "Maximum resident set size (kbytes)": "maxrss_kib",
    }
    for line in path.read_text(errors="replace").splitlines():
        k, _, v = line.strip().partition(":")
        if k in mapping:
            out[mapping[k]] = float(v.strip())
    if "user_s" in out and "sys_s" in out:
        out["cpu_core_s"] = round(out["user_s"] + out["sys_s"], 2)
    if "maxrss_kib" in out:
        out["maxrss_gib"] = round(out["maxrss_kib"] / (1024.0 * 1024.0), 2)
    return out


def main():
    rc_root = Path.home() / "workspace/rabbit-cactus"
    ref_root = Path.home() / "workspace/cactus-birds-p3-20261126"
    seqfile = ref_root / "data/birds10.txt"

    out_root = rc_root / "results/p3_birds10"
    work_dir = out_root / "work"
    outputs_dir = out_root / "outputs"
    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    outputs_dir.mkdir(parents=True, exist_ok=True)

    chal_out = outputs_dir / "birds10.hal"
    maf_out = outputs_dir / "chicken.maf.gz"
    if chal_out.exists():
        chal_out.unlink()
    if maf_out.exists():
        maf_out.unlink()

    align_log = out_root / "01_align.log"
    maf_log = out_root / "02_maf.log"
    t_align_file = out_root / "01_align.time.txt"
    t_maf_file = out_root / "02_maf.time.txt"
    for f in (align_log, maf_log, t_align_file, t_maf_file):
        if f.exists():
            f.unlink()

    print("=== [10-Bird Whole-Genome Benchmark (11.19 Gbp)] Starting on p3 (cpuset=0-71, 72 physical cores) ===", flush=True)
    print(f"    Input seqfile : {seqfile}", flush=True)
    print(f"    Work staging  : {work_dir} (+ /dev/shm per-wave seed index cache)", flush=True)
    print(f"    Outputs       : {chal_out} & {maf_out}", flush=True)

    env = os.environ.copy()
    env["LC_ALL"] = "C"

    # Stage 1: FASTA -> CHAL0001 (with --validate)
    t0 = time.monotonic()
    subprocess.run(
        [
            "taskset", "-c", "0-71",
            "/usr/bin/time", "-v", "-o", str(t_align_file),
            str(rc_root / "bin/rabbit-cactus"),
            str(work_dir / "js-align"),
            str(seqfile),
            str(chal_out),
            "--workDir", str(work_dir),
            "--maxCores", "72",
            "--consCores", "72",
            "--validate",
            "--logFile", str(align_log),
        ],
        env=env,
        check=True,
    )
    align_wall_s = time.monotonic() - t0
    align_time = parse_gnu_time_v(t_align_file)
    chal_bytes = chal_out.stat().st_size
    print(
        f"=== [Stage 1 DONE] FASTA -> CHAL0001 finished in {align_wall_s:.2f}s ({align_wall_s/3600.0:.3f}h) | "
        f"Speedup vs stock 61958.94s = {61958.94 / align_wall_s:.2f}x | "
        f"Peak RSS = {align_time.get('maxrss_gib', 0):.2f} GiB | CHAL size = {chal_bytes / (1024**3):.3f} GiB ===",
        flush=True,
    )

    # Stage 2: CHAL0001 -> Normalized & Sorted BGZF MAF (matching exact stock flags)
    t1 = time.monotonic()
    subprocess.run(
        [
            "taskset", "-c", "0-71",
            "/usr/bin/time", "-v", "-o", str(t_maf_file),
            str(rc_root / "bin/rabbit-cactus-hal2maf"),
            str(work_dir / "js-maf"),
            str(chal_out),
            str(maf_out),
            "--maxCores", "72",
            "--refGenome", "galGal6",
            "--noAncestors",
            "--outType", "norm",
            "--chunkSize", "1000000",
            "--batchCount", "12",
            "--logFile", str(maf_log),
        ],
        env=env,
        check=True,
    )
    maf_wall_s = time.monotonic() - t1
    maf_time = parse_gnu_time_v(t_maf_file)
    total_wall_s = align_wall_s + maf_wall_s
    maf_bytes = maf_out.stat().st_size

    print(
        f"=== [Stage 2 DONE] CHAL -> BGZF MAF finished in {maf_wall_s:.2f}s | "
        f"Speedup vs stock 348.72s = {348.72 / maf_wall_s:.2f}x | "
        f"Peak RSS = {maf_time.get('maxrss_gib', 0):.2f} GiB | MAF.gz size = {maf_bytes / (1024**3):.3f} GiB ===",
        flush=True,
    )

    # Clean work_dir staging if any empty subdir remained
    shutil.rmtree(work_dir, ignore_errors=True)

    # Stage 3: Independent Verification (halStats + controls/check-maf.py)
    print("=== [Stage 3] Running halStats & controls/check-maf.py verification on full chicken.maf.gz... ===", flush=True)
    hal_tree = subprocess.check_output([str(rc_root / "dropin/halStats"), "--tree", str(chal_out)]).decode().strip()
    hal_genomes = subprocess.check_output([str(rc_root / "dropin/halStats"), "--genomes", str(chal_out)]).decode().split()
    maf_check = json.loads(
        subprocess.check_output([sys.executable, str(ref_root / "controls/check-maf.py"), str(maf_out)]).decode()
    )
    chal_sha256 = sha256_file(chal_out)
    maf_gz_sha256 = sha256_file(maf_out)

    assert maf_check["chicken_reference_bases_in_blocks"] == STOCK_BASELINE["chicken_reference_bases_in_blocks"], (
        f"Chicken reference base count mismatch: got {maf_check['chicken_reference_bases_in_blocks']} "
        f"vs expected {STOCK_BASELINE['chicken_reference_bases_in_blocks']}"
    )

    total_cpu_s = round(align_time.get("cpu_core_s", 0.0) + maf_time.get("cpu_core_s", 0.0), 2)
    summary = {
        "stock_v4_baseline": STOCK_BASELINE,
        "rabbit_cactus_72c": {
            "align_wall_s": round(align_wall_s, 2),
            "maf_wall_s": round(maf_wall_s, 2),
            "total_wall_s": round(total_wall_s, 2),
            "total_wall_hours": round(total_wall_s / 3600.0, 3),
            "speedup_align_vs_stock_v4": round(STOCK_BASELINE["align_wall_s"] / align_wall_s, 2),
            "speedup_maf_vs_stock_v4": round(STOCK_BASELINE["maf_wall_s"] / maf_wall_s, 2),
            "speedup_total_vs_stock_v4": round(STOCK_BASELINE["total_wall_s"] / total_wall_s, 2),
            "speedup_total_vs_opt_toil_v4": round(STOCK_BASELINE["optimized_toil_v4_total_wall_s"] / total_wall_s, 2),
            "total_cpu_core_s": total_cpu_s,
            "cpu_core_s_reduction_factor": round(STOCK_BASELINE["total_cpu_core_s"] / max(total_cpu_s, 1.0), 2),
            "avg_cores": round(total_cpu_s / total_wall_s, 2),
            "peak_rss_gib": max(align_time.get("maxrss_gib", 0.0), maf_time.get("maxrss_gib", 0.0)),
            "align_gnu_time": align_time,
            "maf_gnu_time": maf_time,
            "chal_bytes": chal_bytes,
            "chal_gib": round(chal_bytes / (1024.0 ** 3), 3),
            "chal_sha256": chal_sha256,
            "maf_gz_bytes": maf_bytes,
            "maf_gz_gib": round(maf_bytes / (1024.0 ** 3), 3),
            "maf_gz_sha256": maf_gz_sha256,
            "hal_tree": hal_tree,
            "hal_genomes": hal_genomes,
            "maf_check": maf_check,
        },
    }
    summary_path = out_root / "birds10_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"=== [ALL DONE] 10-Bird Whole Genome completed in {total_wall_s:.2f}s ({total_wall_s/3600.0:.2f}h) "
        f"=> {summary['rabbit_cactus_72c']['speedup_total_vs_stock_v4']}x faster than stock Cactus v4.0.0 (62307.66s / 17.31h)! ===",
        flush=True,
    )
    print(f"    Summary saved to {summary_path}", flush=True)


if __name__ == "__main__":
    main()
