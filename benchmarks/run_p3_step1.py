#!/usr/bin/env python3
"""
Step 1 Calibration Benchmark Suite for RabbitCactus on p3 (72C Xeon Platinum 8373C).
Strictly read-only with respect to ~/workspace/cactus-birds-p3-20261126/.
Writes summary artifacts to ~/workspace/rabbit-cactus/results/p3_step1/ and
stages all temporary large files in /dev/shm/rc_p3_step1/ (cleaned up automatically).
"""

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


GOLDEN_PILOT2_MAF = {
    "blocks": 6028,
    "chicken_reference_bases_in_blocks": 4000000,
    "ordered_alignment_record_sha256": "96325086d0dd762cf3e78114adeb9f6232e22f3d1ec4b3f5574dd82b906e363b",
    "raw_uncompressed_sha256": "5df06dd5dcdd173bfdc0cd157a5d2afa302d4c8bb79c6fb94e0bdc22179a75dc",
}

GOLDEN_LASTZ_CHUNKS = {
    "aquChr2_Anc3": {
        "cpu": 8,
        "stock_wall_s": 810.758244,
        "hybrid_wall_s": 579.337445,
        "paf_rows": 20342,
        "paf_sha256": "6f08a74b5af7f2622337fbbc43a4e216adc7d6f1c82967257bb962e7b87080b1",
    },
    "ficAlb2_geoFor1": {
        "cpu": 9,
        "stock_wall_s": 267.490886,
        "hybrid_wall_s": 219.307853,
        "paf_rows": 3336,
        "paf_sha256": "9031c65f03049a17a04628d605229126221dc7d8d88c9b3cbf27d2f78d7464db",
    },
    "galGal6_cotJap2": {
        "cpu": 10,
        "stock_wall_s": 306.214367,
        "hybrid_wall_s": 247.612901,
        "paf_rows": 23295,
        "paf_sha256": "52feda275c9e6664b699e13de5b9d0244092a98ffa6a59670aefbb2853b6007f",
    },
    "geoFor1_taeGut2": {
        "cpu": 11,
        "stock_wall_s": 192.096584,
        "hybrid_wall_s": 156.789511,
        "paf_rows": 3385,
        "paf_sha256": "09a81ebdcdfebde6a07e5a247e0e9526fb7230ceec34ea0415ea48ae45083e26",
    },
    "melGal5_galGal6": {
        "cpu": 12,
        "stock_wall_s": 540.596515,
        "hybrid_wall_s": 413.276971,
        "paf_rows": 4451,
        "paf_sha256": "d8c45138069b312cdd67eebd8f776500b1489a9d28be53a86885bf49ea99490a",
    },
}

GOLDEN_ANC6 = {
    "stock_24c_wall_s": 1467.89,
    "stock_48c_wall_s": 1368.89,
    "stock_24c_rss_kib": 50223012,
    "Anc6.c2h": (3768370134, "4b14b5385b5ff54d756d491471c07f6055c69047046ddf9ea96b7144db9b0150"),
    "Anc6.c2h.fa": (4978415346, "c618fa9d2ad643673fb60ee1fe3f862f30c5342384571294a1d0a06f09516403"),
    "Anc6.ref": (1161120947, "777b3ed860053d83e085ba4e8c547d7632defeefbfa96aee2435d4fd09a260ce"),
}


def sha256_and_lines(path: Path, count_lines: bool = False):
    h = hashlib.sha256()
    lines = 0
    last = b""
    size = 0
    with path.open("rb") as f:
        while True:
            chunk = f.read(4 << 20)
            if not chunk:
                break
            size += len(chunk)
            h.update(chunk)
            if count_lines:
                lines += chunk.count(b"\n")
                last = chunk[-1:]
    if count_lines and last and last != b"\n":
        lines += 1
    return size, h.hexdigest(), lines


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
    return out


def parse_consolidated_stages(stderr_text: str) -> list:
    """Extract cumulative and delta timestamps from cactus_consolidated INFO logs."""
    # Example log format: [2026-12-07T02:10:05+0800] [info] ... or elapsed seconds in brackets
    stages = []
    # Match ISO or epoch/float timestamps or standard sonLib st_logInfo lines
    # Let's check for standard cactus_consolidated milestone messages:
    milestones = [
        "Loaded the parameters files",
        "Set up the cactus disk",
        "Established the first Flower in the hierarchy",
        "Converted alignment coordinates",
        "Stripped any unique IDs",
        "Ran cactus caf",
        "Ran extended flowers ready for bar",
        "Ran cactus bar",
        "Ran cactus make reference bottom up coordinates",
        "Ran cactus make reference top down coordinates",
        "Ran cactus make reference",
        "Ran cactus to hal stage",
        "Dumped sequences for hal file",
        "Dumped reference sequences",
        "Cactus consolidated is done!",
    ]
    # sonLib st_logInfo prints: [YYYY-MM-DDTHH:MM:SS...] or seconds since start in message "(X seconds)"
    sec_re = re.compile(r"([0-9]+(?:\.[0-9]+)?)\s*seconds")
    for line in stderr_text.splitlines():
        for m in milestones:
            if m in line:
                # Special disambiguation: "Ran cactus make reference" is a prefix of bottom up / top down
                if m == "Ran cactus make reference" and ("bottom up" in line or "top down" in line):
                    continue
                m_sec = sec_re.search(line)
                sec_val = float(m_sec.group(1)) if m_sec else None
                stages.append({"milestone": m, "reported_s": sec_val, "raw": line.strip()})
                break
    return stages


def run_pilot2(rc_root: Path, ref_root: Path, results_dir: Path, shm_dir: Path) -> dict:
    print("=== [Step 1a] Running pilot2 end-to-end drop-in verification ===", flush=True)
    summary = {}
    for label, cpuset, cores, cons_cores, batch_cnt, batch_cores in [
        ("pilot2_8c", "16-23", 8, 4, 2, 4),
        ("pilot2_72c", "0-71", 72, 24, 4, 18),
    ]:
        run_dir = results_dir / label
        if run_dir.exists():
            shutil.rmtree(run_dir)
        for sub in ("tmp", "work", "coord", "outputs", "01-alignment", "02-maf"):
            (run_dir / sub).mkdir(parents=True, exist_ok=True)
        shm_idx = shm_dir / f"lastz_idx_{label}"
        if shm_idx.exists():
            shutil.rmtree(shm_idx)
        shm_idx.mkdir(parents=True, exist_ok=True)

        align_script = f"""
set -euo pipefail
source "{ref_root}/software/activate.sh"
export PATH="{rc_root}/dropin:$PATH"
export TMPDIR="{run_dir}/tmp"
export TOIL_SKIP_ONLINE=true
export RABBITLASTZ_SHM_DIR="{shm_idx}"
export LC_ALL=C

taskset -c {cpuset} /usr/bin/time -v -o "{run_dir}/01-alignment/time.txt" \\
  cactus "{run_dir}/js-align" "{ref_root}/pilots/pilot2.txt" "{run_dir}/outputs/birds.hal" \\
  --binariesMode local --batchSystem single_machine --maxCores {cores} --maxMemory 32Gi \\
  --workDir "{run_dir}/work" --coordinationDir "{run_dir}/coord" --consCores {cons_cores} --validate \\
  --stats --clean never --realTimeLogging true --logFile "{run_dir}/01-alignment/cactus.log" \\
  > "{run_dir}/01-alignment/run.log" 2>&1

halStats "{run_dir}/outputs/birds.hal" > "{run_dir}/halStats.txt"
"""
        t_a0 = time.monotonic()
        subprocess.run(["bash", "-c", align_script], check=True)
        align_wall = time.monotonic() - t_a0

        # Direct native CHAL -> raw MAF export timing (M1 rabbit-hal2maf)
        raw_maf = shm_dir / f"raw_{label}.maf"
        t_r0 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                str(rc_root / "bin/rabbit-hal2maf"),
                str(run_dir / "outputs/birds.hal"),
                str(raw_maf),
                "--refGenome", "galGal6",
                "--noAncestors",
                "--maxBlockLen", "10000",
                "--threads", str(cores),
            ],
            check=True,
        )
        raw_maf_wall = time.monotonic() - t_r0
        if raw_maf.exists():
            raw_maf.unlink()

        # Lossless chal2hal -> cactus-hal2maf --outType norm verification (pre-M2b native taffy norm)
        stock_bin = ref_root / "software/cactus-bin-v4.0.0/bin"
        hdf5_hal = shm_dir / f"birds_{label}.hdf5.hal"
        t_c0 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                str(rc_root / "bin/chal2hal"),
                str(run_dir / "outputs/birds.hal"),
                str(hdf5_hal),
                "--stockHalAppend", str(stock_bin / "halAppendCactusSubtree"),
                "--stockHalSetMetadata", str(stock_bin / "halSetMetadata"),
                "--tempDir", str(shm_dir),
                "--threads", str(cores),
            ],
            check=True,
            env={**os.environ, "LD_LIBRARY_PATH": f"{ref_root}/software/cactus-bin-v4.0.0/lib"},
        )
        chal2hal_wall = time.monotonic() - t_c0

        maf_full = f"""
set -euo pipefail
source "{ref_root}/software/activate.sh"
export TMPDIR="{run_dir}/tmp"
export TOIL_SKIP_ONLINE=true
export LC_ALL=C

taskset -c {cpuset} /usr/bin/time -v -o "{run_dir}/02-maf/time.txt" \\
  cactus-hal2maf "{run_dir}/js-maf" "{hdf5_hal}" "{run_dir}/outputs/chicken.maf.gz" \\
  --binariesMode local --batchSystem single_machine --maxCores {cores} --maxMemory 32Gi \\
  --workDir "{run_dir}/work" --coordinationDir "{run_dir}/coord" \\
  --refGenome galGal6 --noAncestors --outType norm --chunkSize 1000000 \\
  --batchCount {batch_cnt} --batchCores {batch_cores} \\
  --stats --clean never --realTimeLogging true --logFile "{run_dir}/02-maf/cactus.log" \\
  > "{run_dir}/02-maf/run.log" 2>&1

python3 "{ref_root}/controls/check-maf.py" "{run_dir}/outputs/chicken.maf.gz" > "{run_dir}/maf-summary.json"
"""
        t_m0 = time.monotonic()
        subprocess.run(["bash", "-c", maf_full], check=True)
        maf_wall = time.monotonic() - t_m0
        if hdf5_hal.exists():
            hdf5_hal.unlink()

        hal_path = run_dir / "outputs/birds.hal"
        magic = hal_path.read_bytes()[:8].decode("ascii", errors="replace")
        hal_bytes = hal_path.stat().st_size
        maf_json = json.loads((run_dir / "maf-summary.json").read_text())

        # Clean up bulky Toil jobstores & temp dirs
        for sub in ("js-align", "js-maf", "work", "coord", "tmp"):
            p = run_dir / sub
            if p.exists():
                shutil.rmtree(p)
        if shm_idx.exists():
            shutil.rmtree(shm_idx)

        exact_records = (
            maf_json["blocks"] == GOLDEN_PILOT2_MAF["blocks"]
            and maf_json["chicken_reference_bases_in_blocks"] == GOLDEN_PILOT2_MAF["chicken_reference_bases_in_blocks"]
            and maf_json["ordered_alignment_record_sha256"] == GOLDEN_PILOT2_MAF["ordered_alignment_record_sha256"]
        )
        exact_raw = maf_json["raw_uncompressed_sha256"] == GOLDEN_PILOT2_MAF["raw_uncompressed_sha256"]
        if not exact_records:
            raise RuntimeError(f"{label} MAF verification FAILED: {maf_json}")

        rec = {
            "align_wall_s": round(align_wall, 3),
            "native_raw_hal2maf_wall_s": round(raw_maf_wall, 3),
            "chal2hal_wall_s": round(chal2hal_wall, 3),
            "stock_norm_maf_wall_s": round(maf_wall, 3),
            "total_with_chal2hal_wall_s": round(align_wall + chal2hal_wall + maf_wall, 3),
            "align_time": parse_gnu_time_v(run_dir / "01-alignment/time.txt"),
            "maf_time": parse_gnu_time_v(run_dir / "02-maf/time.txt"),
            "hal_magic": magic,
            "hal_bytes": hal_bytes,
            "exact_ordered_records_sha256": exact_records,
            "exact_raw_uncompressed_sha256": exact_raw,
            "maf_summary": maf_json,
        }
        summary[label] = rec
        print(
            f"  [{label}] align={align_wall:.2f}s, native_hal2maf={raw_maf_wall:.3f}s, "
            f"chal2hal={chal2hal_wall:.2f}s, norm_maf={maf_wall:.2f}s | "
            f"magic={magic} ({hal_bytes} B), exact_records={exact_records}, exact_raw={exact_raw}",
            flush=True,
        )
    return summary


def run_lastz_chunks(rc_root: Path, ref_root: Path, results_dir: Path, shm_dir: Path) -> dict:
    print("=== [Step 1b] Running 5 real 10-bird lastz chunks on p3 ===", flush=True)
    exe = rc_root / "bin/rabbitlastz"
    chunks_root = ref_root / "pilots/full-chunks"
    work_shm = shm_dir / "lastz"
    if work_shm.exists():
        shutil.rmtree(work_shm)
    work_shm.mkdir(parents=True, exist_ok=True)

    # 1. Exact 1-core cold replay on CPUS=(8,9,10,11,12) concurrently, matching select-lastz.py
    def run_one_1c(case_name: str):
        meta = GOLDEN_LASTZ_CHUNKS[case_name]
        cpu = meta["cpu"]
        case_dir = chunks_root / case_name
        info = json.loads((case_dir / "invocation.json").read_text())
        argv = [str(exe)] + info["argv"][1:]
        out_dir = work_shm / f"1c_{case_name}"
        out_dir.mkdir(parents=True, exist_ok=True)
        paf_path = out_dir / "output.paf"
        time_path = out_dir / "time.txt"
        err_path = out_dir / "stderr.txt"
        env = {
            **os.environ,
            "LC_ALL": "C",
            "RABBITLASTZ_SHM_CACHE": "0",
            "RABBITLASTZ_THREADS": "1",
        }
        t0 = time.monotonic()
        with paf_path.open("wb") as out_f, err_path.open("wb") as err_f:
            proc = subprocess.run(
                ["taskset", "-c", str(cpu), "/usr/bin/time", "-v", "-o", str(time_path)] + argv,
                cwd=str(case_dir),
                stdout=out_f,
                stderr=err_f,
                env=env,
            )
        wall_s = time.monotonic() - t0
        if proc.returncode != 0:
            raise RuntimeError(f"1c lastz failed on {case_name}: rc={proc.returncode}, err={err_path.read_text()}")
        paf_bytes, paf_sha, paf_rows = sha256_and_lines(paf_path, count_lines=True)
        t_stats = parse_gnu_time_v(time_path)
        if paf_path.exists():
            paf_path.unlink()
        exact = (paf_sha == meta["paf_sha256"]) and (paf_rows == meta["paf_rows"])
        if not exact:
            raise RuntimeError(
                f"PAF SHA256 mismatch on 1c {case_name}: got {paf_sha} ({paf_rows} rows), "
                f"expected {meta['paf_sha256']} ({meta['paf_rows']} rows)"
            )
        return case_name, {
            "cpu": cpu,
            "wall_s": round(wall_s, 3),
            "stock_wall_s": round(meta["stock_wall_s"], 3),
            "hybrid_wall_s": round(meta["hybrid_wall_s"], 3),
            "speedup_vs_stock": round(meta["stock_wall_s"] / wall_s, 3),
            "speedup_vs_hybrid": round(meta["hybrid_wall_s"] / wall_s, 3),
            "paf_rows": paf_rows,
            "paf_bytes": paf_bytes,
            "paf_sha256": paf_sha,
            "exact_match": exact,
            **t_stats,
        }

    with ThreadPoolExecutor(max_workers=5) as pool:
        futs = [pool.submit(run_one_1c, c) for c in GOLDEN_LASTZ_CHUNKS]
        res_1c = dict(f.result() for f in futs)

    sum_rc_1c = sum(v["wall_s"] for v in res_1c.values())
    sum_stock = sum(v["stock_wall_s"] for v in res_1c.values())
    sum_hybrid = sum(v["hybrid_wall_s"] for v in res_1c.values())
    for c, v in res_1c.items():
        print(
            f"  [1c {c}] wall={v['wall_s']:.2f}s vs stock={v['stock_wall_s']:.2f}s ({v['speedup_vs_stock']:.2f}x) "
            f"& hybrid={v['hybrid_wall_s']:.2f}s ({v['speedup_vs_hybrid']:.2f}x) | rows={v['paf_rows']} EXACT",
            flush=True,
        )
    print(
        f"  [1c SUM] rabbitlastz={sum_rc_1c:.2f}s vs stock={sum_stock:.2f}s ({sum_stock/sum_rc_1c:.2f}x) "
        f"& hybrid={sum_hybrid:.2f}s ({sum_hybrid/sum_rc_1c:.2f}x)",
        flush=True,
    )

    # 2. Multi-threaded (36t Socket-0, cold + warm shm index) across all 5 chunks sequentially
    shm_cache_dir = work_shm / "shm_idx"
    shm_cache_dir.mkdir(parents=True, exist_ok=True)
    res_36t = {}
    for case_name, meta in GOLDEN_LASTZ_CHUNKS.items():
        case_dir = chunks_root / case_name
        info = json.loads((case_dir / "invocation.json").read_text())
        argv = [str(exe), "--threads=36"] + info["argv"][1:]
        mode_times = {}
        for mode in ("cold", "warm"):
            paf_path = work_shm / f"36t_{case_name}_{mode}.paf"
            time_path = work_shm / f"36t_{case_name}_{mode}.time"
            env = {
                **os.environ,
                "LC_ALL": "C",
                "RABBITLASTZ_SHM_CACHE": "1",
                "RABBITLASTZ_SHM_DIR": str(shm_cache_dir),
            }
            t0 = time.monotonic()
            with paf_path.open("wb") as out_f:
                proc = subprocess.run(
                    ["taskset", "-c", "0-35", "/usr/bin/time", "-v", "-o", str(time_path)] + argv,
                    cwd=str(case_dir),
                    stdout=out_f,
                    stderr=subprocess.DEVNULL,
                    env=env,
                )
            wall_s = time.monotonic() - t0
            if proc.returncode != 0:
                raise RuntimeError(f"36t {mode} lastz failed on {case_name}")
            _, paf_sha, paf_rows = sha256_and_lines(paf_path, count_lines=True)
            if paf_path.exists():
                paf_path.unlink()
            if paf_sha != meta["paf_sha256"] or paf_rows != meta["paf_rows"]:
                raise RuntimeError(f"36t {mode} PAF SHA256 mismatch on {case_name}: {paf_sha}")
            mode_times[mode] = {
                "wall_s": round(wall_s, 3),
                "speedup_vs_1c_stock": round(meta["stock_wall_s"] / wall_s, 2),
                **parse_gnu_time_v(time_path),
            }
        res_36t[case_name] = mode_times
        print(
            f"  [36t {case_name}] cold={mode_times['cold']['wall_s']:.2f}s "
            f"({mode_times['cold']['speedup_vs_1c_stock']:.1f}x vs 1c stock), "
            f"warm={mode_times['warm']['wall_s']:.2f}s "
            f"({mode_times['warm']['speedup_vs_1c_stock']:.1f}x vs 1c stock) | EXACT",
            flush=True,
        )

    shutil.rmtree(work_shm, ignore_errors=True)
    return {
        "1c_pinned": res_1c,
        "1c_sum": {
            "rabbitlastz_s": round(sum_rc_1c, 3),
            "stock_s": round(sum_stock, 3),
            "hybrid_s": round(sum_hybrid, 3),
            "speedup_vs_stock": round(sum_stock / sum_rc_1c, 3),
            "speedup_vs_hybrid": round(sum_hybrid / sum_rc_1c, 3),
        },
        "36t_socket0": res_36t,
    }


def run_anc6_one(exe: Path, label: str, cpuset: str, threads: int, anc_dir: Path, results_dir: Path, shm_dir: Path) -> dict:
    out_shm = shm_dir / f"anc6_{label}"
    if out_shm.exists():
        shutil.rmtree(out_shm)
    out_shm.mkdir(parents=True, exist_ok=True)

    log_dir = results_dir / f"anc6_{label}"
    log_dir.mkdir(parents=True, exist_ok=True)
    time_path = log_dir / "time.txt"
    stderr_path = log_dir / "stderr.log"

    argv = [
        "taskset", "-c", cpuset,
        "/usr/bin/time", "-v", "-o", str(time_path),
        str(exe),
        "--seqFile", "Anc6.seqfile",
        "--logLevel", "INFO",
        "--alignments", "Anc6_primary.paf",
        "--params", "Anc6.config.xml",
        "--outputFile", str(out_shm / "Anc6.c2h"),
        "--outputHalFastaFile", str(out_shm / "Anc6.c2h.fa"),
        "--outputReferenceFile", str(out_shm / "Anc6.ref"),
        "--outgroupEvents", "aquChr2 melUnd1 taeGut2",
        "--referenceEvent", "Anc6",
        "--threads", str(threads),
    ]
    t0 = time.monotonic()
    with stderr_path.open("w") as err_f:
        proc = subprocess.run(
            argv,
            cwd=str(anc_dir),
            stdout=err_f,
            stderr=subprocess.STDOUT,
            env={**os.environ, "LC_ALL": "C"},
        )
    wall_s = time.monotonic() - t0
    if proc.returncode != 0:
        shutil.rmtree(out_shm, ignore_errors=True)
        raise RuntimeError(f"Anc6 {label} failed with rc={proc.returncode}; see {stderr_path}")

    hashes = {}
    for fname in ("Anc6.c2h", "Anc6.c2h.fa", "Anc6.ref"):
        sz, sha, _ = sha256_and_lines(out_shm / fname, count_lines=False)
        hashes[fname] = {"bytes": sz, "sha256": sha}
    # Clean up ~9.9 GB /dev/shm outputs immediately!
    shutil.rmtree(out_shm, ignore_errors=True)

    t_stats = parse_gnu_time_v(time_path)
    stages = parse_consolidated_stages(stderr_path.read_text(errors="replace"))
    return {
        "binary": str(exe),
        "threads": threads,
        "cpuset": cpuset,
        "wall_s": round(wall_s, 3),
        "speedup_vs_v400_24c": round(GOLDEN_ANC6["stock_24c_wall_s"] / wall_s, 3),
        "speedup_vs_v400_48c": round(GOLDEN_ANC6["stock_48c_wall_s"] / wall_s, 3),
        **t_stats,
        "hashes": hashes,
        "stages": stages,
    }


def run_anc6(rc_root: Path, ref_root: Path, results_dir: Path, shm_dir: Path) -> dict:
    print("=== [Step 1c] Running full-genome Anc6 (9,686,521 flowers) on p3 ===", flush=True)
    exe = rc_root / "bin/rabbit-consolidated"
    anc_dir = ref_root / "pilots/ancestor-Anc6"
    fixtures_dir = rc_root.parent / "rabbit-cactus-fixtures"
    golden_94b_json = fixtures_dir / "anc6_golden_94b1d5b6.json"
    summary = {}

    for label, cpuset, threads in [
        ("24c", "0-11,36-47", 24),
        ("72c", "0-71", 72),
    ]:
        rec = run_anc6_one(exe, label, cpuset, threads, anc_dir, results_dir, shm_dir)
        summary[label] = rec
        print(
            f"  [Anc6 {label}] wall={rec['wall_s']:.2f}s (vs v4.0.0 24c 1467.89s -> {rec['speedup_vs_v400_24c']:.2f}x), "
            f"maxrss={rec.get('maxrss_kib', 0)/1048576:.2f} GiB",
            flush=True,
        )
        for st in rec["stages"]:
            print(f"    stage: {st['raw']}", flush=True)

    # Verify thread-count invariance (24c == 72c bit-for-bit!)
    for fname in ("Anc6.c2h", "Anc6.c2h.fa", "Anc6.ref"):
        if summary["24c"]["hashes"][fname] != summary["72c"]["hashes"][fname]:
            raise RuntimeError(
                f"Anc6 thread-count invariance FAILED on {fname}: "
                f"24c={summary['24c']['hashes'][fname]} vs 72c={summary['72c']['hashes'][fname]}"
            )
    summary["thread_invariance_24c_eq_72c"] = True
    print("  [Anc6] Thread-count invariance (24c == 72c) VERIFIED 100% SHA-256 exact on c2h, fa, ref!", flush=True)

    # Verify 100% SHA-256 identity against clean unmodified upstream cactus_consolidated_94b1d5b6
    if golden_94b_json.is_file():
        g94 = json.loads(golden_94b_json.read_text())
    else:
        stock_94b_exe = fixtures_dir / "bin/cactus_consolidated_94b1d5b6"
        print("  [Anc6] Generating golden_94b1d5b6 baseline (24c) once for permanent SHA-256 verification...", flush=True)
        g94 = run_anc6_one(stock_94b_exe, "stock_94b1d5b6_24c", "0-11,36-47", 24, anc_dir, results_dir, shm_dir)
        golden_94b_json.write_text(json.dumps(g94, indent=2) + "\n")
        print(f"  [Anc6 stock_94b1d5b6_24c] wall={g94['wall_s']:.2f}s saved to {golden_94b_json}", flush=True)

    summary["stock_94b1d5b6_24c"] = g94
    for lbl in ("24c", "72c"):
        summary[lbl]["speedup_vs_94b1d5b6_24c"] = round(g94["wall_s"] / summary[lbl]["wall_s"], 3)
        exact_all = True
        for fname in ("Anc6.c2h", "Anc6.c2h.fa", "Anc6.ref"):
            m = (summary[lbl]["hashes"][fname] == g94["hashes"][fname])
            summary[lbl]["hashes"][fname]["exact_vs_94b1d5b6"] = m
            if not m:
                exact_all = False
        if not exact_all:
            raise RuntimeError(f"Anc6 {lbl} SHA-256 mismatch vs golden_94b1d5b6! {json.dumps(summary[lbl]['hashes'], indent=2)}")
    print("  [Anc6] 100% SHA-256 identity vs unmodified upstream 94b1d5b6 VERIFIED on c2h, fa, ref!", flush=True)
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["pilot2", "lastz", "anc6", "all"], default="all")
    ap.add_argument("--rc-root", type=Path, default=Path.home() / "workspace/rabbit-cactus")
    ap.add_argument("--ref-root", type=Path, default=Path.home() / "workspace/cactus-birds-p3-20261126")
    ap.add_argument("--shm-dir", type=Path, default=Path("/dev/shm/rc_p3_step1"))
    args = ap.parse_args()

    rc_root = args.rc_root.resolve()
    ref_root = args.ref_root.resolve()
    results_dir = rc_root / "results/p3_step1"
    results_dir.mkdir(parents=True, exist_ok=True)
    shm_dir = args.shm_dir
    shm_dir.mkdir(parents=True, exist_ok=True)

    out_json = results_dir / "step1_summary.json"
    full_data = json.loads(out_json.read_text()) if out_json.is_file() else {}

    try:
        if args.suite in ("pilot2", "all"):
            full_data["pilot2"] = run_pilot2(rc_root, ref_root, results_dir, shm_dir)
            out_json.write_text(json.dumps(full_data, indent=2) + "\n")
        if args.suite in ("lastz", "all"):
            full_data["lastz_chunks"] = run_lastz_chunks(rc_root, ref_root, results_dir, shm_dir)
            out_json.write_text(json.dumps(full_data, indent=2) + "\n")
        if args.suite in ("anc6", "all"):
            full_data["anc6"] = run_anc6(rc_root, ref_root, results_dir, shm_dir)
            out_json.write_text(json.dumps(full_data, indent=2) + "\n")
    finally:
        if shm_dir.exists():
            shutil.rmtree(shm_dir, ignore_errors=True)

    print(f"=== Step 1 suite '{args.suite}' completed successfully! Summary at {out_json} ===", flush=True)


if __name__ == "__main__":
    main()
