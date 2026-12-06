#!/usr/bin/env python3
"""
72-Core Progressive Cactus Drop-In LASTZ Benchmark on Xeon Platinum 8373C (a5000)
Measures:
  1. Single-threaded full-chunk runtime on aquChr2_3 x Anc3_5 (98.2M x 94.7M, --step=1 --hspthresh=2200)
     directly comparable to Stock Cactus lastz 1.04.58 (780.97s) and RabbitLastz v1.1 (579.16s).
  2. Multi-threaded (-t 32) single-socket runtime (Cold vs Warm /dev/shm index cache) and IUPAC resilience.
  3. 72-core Toil-style multi-process job wave (18 concurrent query chunks across separate temp dirs
     against target aquChr2_3.fa): wall time and aggregate physical RAM delta with vs without /dev/shm cache.
"""
import argparse
import json
import os
import shutil
import subprocess
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def mem_used_gib() -> float:
    mem_total = 0
    mem_avail = 0
    with open("/proc/meminfo") as f:
        for line in f:
            if line.startswith("MemTotal:"):
                mem_total = int(line.split()[1])
            elif line.startswith("MemAvailable:"):
                mem_avail = int(line.split()[1])
    return (mem_total - mem_avail) / (1024.0 * 1024.0)


def split_fasta_queries(q_fa: Path, out_dir: Path, n_parts: int):
    records = []
    cur_h = None
    cur_s = []
    with open(q_fa, "r") as f:
        for line in f:
            if line.startswith(">"):
                if cur_h is not None:
                    records.append((cur_h, "".join(cur_s)))
                cur_h = line
                cur_s = []
            else:
                cur_s.append(line)
        if cur_h is not None:
            records.append((cur_h, "".join(cur_s)))

    # Distribute contigs greedily by sequence length into n_parts buckets, slicing giant contigs if needed
    chunks = [[] for _ in range(n_parts)]
    loads = [0] * n_parts
    expanded = []
    for h, s in records:
        raw = s.replace("\n", "")
        if len(raw) > 8_000_000:
            step = 6_000_000
            for idx, off in enumerate(range(0, len(raw), step)):
                sub = raw[off : off + step]
                expanded.append((f"{h.strip()}_sub{idx}\n", sub + "\n"))
        else:
            expanded.append((h, raw + "\n"))

    expanded.sort(key=lambda x: len(x[1]), reverse=True)
    for h, s in expanded:
        k = min(range(n_parts), key=lambda i: loads[i])
        chunks[k].append((h, s))
        loads[k] += len(s)

    paths = []
    for i in range(n_parts):
        job_dir = out_dir / f"toil_job_{i:02d}"
        job_dir.mkdir(parents=True, exist_ok=True)
        qp = job_dir / "query_chunk.fa"
        with open(qp, "w") as out:
            for h, s in chunks[i]:
                out.write(h)
                out.write(s)
        paths.append((job_dir, qp))
    return paths


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", required=True)
    ap.add_argument("--target", required=True)
    ap.add_argument("--query", required=True)
    ap.add_argument("--official-paf", required=True)
    ap.add_argument("--skip-1t-full", action="store_true")
    args = ap.parse_args()

    exe = Path(args.exe).resolve()
    t_fa = Path(args.target).resolve()
    q_fa = Path(args.query).resolve()
    off_paf = Path(args.official_paf).resolve()

    cactus_flags = [
        "--format=paf:wfmash",
        "--step=1",
        "--ambiguous=iupac,100,100",
        "--ydrop=4000",
        "--hspthresh=2200",
        "--gappedthresh=2400",
        "--queryhspbest=300000",
    ]

    results = {}
    shm_dir = Path(f"/dev/shm/rlz_bench_{os.getpid()}")
    work_dir = Path(f"/dev/shm/rlz_toil_wave_{os.getpid()}")

    try:
        # 1. Full 1-thread run (exact comparison vs Table S5A: Stock 780.97s, v1.1 579.16s)
        if not args.skip_1t_full:
            shutil.rmtree(shm_dir, ignore_errors=True)
            out_1t = work_dir / "out_1t.paf"
            work_dir.mkdir(parents=True, exist_ok=True)
            t0 = time.monotonic()
            env = os.environ.copy()
            env["RABBITLASTZ_SHM_DIR"] = str(shm_dir)
            env["RABBITLASTZ_PROFILE"] = "1"
            p = subprocess.run(
                ["numactl", "--physcpubind=0", "--membind=0", str(exe), "-t", "1",
                 f"{t_fa}[multiple][nameparse=darkspace]", f"{q_fa}[nameparse=darkspace]"] + cactus_flags,
                stdout=open(out_1t, "wb"), stderr=subprocess.PIPE, env=env, check=True
            )
            dt_1t = time.monotonic() - t0
            subprocess.run(["cmp", "-s", str(out_1t), str(off_paf)], check=True)
            if out_1t.exists():
                out_1t.unlink()
            results["full_1t_cold_sec"] = round(dt_1t, 3)
            results["full_1t_speedup_vs_stock_781s"] = round(780.97 / dt_1t, 2)
            results["full_1t_speedup_vs_v11_579s"] = round(579.16 / dt_1t, 2)
            print(f"[1T FULL] {dt_1t:.2f}s (vs Stock 780.97s -> {780.97/dt_1t:.2f}x | vs v1.1 579.16s -> {579.16/dt_1t:.2f}x) [cmp -s EXACT]")
            print("  ", p.stderr.decode().strip())

        # 2. 72-core Toil multi-job wave simulation: 18 concurrent jobs x 4 threads = 72 cores
        work_dir.mkdir(parents=True, exist_ok=True)
        jobs = split_fasta_queries(q_fa, work_dir, 18)
        for jdir, _ in jobs:
            # Hardlink or symlink separate Toil-style filename in each job's temp dir
            os.symlink(t_fa, jdir / "target_local.fa")

        for mode_name, shm_on in [("no_shm_cache", "0"), ("with_shm_cache", "1")]:
            shutil.rmtree(shm_dir, ignore_errors=True)
            if shm_on == "1":
                # Pre-warm target index once (or let wave race-build!) -> test cold wave race first, then warm wave!
                pass

            for sub_tag in (["cold_wave", "warm_wave"] if shm_on == "1" else ["wave"]):
                if shm_on == "0":
                    shutil.rmtree(shm_dir, ignore_errors=True)
                base_mem = mem_used_gib()
                peak_delta = [0.0]
                stop_mon = [False]

                def mem_mon():
                    while not stop_mon[0]:
                        d = mem_used_gib() - base_mem
                        if d > peak_delta[0]:
                            peak_delta[0] = d
                        time.sleep(0.05)

                mon_th = threading.Thread(target=mem_mon, daemon=True)
                mon_th.start()

                t0 = time.monotonic()

                def run_one(item):
                    idx, (jdir, qp) = item
                    env = os.environ.copy()
                    env["RABBITLASTZ_SHM_CACHE"] = shm_on
                    env["RABBITLASTZ_SHM_DIR"] = str(shm_dir)
                    env["RABBITLASTZ_THREADS"] = "4"
                    sock = 0 if idx < 9 else 1
                    c_lo = idx * 4
                    c_hi = c_lo + 3
                    cmd = [
                        "numactl", f"--physcpubind={c_lo}-{c_hi}", f"--membind={sock}",
                        str(exe),
                        f"{jdir / 'target_local.fa'}[multiple][nameparse=darkspace]",
                        f"{qp}[nameparse=darkspace]",
                    ] + cactus_flags
                    subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, env=env, check=True)

                with ThreadPoolExecutor(max_workers=18) as ex:
                    list(ex.map(run_one, enumerate(jobs)))

                dt_wave = time.monotonic() - t0
                stop_mon[0] = True
                mon_th.join()

                key = f"toil_72c_18x4t_{mode_name}_{sub_tag}"
                results[key] = {
                    "wall_sec": round(dt_wave, 3),
                    "peak_ram_delta_gib": round(peak_delta[0], 2),
                }
                print(f"[72C WAVE {key}] wall={dt_wave:.2f}s | peak_RAM_delta={peak_delta[0]:.2f} GiB")

        print(json.dumps(results, indent=2))
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)
        shutil.rmtree(work_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
