#!/usr/bin/env python3
"""
Step 2 (M2b / Stage D1 Drop-In Closure) Verification & Benchmark Suite on p3 (72c Xeon 8373C).
Strictly read-only with respect to ~/workspace/cactus-birds-p3-20261126/.
Stages large ephemeral outputs in /dev/shm/rc_p3_step2 and deletes them immediately after SHA-256 verification.
"""
import argparse
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

GOLDEN_PILOT2_MAF_BASE = {
    "blocks": 6028,
    "chicken_reference_bases_in_blocks": 4000000,
    "ordered_alignment_record_sha256": "96325086d0dd762cf3e78114adeb9f6232e22f3d1ec4b3f5574dd82b906e363b",
}
GOLDEN_PILOT2_RAW_BY_BATCH = {
    2: "5df06dd5dcdd173bfdc0cd157a5d2afa302d4c8bb79c6fb94e0bdc22179a75dc",
    4: "27917fc96bb6cd677449d577b3b849630841ec71cb0bdcec65dfec3305ecca59",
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


def run_fused_hal2maf_and_d1_pilot2(rc_root: Path, ref_root: Path, results_dir: Path, shm_dir: Path) -> dict:
    print("=== [Step 2a] Verifying fused native cactus-hal2maf + full Stage D1 pilot2 closure ===", flush=True)
    res = {}
    step1_chal = rc_root / "results/p3_step1/pilot2_8c/outputs/birds.hal"
    assert step1_chal.is_file(), f"Missing Step 1 pilot2 .chal at {step1_chal}"

    for label, cpuset, cores, batch_cnt in [
        ("fused_hal2maf_8c", "16-23", 8, 2),
        ("fused_hal2maf_72c", "0-71", 72, 4),
    ]:
        out_maf_gz = shm_dir / f"{label}.chicken.maf.gz"
        time_txt = results_dir / f"{label}.time.txt"
        t0 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                "/usr/bin/time", "-v", "-o", str(time_txt),
                str(rc_root / "dropin/cactus-hal2maf"),
                str(shm_dir / f"js_{label}"),
                str(step1_chal),
                str(out_maf_gz),
                "--binariesMode", "local",
                "--batchSystem", "single_machine",
                "--maxCores", str(cores),
                "--refGenome", "galGal6",
                "--noAncestors",
                "--outType", "norm",
                "--chunkSize", "1000000",
                "--batchCount", str(batch_cnt),
            ],
            check=True,
        )
        wall_s = time.monotonic() - t0
        chk_out = subprocess.check_output(
            [sys.executable, str(ref_root / "controls/check-maf.py"), str(out_maf_gz)]
        )
        maf_info = json.loads(chk_out.decode("utf-8"))
        out_maf_gz.unlink()

        expected = {**GOLDEN_PILOT2_MAF_BASE, "raw_uncompressed_sha256": GOLDEN_PILOT2_RAW_BY_BATCH[batch_cnt]}
        for k, exp in expected.items():
            assert maf_info[k] == exp, f"{label} mismatch on {k}: got {maf_info[k]} vs expected {exp}"

        tstats = parse_gnu_time_v(time_txt)
        speedup = round(13.83 / wall_s, 1)
        print(
            f"  [{label}] wall={wall_s:.4f}s ({speedup}x vs stock 13.83s), maxrss={tstats.get('maxrss_kib', 0)/1024:.1f} MiB, "
            f"ordered & raw SHA-256 100% EXACT!",
            flush=True,
        )
        res[label] = {
            "wall_s": round(wall_s, 5),
            "speedup_vs_stock_13_83s": speedup,
            **tstats,
            "maf_check": maf_info,
        }

    # Full Stage D1 end-to-end drop-in test (stock Toil `cactus` + `cactus-hal2maf` with dropin/ FIRST on PATH, ZERO chal2hal!)
    run_dir = results_dir / "pilot2_d1_72c"
    if run_dir.exists():
        shutil.rmtree(run_dir)
    for sub in ("tmp", "work", "coord", "outputs"):
        (run_dir / sub).mkdir(parents=True, exist_ok=True)
    shm_idx = shm_dir / "d1_idx"
    shm_idx.mkdir(parents=True, exist_ok=True)

    d1_script = f"""
set -euo pipefail
source "{ref_root}/software/activate.sh"
export PATH="{rc_root}/dropin:$PATH"
export TMPDIR="{run_dir}/tmp"
export TOIL_SKIP_ONLINE=true
export RABBITLASTZ_SHM_DIR="{shm_idx}"
export LC_ALL=C

taskset -c 0-71 cactus "{run_dir}/js-align" "{ref_root}/pilots/pilot2.txt" "{run_dir}/outputs/birds.hal" \\
  --binariesMode local --batchSystem single_machine --maxCores 72 --maxMemory 32Gi \\
  --workDir "{run_dir}/work" --coordinationDir "{run_dir}/coord" --consCores 24 --validate \\
  --clean always --logFile "{run_dir}/align.log" > "{run_dir}/align.stdout" 2>&1

taskset -c 0-71 cactus-hal2maf "{run_dir}/js-maf" "{run_dir}/outputs/birds.hal" "{run_dir}/outputs/chicken.maf.gz" \\
  --binariesMode local --batchSystem single_machine --maxCores 72 --maxMemory 32Gi \\
  --workDir "{run_dir}/work" --coordinationDir "{run_dir}/coord" \\
  --refGenome galGal6 --noAncestors --outType norm --chunkSize 1000000 --batchCount 4 \\
  --clean always --logFile "{run_dir}/maf.log" > "{run_dir}/maf.stdout" 2>&1

python3 "{ref_root}/controls/check-maf.py" "{run_dir}/outputs/chicken.maf.gz" > "{run_dir}/maf-summary.json"
"""
    t0 = time.monotonic()
    subprocess.run(["bash", "-c", d1_script], check=True)
    d1_wall = time.monotonic() - t0
    d1_maf = json.loads((run_dir / "maf-summary.json").read_text())
    expected_d1 = {**GOLDEN_PILOT2_MAF_BASE, "raw_uncompressed_sha256": GOLDEN_PILOT2_RAW_BY_BATCH[4]}
    for k, exp in expected_d1.items():
        assert d1_maf[k] == exp, f"Stage D1 pilot2 mismatch on {k}: {d1_maf[k]} vs {exp}"
    shutil.rmtree(shm_idx, ignore_errors=True)
    print(f"  [Stage D1 full drop-in pilot2 72c] wall={d1_wall:.2f}s (ZERO HDF5 / ZERO chal2hal), SHA-256 100% EXACT!", flush=True)
    res["stage_d1_pilot2_72c"] = {"wall_s": round(d1_wall, 3), "maf_check": d1_maf}
    return res


def run_red_galgal6_bench(rc_root: Path, ref_root: Path, results_dir: Path, shm_dir: Path) -> dict:
    print("=== [Step 2b] Benchmarking parallel deterministic Red on full 1.07 GB galGal6 genome ===", flush=True)
    gnm_dir = shm_dir / "red_gnm"
    gnm_dir.mkdir(parents=True, exist_ok=True)
    fa_path = gnm_dir / "galGal6.fa"
    gz_src = ref_root / "data/galGal6.fa.gz"
    with gzip.open(str(gz_src), "rb") as fin, fa_path.open("wb") as fout:
        shutil.copyfileobj(fin, fout, length=8 << 20)

    stock_red = ref_root / "software/cactus-bin-v4.0.0/bin/Red"
    my_red = rc_root / "dropin/Red"
    res = {}

    # 1. Stock Red baseline (-cap 99.8 -sketch 1)
    s_msk = shm_dir / "red_stock_msk"
    s_rpt = shm_dir / "red_stock_rpt"
    s_msk.mkdir(exist_ok=True)
    s_rpt.mkdir(exist_ok=True)
    t_stock_file = results_dir / "red_stock.time.txt"
    t0 = time.monotonic()
    subprocess.run(
        [
            "taskset", "-c", "8",
            "/usr/bin/time", "-v", "-o", str(t_stock_file),
            str(stock_red), "-gnm", str(gnm_dir), "-msk", str(s_msk), "-rpt", str(s_rpt), "-cap", "99.8", "-sketch", "1",
        ],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=True,
    )
    stock_wall = time.monotonic() - t0
    h_stock_msk = sha256_file(s_msk / "galGal6.msk")
    h_stock_rpt = sha256_file(s_rpt / "galGal6.rpt")
    shutil.rmtree(s_msk, ignore_errors=True)
    shutil.rmtree(s_rpt, ignore_errors=True)
    res["stock_1c"] = {
        "wall_s": round(stock_wall, 3),
        **parse_gnu_time_v(t_stock_file),
        "msk_sha256": h_stock_msk,
        "rpt_sha256": h_stock_rpt,
    }
    print(f"  [Red stock 1c] wall={stock_wall:.2f}s, msk={h_stock_msk[:16]}, rpt={h_stock_rpt[:16]}", flush=True)

    # 2. rabbit-red at 36t (1 socket) and 72t (2 sockets) matching stock v4.0.0 flags + 94b1d5b6 -mincopy 8
    for label, cpuset, threads in [("rabbit_red_36t", "0-35", 36), ("rabbit_red_72t", "0-71", 72)]:
        m_dir = shm_dir / f"{label}_msk"
        r_dir = shm_dir / f"{label}_rpt"
        m_dir.mkdir(exist_ok=True)
        r_dir.mkdir(exist_ok=True)
        tf = results_dir / f"{label}.time.txt"
        env = dict(os.environ, OMP_NUM_THREADS=str(threads))
        t0 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                "/usr/bin/time", "-v", "-o", str(tf),
                str(my_red), "-gnm", str(gnm_dir), "-msk", str(m_dir), "-rpt", str(r_dir), "-cap", "99.8", "-sketch", "1",
            ],
            env=env,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=True,
        )
        w = time.monotonic() - t0
        hm = sha256_file(m_dir / "galGal6.msk")
        hr = sha256_file(r_dir / "galGal6.rpt")
        shutil.rmtree(m_dir, ignore_errors=True)
        shutil.rmtree(r_dir, ignore_errors=True)
        assert hm == h_stock_msk, f"{label} .msk SHA-256 mismatch vs stock Red!"
        assert hr == h_stock_rpt, f"{label} .rpt SHA-256 mismatch vs stock Red!"
        sp = round(stock_wall / w, 2)
        print(f"  [{label}] wall={w:.2f}s ({sp}x vs stock 1c), 100% SHA-256 EXACT!", flush=True)
        res[label] = {"wall_s": round(w, 3), "speedup_vs_stock_1c": sp, **parse_gnu_time_v(tf)}

    shutil.rmtree(gnm_dir, ignore_errors=True)
    return res


def run_anc6_rss_recheck(rc_root: Path, ref_root: Path, results_dir: Path, shm_dir: Path) -> dict:
    print("=== [Step 2c] Verifying Anc6 72c RSS optimization (mi_collect) & SHA-256 vs golden 94b1d5b6 ===", flush=True)
    golden = json.loads((Path.home() / "workspace/rabbit-cactus-fixtures/anc6_golden_94b1d5b6.json").read_text())
    anc_dir = ref_root / "pilots/ancestor-Anc6"
    work = shm_dir / "anc6_72c_micollect"
    work.mkdir(parents=True, exist_ok=True)

    c2h = work / "Anc6.c2h"
    fa = work / "Anc6.c2h.fa"
    ref = work / "Anc6.ref"
    tf = results_dir / "anc6_72c_micollect.time.txt"
    stderr_log = results_dir / "anc6_72c_micollect.stderr.log"
    t0 = time.monotonic()
    with stderr_log.open("w") as err_f:
        subprocess.run(
            [
                "taskset", "-c", "0-71",
                "/usr/bin/time", "-v", "-o", str(tf),
                str(rc_root / "dropin/cactus_consolidated"),
                "--seqFile", "Anc6.seqfile",
                "--logLevel", "INFO",
                "--alignments", "Anc6_primary.paf",
                "--params", "Anc6.config.xml",
                "--outputFile", str(c2h),
                "--outputHalFastaFile", str(fa),
                "--outputReferenceFile", str(ref),
                "--outgroupEvents", "aquChr2 melUnd1 taeGut2",
                "--referenceEvent", "Anc6",
                "--threads", "72",
            ],
            cwd=str(anc_dir),
            stdout=err_f,
            stderr=subprocess.STDOUT,
            env={**os.environ, "LC_ALL": "C"},
            check=True,
        )
    wall = time.monotonic() - t0
    h_c2h = sha256_file(c2h)
    h_fa = sha256_file(fa)
    h_ref = sha256_file(ref)
    shutil.rmtree(work, ignore_errors=True)

    assert h_c2h == golden["hashes"]["Anc6.c2h"]["sha256"], "Anc6.c2h mismatch!"
    assert h_fa == golden["hashes"]["Anc6.c2h.fa"]["sha256"], "Anc6.c2h.fa mismatch!"
    assert h_ref == golden["hashes"]["Anc6.ref"]["sha256"], "Anc6.ref mismatch!"
    ts = parse_gnu_time_v(tf)
    rss_gib = ts.get("maxrss_kib", 0) / (1024 * 1024)
    sp = round(golden["wall_s"] / wall, 2)
    print(
        f"  [Anc6 72c + mi_collect] wall={wall:.2f}s ({sp}x vs stock 94b1d5b6 {golden['wall_s']:.2f}s), "
        f"maxrss={rss_gib:.2f} GiB (prev 75.22 GiB), SHA-256 100% EXACT!",
        flush=True,
    )
    return {"wall_s": round(wall, 3), "speedup_vs_94b1d5b6_24c": sp, "maxrss_gib": round(rss_gib, 2), **ts}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["all", "hal2maf", "red", "anc6"], default="all")
    args = ap.parse_args()

    rc_root = Path.home() / "workspace/rabbit-cactus"
    ref_root = Path.home() / "workspace/cactus-birds-p3-20261126"
    results_dir = rc_root / "results/p3_step2"
    results_dir.mkdir(parents=True, exist_ok=True)
    shm_dir = Path("/dev/shm/rc_p3_step2")
    if shm_dir.exists():
        shutil.rmtree(shm_dir)
    shm_dir.mkdir(parents=True, exist_ok=True)

    summary_path = results_dir / "step2_summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.is_file() else {}
    try:
        if args.suite in ("all", "hal2maf"):
            summary["hal2maf_and_d1"] = run_fused_hal2maf_and_d1_pilot2(rc_root, ref_root, results_dir, shm_dir)
            summary_path.write_text(json.dumps(summary, indent=2) + "\n")
        if args.suite in ("all", "red"):
            summary["red_galgal6"] = run_red_galgal6_bench(rc_root, ref_root, results_dir, shm_dir)
            summary_path.write_text(json.dumps(summary, indent=2) + "\n")
        if args.suite in ("all", "anc6"):
            summary["anc6_72c_micollect"] = run_anc6_rss_recheck(rc_root, ref_root, results_dir, shm_dir)
            summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)
    print(f"=== Step 2 p3 suite '{args.suite}' PASSED 100%! Summary saved to {summary_path} ===", flush=True)


if __name__ == "__main__":
    main()
