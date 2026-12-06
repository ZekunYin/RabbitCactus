#!/usr/bin/env python3
"""
Step 3 (M3a / Stage D2) Native C++20 Progressive Engine Benchmark & Verification on p3.
Suites:
  1. `pilot2` : 2-species 4 Mbp real avian (`galGal6 x melGal5`) vs golden stock SHA-256.
  2. `pilot5` : 5-species 4-ancestor 15 Mbp real avian progressive phylogeny (`chr1:0..3,000,000` `.fa.gz`
                of `galGal6, cotJap2, melGal5, ficAlb2, taeGut2` with exact 10-bird induced branch lengths),
                verified 100% SHA-256 exact against unmodified upstream Cactus 94b1d5b6!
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


def prepare_pilot5_fixture(ref_root: Path, fix_dir: Path) -> Path:
    """Create reusable 5-bird x 3 Mbp chr1 .fa.gz fixture in ~/workspace/rabbit-cactus-fixtures/pilot5_birds/."""
    seqfile = fix_dir / "pilot5_birds.txt"
    if seqfile.is_file():
        return seqfile

    fix_dir.mkdir(parents=True, exist_ok=True)
    species = ["galGal6", "cotJap2", "melGal5", "ficAlb2", "taeGut2"]
    target_bp = 3_000_000

    for sp in species:
        src_gz = ref_root / "data" / f"{sp}.fa.gz"
        dst_gz = fix_dir / f"{sp}.chr1_3m.fa.gz"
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

    # Induced subtree of the 10-bird phylogeny across Galliformes + Passeriformes (4 ancestors: Anc0, Anc1, Anc2, Anc3)
    tree = "(((galGal6:0.0407994,cotJap2:0.075032):0.00678692,melGal5:0.0460563):0.18512923,(ficAlb2:0.0640719,taeGut2:0.0592747):0.19778008);"
    lines = [tree] + [f"{sp} {fix_dir / (sp + '.chr1_3m.fa.gz')}" for sp in species]
    seqfile.write_text("\n".join(lines) + "\n")
    return seqfile


def run_pilot2_native(rc_root: Path, ref_root: Path, results_dir: Path, shm_dir: Path) -> dict:
    print("=== [Step 3a] Running Stage D2 Native C++20 `cactus` + `cactus-hal2maf` on pilot2 (4 Mbp) ===", flush=True)
    res = {}
    stock_total_s = 73.68

    for label, cpuset, cores, cons_cores, batch_cnt in [
        ("pilot2_m3a_8c", "16-23", 8, 8, 2),
        ("pilot2_m3a_72c", "0-71", 72, 36, 4),
    ]:
        run_dir = results_dir / label
        if run_dir.exists():
            shutil.rmtree(run_dir)
        run_dir.mkdir(parents=True, exist_ok=True)

        chal_out = shm_dir / f"{label}.birds.hal"
        maf_out = shm_dir / f"{label}.chicken.maf.gz"
        t_align = run_dir / "align.time.txt"
        t_maf = run_dir / "maf.time.txt"

        t0 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                "/usr/bin/time", "-v", "-o", str(t_align),
                str(rc_root / "dropin/cactus"),
                str(shm_dir / f"js_a_{label}"),
                str(ref_root / "pilots/pilot2.txt"),
                str(chal_out),
                "--maxCores", str(cores),
                "--consCores", str(cons_cores),
                "--validate",
                "--logFile", str(run_dir / "align.log"),
            ],
            stdout=subprocess.DEVNULL,
            stderr=open(str(run_dir / "align.stderr"), "w"),
            check=True,
        )
        align_wall = time.monotonic() - t0

        t1 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                "/usr/bin/time", "-v", "-o", str(t_maf),
                str(rc_root / "dropin/cactus-hal2maf"),
                str(shm_dir / f"js_m_{label}"),
                str(chal_out),
                str(maf_out),
                "--maxCores", str(cores),
                "--refGenome", "galGal6",
                "--noAncestors",
                "--outType", "norm",
                "--chunkSize", "1000000",
                "--batchCount", str(batch_cnt),
                "--logFile", str(run_dir / "maf.log"),
            ],
            check=True,
        )
        maf_wall = time.monotonic() - t1
        total_wall = align_wall + maf_wall

        chk = json.loads(
            subprocess.check_output([sys.executable, str(ref_root / "controls/check-maf.py"), str(maf_out)]).decode()
        )
        chal_sha = sha256_file(chal_out)
        chal_bytes = chal_out.stat().st_size
        chal_out.unlink()
        maf_out.unlink()

        expected = {**GOLDEN_PILOT2_MAF_BASE, "raw_uncompressed_sha256": GOLDEN_PILOT2_RAW_BY_BATCH[batch_cnt]}
        for k, exp in expected.items():
            assert chk[k] == exp, f"{label} mismatch on {k}: got {chk[k]} vs expected {exp}"

        sp_align = round(59.85 / align_wall, 2)
        sp_maf = round(13.83 / maf_wall, 1)
        sp_total = round(stock_total_s / total_wall, 2)
        print(
            f"  [{label}] align={align_wall:.3f}s ({sp_align}x vs 59.85s), "
            f"maf={maf_wall:.3f}s ({sp_maf}x vs 13.83s), "
            f"TOTAL={total_wall:.3f}s ({sp_total}x vs stock 73.68s) | 100% SHA-256 EXACT!",
            flush=True,
        )
        res[label] = {
            "align_wall_s": round(align_wall, 4),
            "maf_wall_s": round(maf_wall, 4),
            "total_wall_s": round(total_wall, 4),
            "speedup_align_vs_59_85s": sp_align,
            "speedup_maf_vs_13_83s": sp_maf,
            "speedup_total_vs_73_68s": sp_total,
            "chal_bytes": chal_bytes,
            "chal_sha256": chal_sha,
            "align_time": parse_gnu_time_v(t_align),
            "maf_time": parse_gnu_time_v(t_maf),
            "maf_check": chk,
        }

    assert res["pilot2_m3a_8c"]["chal_sha256"] == res["pilot2_m3a_72c"]["chal_sha256"]
    return res


def run_pilot5_birds(rc_root: Path, ref_root: Path, results_dir: Path, shm_dir: Path) -> dict:
    print("=== [Step 3b] Running 5-Bird 4-Ancestor Progressive Benchmark (15 Mbp chr1 .fa.gz) ===", flush=True)
    fix_dir = Path.home() / "workspace/rabbit-cactus-fixtures/pilot5_birds"
    seqfile = prepare_pilot5_fixture(ref_root, fix_dir)
    golden_json = fix_dir / "golden_94b1d5b6_72c.json"
    res = {}

    if not golden_json.is_file():
        print("  [pilot5 stock 94b1d5b6 72c] Running one-time upstream Toil Cactus baseline...", flush=True)
        s_dir = shm_dir / "stock_pilot5"
        for sub in ("tmp", "work", "coord", "bin_override"):
            (s_dir / sub).mkdir(parents=True, exist_ok=True)
        # Symlink unmodified upstream cactus_consolidated_94b1d5b6 as cactus_consolidated so PR #2089 determinism applies!
        os.symlink(
            str(Path.home() / "workspace/rabbit-cactus-fixtures/bin/cactus_consolidated_94b1d5b6"),
            str(s_dir / "bin_override/cactus_consolidated"),
        )
        stock_hal = s_dir / "birds5.hal"
        stock_maf = s_dir / "birds5.maf.gz"
        stock_script = f"""
set -euo pipefail
source "{ref_root}/software/activate.sh"
export PATH="{s_dir}/bin_override:$PATH"
export TMPDIR="{s_dir}/tmp"
export TOIL_SKIP_ONLINE=true
export LC_ALL=C

t0=$(python3 -c 'import time; print(time.monotonic())')
taskset -c 0-71 cactus "{s_dir}/js-align" "{seqfile}" "{stock_hal}" \\
  --binariesMode local --batchSystem single_machine --maxCores 72 --maxMemory 64Gi \\
  --workDir "{s_dir}/work" --coordinationDir "{s_dir}/coord" --consCores 24 --validate \\
  --clean always > "{s_dir}/align.out" 2>&1
t1=$(python3 -c 'import time; print(time.monotonic())')
taskset -c 0-71 cactus-hal2maf "{s_dir}/js-maf" "{stock_hal}" "{stock_maf}" \\
  --binariesMode local --batchSystem single_machine --maxCores 72 --maxMemory 64Gi \\
  --workDir "{s_dir}/work" --coordinationDir "{s_dir}/coord" \\
  --refGenome galGal6 --noAncestors --outType norm --chunkSize 1000000 --batchCount 3 \\
  --clean always > "{s_dir}/maf.out" 2>&1
t2=$(python3 -c 'import time; print(time.monotonic())')
python3 -c "import json; print(json.dumps({{'align_s': round($t1 - $t0, 4), 'maf_s': round($t2 - $t1, 4)}}))" > "{s_dir}/times.json"
python3 "{ref_root}/controls/check-maf.py" "{stock_maf}" > "{s_dir}/maf_chk.json"
"""
        subprocess.run(["bash", "-c", stock_script], check=True)
        times = json.loads((s_dir / "times.json").read_text())
        mchk = json.loads((s_dir / "maf_chk.json").read_text())
        shutil.rmtree(s_dir, ignore_errors=True)
        golden_data = {
            "align_wall_s": times["align_s"],
            "maf_wall_s": times["maf_s"],
            "total_wall_s": round(times["align_s"] + times["maf_s"], 4),
            "maf_check": mchk,
        }
        golden_json.write_text(json.dumps(golden_data, indent=2) + "\n")

    golden = json.loads(golden_json.read_text())
    print(
        f"  [pilot5 stock 94b1d5b6 72c] align={golden['align_wall_s']:.2f}s, "
        f"maf={golden['maf_wall_s']:.2f}s, TOTAL={golden['total_wall_s']:.2f}s "
        f"(blocks={golden['maf_check']['blocks']})",
        flush=True,
    )
    res["stock_94b1d5b6_72c"] = golden

    for label, cpuset, cores, cons_cores in [
        ("pilot5_m3a_8c", "16-23", 8, 8),
        ("pilot5_m3a_72c", "0-71", 72, 36),
    ]:
        r_dir = results_dir / label
        r_dir.mkdir(parents=True, exist_ok=True)
        chal_out = shm_dir / f"{label}.hal"
        maf_out = shm_dir / f"{label}.maf.gz"

        t0 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                str(rc_root / "dropin/cactus"),
                str(shm_dir / f"js_a_{label}"),
                str(seqfile),
                str(chal_out),
                "--maxCores", str(cores),
                "--consCores", str(cons_cores),
                "--validate",
                "--logFile", str(r_dir / "align.log"),
            ],
            stdout=subprocess.DEVNULL,
            stderr=open(str(r_dir / "align.stderr"), "w"),
            check=True,
        )
        align_s = time.monotonic() - t0

        t1 = time.monotonic()
        subprocess.run(
            [
                "taskset", "-c", cpuset,
                str(rc_root / "dropin/cactus-hal2maf"),
                str(shm_dir / f"js_m_{label}"),
                str(chal_out),
                str(maf_out),
                "--maxCores", str(cores),
                "--refGenome", "galGal6",
                "--noAncestors",
                "--outType", "norm",
                "--chunkSize", "1000000",
                "--batchCount", "3",
                "--logFile", str(r_dir / "maf.log"),
            ],
            check=True,
        )
        maf_s = time.monotonic() - t1
        tot_s = align_s + maf_s

        chk = json.loads(
            subprocess.check_output([sys.executable, str(ref_root / "controls/check-maf.py"), str(maf_out)]).decode()
        )
        chal_sha = sha256_file(chal_out)
        chal_out.unlink()
        maf_out.unlink()

        for k in ("blocks", "chicken_reference_bases_in_blocks", "ordered_alignment_record_sha256", "raw_uncompressed_sha256"):
            assert chk[k] == golden["maf_check"][k], (
                f"{label} mismatch on {k}: got {chk[k]} vs stock {golden['maf_check'][k]}"
            )

        sp_tot = round(golden["total_wall_s"] / tot_s, 2)
        sp_aln = round(golden["align_wall_s"] / align_s, 2)
        sp_maf = round(golden["maf_wall_s"] / maf_s, 1)
        print(
            f"  [{label}] align={align_s:.2f}s ({sp_aln}x), maf={maf_s:.3f}s ({sp_maf}x), "
            f"TOTAL={tot_s:.2f}s ({sp_tot}x vs stock 72c {golden['total_wall_s']:.2f}s) | 100% SHA-256 EXACT!",
            flush=True,
        )
        res[label] = {
            "align_wall_s": round(align_s, 4),
            "maf_wall_s": round(maf_s, 4),
            "total_wall_s": round(tot_s, 4),
            "speedup_align_vs_stock_72c": sp_aln,
            "speedup_maf_vs_stock_72c": sp_maf,
            "speedup_total_vs_stock_72c": sp_tot,
            "chal_sha256": chal_sha,
            "maf_check": chk,
        }

    assert res["pilot5_m3a_8c"]["chal_sha256"] == res["pilot5_m3a_72c"]["chal_sha256"], (
        "pilot5 8c vs 72c CHAL0001 SHA-256 mismatch!"
    )
    print("  [pilot5 thread invariance] 8c == 72c CHAL0001 SHA-256 100% IDENTICAL!", flush=True)
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--suite", choices=["all", "pilot2", "pilot5"], default="all")
    args = ap.parse_args()

    rc_root = Path.home() / "workspace/rabbit-cactus"
    ref_root = Path.home() / "workspace/cactus-birds-p3-20261126"
    results_dir = rc_root / "results/p3_step3"
    results_dir.mkdir(parents=True, exist_ok=True)
    shm_dir = Path("/dev/shm/rc_p3_step3")
    if shm_dir.exists():
        shutil.rmtree(shm_dir)
    shm_dir.mkdir(parents=True, exist_ok=True)

    summary_path = results_dir / "step3_summary.json"
    summary = json.loads(summary_path.read_text()) if summary_path.is_file() else {}
    try:
        if args.suite in ("all", "pilot2"):
            summary["pilot2_native"] = run_pilot2_native(rc_root, ref_root, results_dir, shm_dir)
            summary_path.write_text(json.dumps(summary, indent=2) + "\n")
        if args.suite in ("all", "pilot5"):
            summary["pilot5_birds"] = run_pilot5_birds(rc_root, ref_root, results_dir, shm_dir)
            summary_path.write_text(json.dumps(summary, indent=2) + "\n")
    finally:
        shutil.rmtree(shm_dir, ignore_errors=True)
    print(f"=== Step 3 suite '{args.suite}' PASSED 100%! Summary at {summary_path} ===", flush=True)


if __name__ == "__main__":
    main()
