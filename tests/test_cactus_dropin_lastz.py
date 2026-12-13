#!/usr/bin/env python3
"""
Progressive Cactus Drop-In LASTZ Regression & Equivalence Suite (Mode 1A: 100% Bit-Exact)
Tests:
  1. IUPAC ambiguity codes (R,Y,S,W,K,M,B,D,H,V,X) under Cactus [multiple] + --ambiguous=iupac,100,100
     across -t 1, 2, 8, 32 and RABBITLASTZ_THREADS env var vs scalar upstream reference.
  2. Low-threshold Cactus --step=1 --hspthresh=2200 --ydrop=4000 exactness (leftward Kogge-Stone + VNNI).
  3. /dev/shm content-hashed shared target index cache hit across distinct Toil-style temp directories
     and concurrent multi-process execution.
"""
import hashlib
import os
import random
import shutil
import struct
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DROPIN_LASTZ = ROOT / "dropin" / "lastz"
SCALAR_LASTZ = ROOT / "components" / "lastz" / "rabbitlastz_scalar_ref"


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def ensure_scalar_ref():
    if SCALAR_LASTZ.exists():
        return SCALAR_LASTZ
    tmp_dir = Path(tempfile.mkdtemp(prefix="rlz_scalar_build_"))
    try:
        src_dir = tmp_dir / "components" / "lastz"
        shutil.copytree(ROOT / "include", tmp_dir / "include")
        shutil.copytree(ROOT / "components" / "lastz", src_dir)
        subprocess.run(
            ["make", "-C", str(src_dir), "clean"],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
        )
        cc = os.environ.get("CC", "gcc")
        subprocess.run(
            ["make", "-C", str(src_dir), f"CC={cc}", "ISA=scalar", "ENABLE_CUDA=0", "-j8", "rabbitlastz"],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL
        )
        shutil.copy2(src_dir / "rabbitlastz", SCALAR_LASTZ)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)
    return SCALAR_LASTZ


def gen_synthetic_cactus_pair(work: Path):
    rng = random.Random(20261206)
    bases = "ACGTacgt"
    iupac = "RYSWKMBDHVryswkmbdhvNnXx"

    # Build >= 1.2 Mbp multi-contig target so both CSR mode and /dev/shm cache (>= 1 Mbp) trigger!
    t_contigs = []
    anc = [rng.choice("ACGT") for _ in range(320_000)]
    for cid in range(4):
        seq = anc[:]
        # Inject realistic divergence, indels, soft-masking, and scattered IUPAC/X bases
        for p in range(0, len(seq), 17):
            r = rng.random()
            if r < 0.14:
                seq[p] = rng.choice("ACGT")
            elif r < 0.28:
                seq[p] = seq[p].lower()
        for p in range(500 + cid * 37, len(seq), 19_997):
            seq[p] = iupac[(p + cid) % len(iupac)]
        t_contigs.append((f"tgt_scaf_{cid} extra_darkspace_meta", "".join(seq)))

    q_contigs = []
    for qid in range(6):
        ln = 110_000 if qid < 3 else 18_000
        start = (qid * 45_000) % (320_000 - ln)
        seq = anc[start : start + ln]
        for p in range(0, len(seq), 13):
            if rng.random() < 0.18:
                seq[p] = rng.choice(bases)
        for p in range(333, len(seq), 15_000):
            seq[p] = iupac[(p + qid) % len(iupac)]
        if qid % 2 == 1:
            comp = str.maketrans("ACGTacgt", "TGCAtgca")
            seq = list("".join(seq).translate(comp)[::-1])
        q_contigs.append((f"qry_ctg_{qid} darkspace_ignore", "".join(seq)))

    t_fa = work / "target.fa"
    q_fa = work / "query.fa"
    with open(t_fa, "w") as f:
        for name, s in t_contigs:
            f.write(f">{name}\n{s}\n")
    with open(q_fa, "w") as f:
        for name, s in q_contigs:
            f.write(f">{name}\n{s}\n")
    return t_fa, q_fa


def run_cmd(exe, t_fa, q_fa, extra_args, env_overrides=None):
    env = os.environ.copy()
    if env_overrides:
        env.update(env_overrides)
    cmd = [
        str(exe),
        f"{t_fa}[multiple][nameparse=darkspace]",
        f"{q_fa}[nameparse=darkspace]",
        "--format=paf:wfmash",
        "--ambiguous=iupac,100,100",
        "--queryhspbest=300000",
    ] + extra_args
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env, check=True)
    return res.stdout, res.stderr.decode("utf-8", errors="replace")


def main():
    assert DROPIN_LASTZ.exists(), f"Missing {DROPIN_LASTZ}"
    scalar_exe = ensure_scalar_ref()

    work = Path(tempfile.mkdtemp(prefix="rlz_cactus_test_"))
    shm_dir = Path(f"/dev/shm/rlz_test_shm_{os.getpid()}")
    try:
        t_fa, q_fa = gen_synthetic_cactus_pair(work)
        tiers = [
            ["--step=1", "--ydrop=4000", "--hspthresh=2200", "--gappedthresh=2400"],
            ["--step=2", "--ydrop=3000", "--notransition"],
            ["--step=3", "--ydrop=3500", "--hspthresh=2600", "--gappedthresh=2800"],
        ]

        print("=== Running Cactus Drop-In Bit-Exactness & /dev/shm Cache Suite ===")
        for idx, flags in enumerate(tiers):
            ref_out, _ = run_cmd(scalar_exe, t_fa, q_fa, flags, {"RABBITLASTZ_SHM_CACHE": "0"})
            ref_hash = sha256_bytes(ref_out)
            assert len(ref_out) > 0, "Expected non-empty PAF alignments"

            # 1. Check -t 1, 2, 8, 16 and env-driven RABBITLASTZ_THREADS
            for th in [1, 2, 8, 16]:
                out, err = run_cmd(
                    DROPIN_LASTZ, t_fa, q_fa, flags + [f"-t{th}"],
                    {"RABBITLASTZ_SHM_DIR": str(shm_dir), "RABBITLASTZ_PROFILE": "1"}
                )
                assert sha256_bytes(out) == ref_hash, f"Tier {idx} -t{th} mismatch vs scalar!"

            # 2. Verify Toil-style copied temp directory hits /dev/shm cache (flags bit 0x40)
            toil_dir = work / f"toil_job_{idx}"
            toil_dir.mkdir(exist_ok=True)
            t_copy = toil_dir / "copied_target_chunk.fa"
            shutil.copy2(t_fa, t_copy)
            out_env, err_env = run_cmd(
                DROPIN_LASTZ, t_copy, q_fa, flags,
                {
                    "RABBITLASTZ_SHM_DIR": str(shm_dir),
                    "RABBITLASTZ_THREADS": "8",
                    "RABBITLASTZ_PROFILE": "1",
                }
            )
            assert sha256_bytes(out_env) == ref_hash, f"Tier {idx} env-threads + shm mismatch!"
            assert "flags=0x7f" in err_env or "flags=0x5f" in err_env, f"Expected /dev/shm hit (0x40) in {err_env}"

            print(f"  [PASS] Cactus tier {idx} ({' '.join(flags)}): -t 1,2,8,16 + /dev/shm cache exact ({len(ref_out)} B, sha256={ref_hash[:12]}...)")

        # 3. Concurrent 8-process cold /dev/shm race test
        shutil.rmtree(shm_dir, ignore_errors=True)
        flags0 = tiers[0]
        ref_out0, _ = run_cmd(scalar_exe, t_fa, q_fa, flags0, {"RABBITLASTZ_SHM_CACHE": "0"})
        ref_h0 = sha256_bytes(ref_out0)

        def worker_run(wid):
            out_w, _ = run_cmd(
                DROPIN_LASTZ, t_fa, q_fa, flags0 + ["-t2"],
                {"RABBITLASTZ_SHM_DIR": str(shm_dir)}
            )
            return sha256_bytes(out_w)

        with ThreadPoolExecutor(max_workers=8) as ex:
            hashes = list(ex.map(worker_run, range(8)))
        assert all(h == ref_h0 for h in hashes), "Concurrent /dev/shm race produced mismatch!"
        print("  [PASS] Concurrent 8-process cold /dev/shm build + mmap race test exact.")

        # 4. Multi-record short-query trimIngroups (2,500 records < 64 Kbp) + RABBITLASTZ_BATCH_PIPE=1 exactness vs scalar
        rng_sq = random.Random(20261208)
        t_text = t_fa.read_text()
        t_flat = "".join(ln.strip() for ln in t_text.splitlines() if not ln.startswith(">"))
        sq_fa = work / "trimmed_short_2500.fa"
        with open(sq_fa, "w") as sf:
            for qi in range(2500):
                ln = rng_sq.choice([12, 95, 340, 980, 1650])
                pos = rng_sq.randint(0, len(t_flat) - ln - 10)
                sub = list(t_flat[pos : pos + ln])
                for k in range(0, len(sub), 23):
                    sub[k] = rng_sq.choice("ACGTacgtRYSWN")
                s_str = "".join(sub)
                if qi % 4 == 1:
                    s_str = s_str.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]
                sf.write(f">id=trim|{qi}|{len(s_str)}|0\n{s_str}\n")

        ref_sq, _ = run_cmd(scalar_exe, t_fa, sq_fa, flags0, {"RABBITLASTZ_SHM_CACHE": "0"})
        ref_sq_hash = sha256_bytes(ref_sq)
        for th in [1, 2, 6, 16]:
            out_sq, _ = run_cmd(DROPIN_LASTZ, t_fa, sq_fa, flags0 + [f"-t{th}"], {"RABBITLASTZ_SHM_CACHE": "0"})
            assert sha256_bytes(out_sq) == ref_sq_hash, f"Short-query batch -t{th} mismatch vs scalar!"

        env_bp = os.environ.copy()
        env_bp["RABBITLASTZ_SHM_CACHE"] = "0"
        env_bp["RABBITLASTZ_BATCH_PIPE"] = "1"
        bp_cmd = [
            str(DROPIN_LASTZ),
            f"{t_fa}[multiple][nameparse=darkspace]",
            f"{sq_fa}[nameparse=darkspace]",
            "--threads=8",
            "--format=paf:wfmash",
            "--ambiguous=iupac,100,100",
            "--queryhspbest=300000",
        ] + flags0
        proc = subprocess.Popen(bp_cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, env=env_bp)
        hdr1 = proc.stdout.read(16)
        m1, l1 = struct.unpack("<QQ", hdr1)
        assert m1 == 0x524C5A5041463031
        p1 = proc.stdout.read(l1)
        proc.stdin.write(f"{q_fa}[nameparse=darkspace]\n".encode())
        proc.stdin.flush()
        hdr2 = proc.stdout.read(16)
        m2, l2 = struct.unpack("<QQ", hdr2)
        assert m2 == 0x524C5A5041463031
        p2 = proc.stdout.read(l2)
        proc.stdin.write(b"QUIT\n")
        proc.stdin.flush()
        assert proc.wait() == 0
        assert sha256_bytes(p1) == ref_sq_hash and sha256_bytes(p2) == ref_h0, "BATCH_PIPE stream mismatch vs scalar!"
        print(f"  [PASS] 2,500-record trimIngroups short-query batch + BATCH_PIPE exact vs scalar ({len(ref_sq)} B).")
        print("ALL CACTUS DROP-IN CHECKS PASSED.")
    finally:
        shutil.rmtree(work, ignore_errors=True)
        shutil.rmtree(shm_dir, ignore_errors=True)


if __name__ == "__main__":
    main()
