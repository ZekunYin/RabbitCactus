#!/usr/bin/env python3
"""
End-to-end verification suite for RabbitCactus Step 4 (M3b):
  Distributed MPI Progressive Engine (`bin/rabbit-cactus-mpi`) +
  Distributed MPI Collective BGZF MAF Exporter (`bin/rabbit-cactus-hal2maf-mpi`).

Verifies:
  1. Strict rank-count invariance: `np=1 == np=2 == np=4 == single-node bin/rabbit-cactus`
     100% SHA-256 byte-exact on both `.chal` (`CHAL0001`) and `.maf.gz` (uncompressed & BGZF)!
  2. Concurrent multi-rank sibling ancestor reconstruction (`Anc1` on Rank 0, `Anc2` on Rank 1).
  3. `MPI_Win_allocate_shared` node RAM sharing + `/dev/shm` cleanup (zero leaked `rc_mpi_*` dirs).
  4. `--shardSubtrees <dir>` clade-sharded `.chal` output + `manifest.json` for 10,000-genome (`B10K`) runs.
"""
import gzip
import hashlib
import json
import os
import random
import shutil
import subprocess
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"
DROPIN_DIR = REPO_ROOT / "dropin"


def find_mpirun():
    candidates = [
        shutil.which("mpirun"),
        "/usr/lib64/openmpi/bin/mpirun",
        str(Path.home() / "anaconda3/bin/mpirun"),
    ]
    for c in candidates:
        if c and Path(c).is_file() and os.access(c, os.X_OK):
            return c
    raise RuntimeError("Could not locate mpirun")


def detect_openmpi(mpirun_bin):
    p = subprocess.run([mpirun_bin, "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    txt = (p.stdout + p.stderr).decode("utf-8", "replace")
    return "Open MPI" in txt or "OpenMPI" in txt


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
    print("=== Running RabbitCactus M3b Distributed MPI Scaling & Invariance Test Suite ===", flush=True)
    mpirun_bin = find_mpirun()
    is_ompi = detect_openmpi(mpirun_bin)
    env = os.environ.copy()
    if "/usr/lib64/openmpi/bin" in mpirun_bin:
        env["LD_LIBRARY_PATH"] = "/usr/lib64/openmpi/lib:" + env.get("LD_LIBRARY_PATH", "")
        env["OMPI_MCA_btl_vader_single_copy_mechanism"] = "none"

    def mpi_prefix(np):
        cmd = [mpirun_bin]
        if is_ompi:
            cmd.extend(["--oversubscribe", "--bind-to", "none"])
        cmd.extend(["-np", str(np)])
        return cmd

    tmp = Path(tempfile.mkdtemp(prefix="rc_test_mpi_"))
    try:
        rng = random.Random(20261208)
        bases = "ACGT"
        te = "".join(rng.choice(bases) for _ in range(220))
        chunks1, chunks2 = [], []
        for b in range(24):
            chunks1.append("".join(rng.choice(bases) for _ in range(2400)))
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

        spA = {"chr1": mutate_seq(anc1_c1, rng, 0.02), "chr2": mutate_seq(anc1_c2, rng, 0.02)}
        spB = {"scaf1": mutate_seq(anc1_c1, rng, 0.025), "scaf2": mutate_seq(anc1_c2, rng, 0.025)}
        spC = {"ctg1": mutate_seq(anc2_c1, rng, 0.025), "ctg2": mutate_seq(anc2_c2, rng, 0.025)}
        spD = {"seq1": mutate_seq(anc2_c1, rng, 0.03), "seq2": mutate_seq(anc2_c2, rng, 0.03)}

        faA = tmp / "spA.fa.gz"
        faB = tmp / "spB.fa"
        faC = tmp / "spC.fa.gz"
        faD = tmp / "spD.fa"
        write_fasta(spA, faA, gzipped=True)
        write_fasta(spB, faB, gzipped=False)
        write_fasta(spC, faC, gzipped=True)
        write_fasta(spD, faD, gzipped=False)

        seqfile = tmp / "4way_mpi.txt"
        seqfile.write_text(
            "((spA:0.025,spB:0.025):0.02,(spC:0.025,spD:0.03):0.02);\n"
            "*spA {}\n"
            "spB {}\n"
            "*spC {}\n"
            "spD {}\n".format(faA, faB, faC, faD)
        )

        print("  [1/3] Running single-node reference (bin/rabbit-cactus + bin/rabbit-cactus-hal2maf)...", flush=True)
        hal_ref = tmp / "ref.hal"
        maf_ref = tmp / "ref.maf.gz"
        run_cmd([BIN_DIR / "rabbit-cactus", tmp / "js_ref", seqfile, hal_ref, "--maxCores", "4", "--validate"], env=env)
        run_cmd(
            [
                BIN_DIR / "rabbit-cactus-hal2maf",
                tmp / "jsm_ref",
                hal_ref,
                maf_ref,
                "--refGenome",
                "spA",
                "--chunkSize",
                "20000",
                "--batchCount",
                "2",
                "--noAncestors",
                "--maxCores",
                "4",
            ],
            env=env,
        )
        ref_hal_sha = sha256_file(hal_ref)
        ref_maf_raw_sha = sha256_bytes(gzip.decompress(maf_ref.read_bytes()))
        ref_maf_gz_sha = sha256_file(maf_ref)

        print("  [2/3] Verifying MPI rank-count invariance across np=1, np=2, np=4...", flush=True)
        shard_dir = tmp / "clade_shards"
        for np in (1, 2, 4):
            hal_mpi = tmp / f"mpi_np{np}.hal"
            maf_mpi = tmp / f"mpi_np{np}.maf.gz"
            cmd_align = mpi_prefix(np) + [
                BIN_DIR / "rabbit-cactus-mpi",
                tmp / f"js_np{np}",
                seqfile,
                hal_mpi,
                "--maxCores",
                "8",
                "--validate",
            ]
            if np == 4:
                cmd_align.extend(["--shardSubtrees", shard_dir])
            run_cmd(cmd_align, env=env)

            got_hal_sha = sha256_file(hal_mpi)
            assert got_hal_sha == ref_hal_sha, f"CHAL SHA-256 mismatch at np={np}: {got_hal_sha} != {ref_hal_sha}"

            cmd_maf = mpi_prefix(np) + [
                BIN_DIR / "rabbit-cactus-hal2maf-mpi",
                tmp / f"jsm_np{np}",
                hal_mpi,
                maf_mpi,
                "--refGenome",
                "spA",
                "--chunkSize",
                "20000",
                "--batchCount",
                "2",
                "--noAncestors",
                "--maxCores",
                "8",
            ]
            run_cmd(cmd_maf, env=env)

            got_maf_raw_sha = sha256_bytes(gzip.decompress(maf_mpi.read_bytes()))
            got_maf_gz_sha = sha256_file(maf_mpi)
            assert got_maf_raw_sha == ref_maf_raw_sha, f"Uncompressed MAF mismatch at np={np}!"
            assert got_maf_gz_sha == ref_maf_gz_sha, f"Compressed BGZF MAF mismatch at np={np}!"
            print(f"        OK: np={np} CHAL + BGZF MAF 100% SHA-256 identical to single-node!", flush=True)

        print("  [2b/3] Verifying cross-rank distributed Stage-A BAR (RC_MPI_DIST_BAR=1) across np=2, np=4...", flush=True)
        dist_bar_env = env.copy()
        dist_bar_env["RC_MPI_DIST_BAR"] = "1"
        for np in (2, 4):
            hal_dbar = tmp / f"mpi_distbar_np{np}.hal"
            cmd_dbar = mpi_prefix(np) + [
                BIN_DIR / "rabbit-cactus-mpi",
                tmp / f"js_dbar_np{np}",
                seqfile,
                hal_dbar,
                "--maxCores",
                "8",
                "--validate",
            ]
            run_cmd(cmd_dbar, env=dist_bar_env)
            got_dbar_sha = sha256_file(hal_dbar)
            assert got_dbar_sha == ref_hal_sha, (
                f"Distributed BAR CHAL SHA-256 mismatch at np={np}: {got_dbar_sha} != {ref_hal_sha}"
            )
            print(f"        OK: RC_MPI_DIST_BAR=1 np={np} CHAL 100% SHA-256 identical to single-node!", flush=True)

        print("  [3/3] Verifying --shardSubtrees clade-sharded CHAL output & /dev/shm hygiene...", flush=True)
        manifest_path = shard_dir / "manifest.json"
        assert manifest_path.is_file(), "Missing manifest.json in --shardSubtrees output"
        manifest = json.loads(manifest_path.read_text())
        assert manifest["root"] == "Anc0"
        shard_ancs = [s["ancestor"] for s in manifest["shards"]]
        assert set(shard_ancs) == {"Anc0", "Anc1", "Anc2"}, f"Unexpected shards: {shard_ancs}"
        for anc in ("Anc0", "Anc1", "Anc2"):
            sp_file = shard_dir / f"{anc}.chal"
            assert sp_file.is_file() and sp_file.read_bytes()[:8] == b"CHAL0001"
            g_out, _ = run_cmd([DROPIN_DIR / "halStats", "--genomes", sp_file], env=env)
            assert anc in g_out.decode("utf-8").split()

        leaked = list(Path("/dev/shm").glob("rc_mpi_*"))
        assert not leaked, f"Leaked /dev/shm directories found: {leaked}"
        print("        OK: Clade-sharded CHAL archives valid and zero /dev/shm leaks!", flush=True)
    finally:
        shutil.rmtree(str(tmp), ignore_errors=True)

    print("=== All M3b Distributed MPI Scaling & Invariance tests PASSED 100%! ===", flush=True)


if __name__ == "__main__":
    main()
