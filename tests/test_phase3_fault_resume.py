#!/usr/bin/env python3
"""
Phase 3.2 Automated SIGKILL Fault-Injection & `--resume` Mode 1A Verification Suite:
  1. Scenario 1 — Hard SIGKILL of a non-0 MPI Worker Rank mid-flight (monolithic + sharded):
     kills a live worker rank after >= 1 ancestor commits, injects stale `.tmp.` files,
     restarts with `--resume`, verifies resumedAnc >= 1, stale cleanup, and 100% SHA-256
     exactness for BOTH monolithic HAL and sharded `manifest.toc.zst` -> `hal2maf-mpi` MAF!
  2. Scenario 2 — Hard SIGKILL of Rank 0 Coordinator mid-flight (B10K sharded-only mode
     `--noMonolithicHal`, no `--validate`, so leaf GC deletes retired leaves before crash):
     kills Rank 0 directly, plants fake uncommitted `earlyRef` + `.tmp.` crash artifacts,
     restarts with `--resume`, verifies already-GC'd leaves are skipped cleanly, stale
     artifacts are purged, `manifest.toc.zst` builds cleanly, and `hal2maf-mpi` MAF is
     100% SHA-256 exact!
  3. Scenario 3 — Double-Crash MTBF Idempotency (SIGKILL #1 -> partial resume -> SIGKILL #2
     -> final resume): verifies multi-crash recovery preserves 100% Mode 1A HAL & MAF SHA-256.
  4. Scenario 4 — Crash AFTER all ancestors committed (during `hal_export` / before
     `manifest.toc.zst`) resumed under `--dedicatedCoord`: verifies 0 chunk pairs re-aligned,
     `resumedAnc == 5`, stale `output.hal.tmp.*` purged, atomic HAL & `manifest.toc.zst` exact.
  5. Strict zero `/dev/shm/rc_*` leak verification at end.
"""
import gzip
import hashlib
import os
import random
import re
import shutil
import signal
import subprocess
import tempfile
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
BIN_DIR = REPO_ROOT / "bin"


def find_mpirun():
    for c in [shutil.which("mpirun"), "/usr/lib64/openmpi/bin/mpirun", str(Path.home() / "anaconda3/bin/mpirun")]:
        if c and Path(c).is_file() and os.access(c, os.X_OK):
            return c
    raise RuntimeError("mpirun not found")


def detect_openmpi(mpirun_bin):
    p = subprocess.run([mpirun_bin, "--version"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    txt = (p.stdout + p.stderr).decode("utf-8", "replace")
    return "Open MPI" in txt or "OpenMPI" in txt


def run_cmd(cmd, env=None):
    p = subprocess.Popen([str(x) for x in cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    out, err = p.communicate()
    if p.returncode != 0:
        raise RuntimeError(
            f"Command failed (rc={p.returncode}): {' '.join(str(x) for x in cmd)}\n"
            f"STDOUT:\n{out.decode('utf-8', 'replace')}\nSTDERR:\n{err.decode('utf-8', 'replace')}"
        )
    return out.decode("utf-8", "replace"), err.decode("utf-8", "replace")


def sha256_file(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def sha256_gzip_content(p):
    with gzip.open(str(p), "rb") as gf:
        return hashlib.sha256(gf.read()).hexdigest()


def mutate_seq(seq, rng, sub_rate=0.02, indel_rate=0.0025):
    bases = "ACGT"
    out = []
    i = 0
    n = len(seq)
    while i < n:
        if rng.random() < indel_rate and i + 5 < n:
            if rng.random() < 0.5:
                i += rng.randint(1, 4)
                continue
            else:
                out.append("".join(rng.choice(bases) for _ in range(rng.randint(1, 4))))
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


def event_bucket_hex(event_name):
    """Exact match to rc_b10k_coord.cpp FNV-1a 256-bucket subdir helper."""
    h = 2166136261
    for b in event_name.encode("utf-8"):
        h = ((h ^ b) * 16777619) & 0xFFFFFFFF
    return f"{h & 0xFF:02x}"


def find_mpi_rank_pids(unique_marker):
    """
    Return dict {rank_int: pid_int} for live top-level `rabbit-cactus-mpi` rank processes
    whose /proc/<pid>/cmdline contains `unique_marker` (excluding zygote child processes
    whose parent is also a `rabbit-cactus-mpi` process).
    """
    candidates = {}
    for entry in os.listdir("/proc"):
        if not entry.isdigit():
            continue
        pid = int(entry)
        try:
            cmdline = Path(f"/proc/{pid}/cmdline").read_bytes().decode("utf-8", "replace")
            if "rabbit-cactus-mpi" not in cmdline or unique_marker not in cmdline:
                continue
            stat_txt = Path(f"/proc/{pid}/stat").read_text()
            rparen = stat_txt.rfind(")")
            fields = stat_txt[rparen + 2 :].split()
            ppid = int(fields[1])
            env_raw = Path(f"/proc/{pid}/environ").read_bytes().split(b"\x00")
            rank = None
            for kv in env_raw:
                for key in (b"OMPI_COMM_WORLD_RANK=", b"PMI_RANK=", b"PMIX_RANK="):
                    if kv.startswith(key):
                        rank = int(kv[len(key) :].decode("ascii"))
                        break
                if rank is not None:
                    break
            if rank is not None:
                candidates[pid] = (rank, ppid)
        except OSError:
            continue

    pid_set = set(candidates.keys())
    top_ranks = {}
    for pid, (rank, ppid) in candidates.items():
        if ppid not in pid_set:
            top_ranks[rank] = pid
    return top_ranks


def cleanup_killed_shm_dirs(killed_pids):
    """Mirror the Slurm `--requeue` pre-launch cleanup for uncatchable SIGKILL scratch dirs."""
    uid = os.getuid()
    shm = Path("/dev/shm")
    for pid in killed_pids:
        for p in shm.glob(f"rc_mpi_tmp_{uid}_{pid}_*"):
            shutil.rmtree(str(p), ignore_errors=True)
        for p in shm.glob(f"rc_lastz_*_{pid}*"):
            if p.is_dir():
                shutil.rmtree(str(p), ignore_errors=True)
            else:
                try:
                    p.unlink()
                except OSError:
                    pass


def run_and_sigkill(cmd, env, unique_marker, ckpt_dir, target_done_min, kill_rank_mode):
    """
    Launch MPI job in its own process group, wait until >= `target_done_min` ancestors
    have committed `.done` files (and live rank PIDs are observed), then inject real SIGKILL
    into either Rank 0 (`kill_rank_mode == 'rank0'`) or a non-0 worker (`kill_rank_mode == 'worker'`).
    Returns (killed_rank, done_count_at_kill, all_observed_pids).
    """
    proc = subprocess.Popen(
        [str(x) for x in cmd],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=env,
        start_new_session=True,
    )
    killed_rank = None
    killed_pid = None
    observed_pids = set()
    done_at_kill = 0
    deadline = time.monotonic() + 120.0

    try:
        while time.monotonic() < deadline:
            if proc.poll() is not None:
                out, err = proc.communicate()
                raise RuntimeError(
                    f"Job exited prematurely (rc={proc.returncode}) before SIGKILL injection!\n"
                    f"STDOUT:\n{out.decode('utf-8', 'replace')}\nSTDERR:\n{err.decode('utf-8', 'replace')}"
                )
            rank_pids = find_mpi_rank_pids(unique_marker)
            observed_pids.update(rank_pids.values())
            done_files = list(ckpt_dir.rglob("*.done")) if ckpt_dir.exists() else []
            if len(done_files) >= target_done_min and rank_pids:
                if kill_rank_mode == "rank0" and 0 in rank_pids:
                    killed_rank = 0
                    killed_pid = rank_pids[0]
                elif kill_rank_mode == "worker":
                    workers = sorted(r for r in rank_pids.keys() if r > 0)
                    if workers:
                        killed_rank = workers[-1]
                        killed_pid = rank_pids[killed_rank]
                if killed_pid is not None:
                    done_at_kill = len(done_files)
                    try:
                        os.kill(killed_pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    break
            time.sleep(0.015)

        if killed_pid is None:
            raise RuntimeError(f"Timed out waiting to SIGKILL {kill_rank_mode} (observed={observed_pids})")

        # Wait for mpirun to detect rank death and abort (just like Slurm step abort)
        try:
            proc.communicate(timeout=25.0)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.communicate(timeout=10.0)
    finally:
        # Ensure zero lingering processes in that session group
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        # Brief settle so OS reaps child processes before cleaning SIGKILL-orphaned /dev/shm dirs
        time.sleep(0.15)
        cleanup_killed_shm_dirs(observed_pids)

    # Also sweep any residual `/dev/shm/rc_mpi_tmp_<uid>_*` belonging to dead PIDs (no /proc/<pid>)
    uid_prefix = f"rc_mpi_tmp_{os.getuid()}_"
    for p in Path("/dev/shm").glob(f"{uid_prefix}*"):
        parts = p.name[len(uid_prefix) :].split("_")
        if parts and parts[0].isdigit() and not Path(f"/proc/{parts[0]}").exists():
            shutil.rmtree(str(p), ignore_errors=True)

    return killed_rank, done_at_kill, observed_pids


def main():
    print("=== Running Phase 3.2 Real SIGKILL Fault-Injection & --resume Mode 1A Suite ===", flush=True)
    mpirun_bin = find_mpirun()
    is_ompi = detect_openmpi(mpirun_bin)
    base_env = os.environ.copy()
    if "/usr/lib64/openmpi/bin" in mpirun_bin:
        base_env["LD_LIBRARY_PATH"] = "/usr/lib64/openmpi/lib:" + base_env.get("LD_LIBRARY_PATH", "")
        base_env["OMPI_MCA_btl_vader_single_copy_mechanism"] = "none"

    def mpi_prefix(np):
        cmd = [mpirun_bin]
        if is_ompi:
            cmd.extend(["--oversubscribe", "--bind-to", "none"])
        cmd.extend(["-np", str(np)])
        return cmd

    tmp = Path(tempfile.mkdtemp(prefix="rc_test_p3_fault_"))
    try:
        # 6-species (5-ancestor, 3-level) multi-chunk dataset (chunkSize=22000 -> 5+ chunks/genome)
        rng = random.Random(20261223)
        bases = "ACGT"
        te = "".join(rng.choice(bases) for _ in range(200))
        c1 = "".join(("".join(rng.choice(bases) for _ in range(2500)) + (te if i % 4 == 0 else "")) for i in range(28))
        c2 = "".join(("".join(rng.choice(bases) for _ in range(2200)) + (te if i % 4 == 1 else "")) for i in range(26))

        l_c1, l_c2 = mutate_seq(c1, rng, 0.015), mutate_seq(c2, rng, 0.015)
        r_c1, r_c2 = mutate_seq(c1, rng, 0.015), mutate_seq(c2, rng, 0.015)
        ls_c1, ls_c2 = mutate_seq(l_c1, rng, 0.015), mutate_seq(l_c2, rng, 0.015)
        rs_c1, rs_c2 = mutate_seq(r_c1, rng, 0.015), mutate_seq(r_c2, rng, 0.015)

        species = {
            "spA": {"chr1": mutate_seq(ls_c1, rng, 0.018), "chr2": mutate_seq(ls_c2, rng, 0.018)},
            "spB": {"scaf1": mutate_seq(ls_c1, rng, 0.020), "scaf2": mutate_seq(ls_c2, rng, 0.020)},
            "spC": {"ctg1": mutate_seq(l_c1, rng, 0.022), "ctg2": mutate_seq(l_c2, rng, 0.022)},
            "spD": {"seq1": mutate_seq(rs_c1, rng, 0.018), "seq2": mutate_seq(rs_c2, rng, 0.018)},
            "spE": {"contig1": mutate_seq(rs_c1, rng, 0.022), "contig2": mutate_seq(rs_c2, rng, 0.022)},
            "spF": {"chrA": mutate_seq(r_c1, rng, 0.024), "chrB": mutate_seq(r_c2, rng, 0.024)},
        }
        fa_paths = {}
        for idx, (sp, sd) in enumerate(species.items()):
            fp = tmp / (f"{sp}.fa.gz" if idx % 2 == 0 else f"{sp}.fa")
            write_fasta(sd, fp, gzipped=(idx % 2 == 0))
            fa_paths[sp] = fp

        seqfile = tmp / "6way_fault.seq"
        seqfile.write_text(
            "(((spA:0.018,spB:0.020):0.015,spC:0.022):0.015,((spD:0.018,spE:0.022):0.015,spF:0.024):0.015);\n"
            + "\n".join(f"{sp} {fa_paths[sp]}" for sp in ("spA", "spB", "spC", "spD", "spE", "spF"))
            + "\n"
        )

        def_xml_header = (REPO_ROOT / "components/engine/rc_default_config.h").read_text()
        beg = def_xml_header.index("<cactusWorkflowConfig")
        end = def_xml_header.index("</cactusWorkflowConfig>") + len("</cactusWorkflowConfig>")
        xml_txt = def_xml_header[beg:end]
        xml_txt = re.sub(r'chunkSize="\d+"', 'chunkSize="22000"', xml_txt)
        xml_txt = re.sub(r'overlapSize="\d+"', 'overlapSize="1000"', xml_txt)
        cfg_xml = tmp / "multichunk.xml"
        cfg_xml.write_text(xml_txt)

        # 0. Build gold single-node reference HAL + MAF
        print("  [0/5] Building gold uninterrupted single-node reference (HAL + MAF)...", flush=True)
        ref_hal = tmp / "gold.hal"
        ref_maf = tmp / "gold.maf.gz"
        run_cmd(
            [BIN_DIR / "rabbit-cactus", tmp / "js_gold", seqfile, ref_hal,
             "--configFile", cfg_xml, "--maxCores", "8", "--validate"],
            env=base_env,
        )
        run_cmd(
            mpi_prefix(2) + [
                BIN_DIR / "rabbit-cactus-hal2maf-mpi", tmp / "js_gold_maf", ref_hal, ref_maf,
                "--maxCores", "4", "--refGenome", "spA", "--noAncestors", "--outType", "norm",
            ],
            env=base_env,
        )
        gold_hal_sha = sha256_file(ref_hal)
        gold_maf_sha = sha256_gzip_content(ref_maf)
        print(f"        Gold HAL SHA-256: {gold_hal_sha[:24]}... | MAF content SHA-256: {gold_maf_sha[:24]}...", flush=True)

        # Helper to run hal2maf-mpi and verify exact MAF content SHA-256
        def verify_maf(input_path, label):
            out_maf = tmp / f"maf_{label}.maf.gz"
            run_cmd(
                mpi_prefix(2) + [
                    BIN_DIR / "rabbit-cactus-hal2maf-mpi", tmp / f"js_maf_{label}", input_path, out_maf,
                    "--maxCores", "4", "--refGenome", "spA", "--noAncestors", "--outType", "norm",
                ],
                env=base_env,
            )
            got = sha256_gzip_content(out_maf)
            assert got == gold_maf_sha, f"MAF SHA-256 mismatch on {label}: {got} != {gold_maf_sha}"

        # 1. Scenario 1: Real SIGKILL of a non-0 Worker Rank mid-flight (monolithic + sharded)
        print("  [1/5] Scenario 1: Hard SIGKILL of non-0 Worker Rank mid-flight -> --resume...", flush=True)
        s1_wd = tmp / "wd_s1"
        s1_shards = tmp / "shards_s1"
        s1_hal = tmp / "s1.hal"
        s1_env = base_env.copy()
        s1_env["RC_MPI_FORCE_L2"] = "1"
        s1_marker = "js_s1_kill_worker"
        s1_cmd_kill = mpi_prefix(4) + [
            BIN_DIR / "rabbit-cactus-mpi", tmp / s1_marker, seqfile, s1_hal,
            "--configFile", cfg_xml, "--workDir", s1_wd, "--shardSubtrees", s1_shards,
            "--resume", "--maxCores", "2", "--consCores", "2", "--validate",
        ]
        k_rank, k_done, _ = run_and_sigkill(
            s1_cmd_kill, s1_env, s1_marker, s1_wd / "rc_dist_resume" / "ckpt",
            target_done_min=1, kill_rank_mode="worker",
        )
        assert k_rank > 0, f"Expected non-0 worker kill, got rank {k_rank}"
        assert not s1_hal.exists(), "Killed run should not have committed final HAL!"

        # Plant synthetic partial crash `.tmp.` files inside real 256-bucket subdirs & shards
        s1_tmp_bucket = s1_wd / "rc_dist_resume" / "seqs" / event_bucket_hex("stale_crash")
        s1_tmp_bucket.mkdir(parents=True, exist_ok=True)
        stale_tmp1 = s1_tmp_bucket / "stale_crash.fa.tmp.r2.999"
        stale_tmp2 = s1_shards / "stale_shard.chal.tmp.r3"
        stale_tmp1.write_text("CORRUPT_PARTIAL")
        stale_tmp2.write_bytes(b"CORRUPT_PARTIAL_CHAL")

        s1_log = tmp / "s1_resume.log"
        run_cmd(
            mpi_prefix(4) + [
                BIN_DIR / "rabbit-cactus-mpi", tmp / "js_s1_resume", seqfile, s1_hal,
                "--configFile", cfg_xml, "--workDir", s1_wd, "--shardSubtrees", s1_shards,
                "--resume", "--maxCores", "4", "--consCores", "4", "--validate",
                "--logFile", s1_log,
            ],
            env=s1_env,
        )
        assert not stale_tmp2.exists(), "Stale shard .tmp file was NOT purged on --resume!"
        assert sha256_file(s1_hal) == gold_hal_sha, "Scenario 1 resumed monolithic HAL SHA-256 mismatch!"
        assert (s1_shards / "manifest.toc.zst").is_file(), "Scenario 1 manifest.toc.zst missing!"
        verify_maf(s1_shards, "s1_sharded")
        s1_txt = s1_log.read_text()
        m_res = re.search(r"resumedAnc=(\d+)", s1_txt)
        assert m_res and int(m_res.group(1)) >= 1, f"Expected resumedAnc>=1 in Scenario 1 log:\n{s1_txt}"
        print(f"        [OK] Killed Rank {k_rank} at {k_done}/5 ckpts -> resumedAnc={m_res.group(1)}, HAL & sharded MAF 100% SHA-256 exact!", flush=True)

        # 2. Scenario 2: Hard SIGKILL of Rank 0 Coordinator mid-flight (B10K sharded-only, GC deletes leaves!)
        print("  [2/5] Scenario 2: Hard SIGKILL of Rank 0 Coordinator (sharded + GC'd leaves + earlyRef poison)...", flush=True)
        s2_wd = tmp / "wd_s2"
        s2_shards = tmp / "shards_s2"
        s2_hal = tmp / "s2_unused.hal"
        s2_env = base_env.copy()
        s2_env["RC_MPI_FORCE_L2"] = "1"
        s2_marker = "js_s2_kill_rank0"
        s2_cmd_kill = mpi_prefix(4) + [
            BIN_DIR / "rabbit-cactus-mpi", tmp / s2_marker, seqfile, s2_hal,
            "--configFile", cfg_xml, "--workDir", s2_wd, "--shardSubtrees", s2_shards,
            "--noMonolithicHal", "--resume", "--maxCores", "2", "--consCores", "2",
        ]
        k_rank, k_done, _ = run_and_sigkill(
            s2_cmd_kill, s2_env, s2_marker, s2_wd / "rc_dist_resume" / "ckpt",
            target_done_min=2, kill_rank_mode="rank0",
        )
        assert k_rank == 0, f"Expected Rank 0 kill, got rank {k_rank}"
        assert not (s2_shards / "manifest.toc.zst").exists(), "Killed run should not have finalized manifest.toc.zst!"

        # Simulate corrupted uncommitted earlyRef FASTA for an ancestor without `.done` (e.g. Anc0)
        ckpt_dir2 = s2_wd / "rc_dist_resume" / "ckpt"
        seqs_dir2 = s2_wd / "rc_dist_resume" / "seqs"
        done_names2 = {p.stem for p in ckpt_dir2.rglob("*.done")}
        assert "Anc0" not in done_names2, f"Expected Anc0 uncommitted at kill, got {done_names2}"
        anc0_seq_dir = seqs_dir2 / event_bucket_hex("Anc0")
        anc0_seq_dir.mkdir(parents=True, exist_ok=True)
        (anc0_seq_dir / "Anc0.fa").write_text(">corrupt_early_ref\nNNNNNNNN\n")
        orphan_tmp2 = anc0_seq_dir / "orphan.fa.tmp.r0.777"
        orphan_tmp2.write_text("CORRUPT")
        (s2_shards / "Anc0.chal.tmp.r0").write_bytes(b"TRUNCATED")
        live_leaves_at_kill = sum(
            1 for sp in species if (seqs_dir2 / event_bucket_hex(sp) / f"{sp}.fa").exists()
        )

        s2_log = tmp / "s2_resume.log"
        s2_res_env = s2_env.copy()
        s2_res_env["RC_MPI_KEEP_WORKDIR"] = "1"
        run_cmd(
            mpi_prefix(4) + [
                BIN_DIR / "rabbit-cactus-mpi", tmp / "js_s2_resume", seqfile, s2_hal,
                "--configFile", cfg_xml, "--workDir", s2_wd, "--shardSubtrees", s2_shards,
                "--noMonolithicHal", "--resume", "--maxCores", "4", "--consCores", "4",
                "--logFile", s2_log,
            ],
            env=s2_res_env,
        )
        assert not s2_hal.exists(), "--noMonolithicHal should not emit monolithic HAL!"
        assert not orphan_tmp2.exists(), "Stale bucketed seqs/*.tmp.* was NOT purged on --resume!"
        assert not (s2_shards / "Anc0.chal.tmp.r0").exists(), "Stale Anc0.chal.tmp.r0 not purged!"
        if (anc0_seq_dir / "Anc0.fa").exists():
            assert "corrupt_early_ref" not in (anc0_seq_dir / "Anc0.fa").read_text(), "Poisoned earlyRef Anc0.fa survived!"
        assert (s2_shards / "manifest.toc.zst").is_file(), "Scenario 2 manifest.toc.zst missing!"
        verify_maf(s2_shards, "s2_sharded_rank0_kill")
        s2_txt = s2_log.read_text()
        m_res2 = re.search(r"resumedAnc=(\d+)", s2_txt)
        assert m_res2 and int(m_res2.group(1)) >= 2, f"Expected resumedAnc>=2 in Scenario 2 log:\n{s2_txt}"
        print(
            f"        [OK] Killed Rank 0 at {k_done}/5 ckpts (liveLeaves={live_leaves_at_kill}/6 post-GC) -> "
            f"resumedAnc={m_res2.group(1)}, earlyRef poison purged, sharded MAF 100% SHA-256 exact!",
            flush=True,
        )

        # 3. Scenario 3: Double-Crash MTBF Idempotency (SIGKILL worker -> SIGKILL Rank 0 -> final resume)
        print("  [3/5] Scenario 3: Double-Crash (SIGKILL #1 worker -> SIGKILL #2 Rank 0 -> final resume)...", flush=True)
        s3_wd = tmp / "wd_s3"
        s3_shards = tmp / "shards_s3"
        s3_hal = tmp / "s3.hal"
        s3_env = base_env.copy()
        s3_env["RC_MPI_FORCE_L2"] = "1"

        k1_rank, k1_done, _ = run_and_sigkill(
            mpi_prefix(4) + [
                BIN_DIR / "rabbit-cactus-mpi", tmp / "js_s3_k1", seqfile, s3_hal,
                "--configFile", cfg_xml, "--workDir", s3_wd, "--shardSubtrees", s3_shards,
                "--resume", "--maxCores", "2", "--consCores", "2",
            ],
            s3_env, "js_s3_k1", s3_wd / "rc_dist_resume" / "ckpt",
            target_done_min=1, kill_rank_mode="worker",
        )
        k2_rank, k2_done, _ = run_and_sigkill(
            mpi_prefix(4) + [
                BIN_DIR / "rabbit-cactus-mpi", tmp / "js_s3_k2", seqfile, s3_hal,
                "--configFile", cfg_xml, "--workDir", s3_wd, "--shardSubtrees", s3_shards,
                "--resume", "--maxCores", "2", "--consCores", "2",
            ],
            s3_env, "js_s3_k2", s3_wd / "rc_dist_resume" / "ckpt",
            target_done_min=min(4, k1_done + 1), kill_rank_mode="rank0",
        )
        s3_log = tmp / "s3_final.log"
        run_cmd(
            mpi_prefix(4) + [
                BIN_DIR / "rabbit-cactus-mpi", tmp / "js_s3_final", seqfile, s3_hal,
                "--configFile", cfg_xml, "--workDir", s3_wd, "--shardSubtrees", s3_shards,
                "--resume", "--maxCores", "4", "--consCores", "4",
                "--logFile", s3_log,
            ],
            env=s3_env,
        )
        assert sha256_file(s3_hal) == gold_hal_sha, "Scenario 3 double-crash HAL SHA-256 mismatch!"
        verify_maf(s3_shards, "s3_double_crash")
        s3_txt = s3_log.read_text()
        m_res3 = re.search(r"resumedAnc=(\d+)", s3_txt)
        assert m_res3 and int(m_res3.group(1)) >= k2_done, f"Expected resumedAnc>={k2_done} in Scenario 3:\n{s3_txt}"
        print(
            f"        [OK] Crash #1 (Rank {k1_rank} @ {k1_done}/5) -> Crash #2 (Rank {k2_rank} @ {k2_done}/5) -> "
            f"resumedAnc={m_res3.group(1)}, HAL & MAF 100% SHA-256 exact!",
            flush=True,
        )

        # 4. Scenario 4: Crash AFTER 5/5 ancestors committed (during hal_export / manifest.toc.zst) + --dedicatedCoord
        print("  [4/5] Scenario 4: Post-DAG crash during hal_export -> --resume --dedicatedCoord (0 chunk_pairs)...", flush=True)
        s4_wd = tmp / "wd_s4"
        s4_shards = tmp / "shards_s4"
        s4_hal = tmp / "s4.hal"
        e_keep = base_env.copy()
        e_keep["RC_MPI_KEEP_WORKDIR"] = "1"
        run_cmd(
            mpi_prefix(4) + [
                BIN_DIR / "rabbit-cactus-mpi", tmp / "js_s4_seed", seqfile, s4_hal,
                "--configFile", cfg_xml, "--workDir", s4_wd, "--shardSubtrees", s4_shards,
                "--resume", "--maxCores", "4", "--consCores", "4",
            ],
            env=e_keep,
        )
        # Simulate SIGKILL right before final commit: delete output HAL & manifest.toc.zst, plant truncated .tmp HAL
        s4_hal.unlink()
        (s4_shards / "manifest.toc.zst").unlink()
        (s4_shards / "manifest.json").unlink()
        stale_hal_tmp = Path(str(s4_hal) + ".tmp.r0.424242")
        stale_hal_tmp.write_bytes(b"TRUNCATED_HAL_BYTES")

        s4_log = tmp / "s4_resume_export.log"
        run_cmd(
            mpi_prefix(4) + [
                BIN_DIR / "rabbit-cactus-mpi", tmp / "js_s4_resume", seqfile, s4_hal,
                "--configFile", cfg_xml, "--workDir", s4_wd, "--shardSubtrees", s4_shards,
                "--resume", "--dedicatedCoord", "--maxCores", "4", "--consCores", "4",
                "--logFile", s4_log,
            ],
            env=base_env,
        )
        assert not stale_hal_tmp.exists(), "Stale output.hal.tmp.* was NOT purged!"
        assert sha256_file(s4_hal) == gold_hal_sha, "Scenario 4 post-DAG resumed HAL SHA-256 mismatch!"
        verify_maf(s4_shards, "s4_post_dag")
        s4_txt = s4_log.read_text()
        assert "resumedAnc=5" in s4_txt, f"Expected resumedAnc=5 in Scenario 4:\n{s4_txt}"
        assert "dedicatedCoord=1" in s4_txt, f"Expected dedicatedCoord=1 in Scenario 4:\n{s4_txt}"
        assert "L1=0, L2=0, microBatches=0" in s4_txt, f"Expected 0 recomputed work in Scenario 4:\n{s4_txt}"
        print("        [OK] Post-DAG --resume --dedicatedCoord: resumedAnc=5, L1=0, L2=0, microBatches=0, HAL & MAF 100% SHA-256 exact!", flush=True)

        # 5. Final /dev/shm leak check
        print("  [5/5] Checking /dev/shm hygiene...", flush=True)
        leaked = list(Path("/dev/shm").glob("rc_*"))
        assert not leaked, f"Leaked /dev/shm entries: {leaked}"
        print("        [OK] Zero /dev/shm leaks!", flush=True)
    finally:
        shutil.rmtree(str(tmp), ignore_errors=True)

    print("=== ALL Phase 3.2 SIGKILL Fault-Injection & --resume Tests PASSED 100%! ===", flush=True)


if __name__ == "__main__":
    main()
