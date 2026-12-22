#!/usr/bin/env python3
"""
Rigorous end-to-end verification of RabbitCactus-MPI v10 (B10K Two-Level Elastic DAG):
  1. Multi-chunk Mode 1A bit-exactness across Level 1 (RC_MPI_FORCE_L1=1), Level 2 (RC_MPI_FORCE_L2=1),
     adaptive L1+L2, and Pre-MPI Zygote dualSub=2 persistent LASTZ companions (RC_MPI_SUB_WORKERS=2)
     on a 6-species (5-ancestor, 3-level) tree with small chunkSize forcing multi-chunk micro-batches
     and multi-stage outgroup trimIngroups + dechunkQueryOnly!
  2. Real `--resume` mid-run checkpoint recovery (simulating crash after 3/5 ancestors committed).
  3. `--remask` (unmasking task path) bit-exactness vs single-node.
  4. Zero `/dev/shm/rc_*` file leaks.
"""
import gzip
import hashlib
import os
import random
import shutil
import subprocess
import tempfile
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


def main():
    print("=== Running RabbitCactus-MPI v10 Multi-Chunk, Zygote dualSub, & --resume E2E Suite ===", flush=True)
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

    tmp = Path(tempfile.mkdtemp(prefix="rc_test_v10_e2e_"))
    try:
        # Build 6-species (~110 Kbp each) dataset + custom XML with chunkSize=22000 so EVERY genome splits
        # into 5+ chunks -> forces 25+ chunk pairs per pair, multi-batch ZSTD staging, and multi-stage outgroup trim!
        rng = random.Random(20261220)
        bases = "ACGT"
        te = "".join(rng.choice(bases) for _ in range(200))
        c1 = "".join(("".join(rng.choice(bases) for _ in range(2500)) + (te if i % 4 == 0 else "")) for i in range(24))
        c2 = "".join(("".join(rng.choice(bases) for _ in range(2200)) + (te if i % 4 == 1 else "")) for i in range(22))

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

        seqfile = tmp / "6way_multichunk.seq"
        seqfile.write_text(
            "(((spA:0.018,spB:0.020):0.015,spC:0.022):0.015,((spD:0.018,spE:0.022):0.015,spF:0.024):0.015);\n"
            + "\n".join(f"{sp} {fa_paths[sp]}" for sp in ("spA", "spB", "spC", "spD", "spE", "spF"))
            + "\n"
        )

        # Extract embedded default XML and lower chunkSize -> 22000, overlapSize -> 1000
        def_xml_header = (REPO_ROOT / "components/engine/rc_default_config.h").read_text()
        beg = def_xml_header.index("<cactusWorkflowConfig")
        end = def_xml_header.index("</cactusWorkflowConfig>") + len("</cactusWorkflowConfig>")
        xml_txt = def_xml_header[beg:end]
        import re
        xml_txt = re.sub(r'chunkSize="\d+"', 'chunkSize="22000"', xml_txt)
        xml_txt = re.sub(r'overlapSize="\d+"', 'overlapSize="1000"', xml_txt)
        cfg_xml = tmp / "multichunk.xml"
        cfg_xml.write_text(xml_txt)

        print("  [1/5] Building single-node v9 reference (multi-chunk, 5 ancestors)...", flush=True)
        ref_hal = tmp / "ref_v9.hal"
        run_cmd([BIN_DIR / "rabbit-cactus", tmp / "js_ref", seqfile, ref_hal,
                 "--configFile", cfg_xml, "--maxCores", "8", "--validate"], env=base_env)
        ref_sha = sha256_file(ref_hal)
        print(f"        Reference SHA-256: {ref_sha[:24]}...", flush=True)

        # 2. Test Forced L1, Forced L2, Adaptive L1+L2, Pre-MPI Zygote dualSub=2,
        #    Phase 1.1 (--dedicatedCoord + brokerCpu), Phase 1.3 (per-node OOM guard), & Phase 3.1 (Dist-BAR v2)!
        cases = [
            ("np2_L1_force", 2, {"RC_MPI_FORCE_L1": "1"}, []),
            ("np2_L2_force", 2, {"RC_MPI_FORCE_L2": "1"}, []),
            ("np4_L2_force", 4, {"RC_MPI_FORCE_L2": "1"}, []),
            ("np2_dualSub2_zygote", 2, {"RC_MPI_SUB_WORKERS": "2", "RC_MPI_FORCE_L2": "1"}, []),
            ("np2_adaptive_L1L2", 2, {}, []),
            ("np4_dedicatedCoord_distBarV2", 4,
             {"RC_MPI_DIST_BAR": "1", "RC_MPI_DIST_BAR_MAX_HELPERS": "16", "RC_MPI_MAX_CONS_PER_NODE": "1"},
             ["--dedicatedCoord"]),
            ("np4_brokerCore_oomGuard", 4,
             {"RC_MPI_BROKER_DEDICATED_CORE": "1", "RC_MPI_MAX_CONS_PER_NODE": "1", "RC_MPI_FORCE_L2": "1"},
             []),
            ("np2_numaLocalCaf_elastic", 2,
             {"RC_MPI_CAF_NUMA_LOCAL": "force", "RC_MPI_FORCE_L1": "1"},
             []),
            ("np2_numaLocalCaf_barExpand", 2,
             {"RC_MPI_CAF_NUMA_LOCAL": "force", "RC_MPI_DIST_BAR": "1", "RC_MPI_FORCE_L2": "1"},
             []),
        ]
        print("  [2/5] Verifying L1, L2, adaptive, Zygote dualSub=2, --dedicatedCoord, OOM guard, & Dist-BAR v2...", flush=True)
        for label, np, extra, extra_cli in cases:
            e = base_env.copy()
            e.update(extra)
            out_hal = tmp / f"{label}.hal"
            log_f = tmp / f"{label}.log"
            run_cmd(
                mpi_prefix(np) + [
                    BIN_DIR / "rabbit-cactus-mpi",
                    tmp / f"js_{label}", seqfile, out_hal,
                    "--configFile", cfg_xml,
                    "--workDir", tmp / f"wd_{label}",
                    "--maxCores", "8", "--validate",
                    "--logFile", log_f,
                ] + extra_cli,
                env=e,
            )
            got = sha256_file(out_hal)
            assert got == ref_sha, f"SHA-256 mismatch on {label}: {got} != {ref_sha}"
            log_text = log_f.read_text()
            if label == "np4_dedicatedCoord_distBarV2":
                assert "dedicatedCoord=1" in log_text, f"Expected dedicatedCoord=1 in {log_text}"
                assert "distBarGrants=" in log_text and "distBarGrants=0" not in log_text, f"Expected Dist-BAR v2 grants in {log_text}"
            if label == "np4_brokerCore_oomGuard":
                assert "brokerCpu=-1" not in log_text, f"Expected dedicated brokerCpu>=0 in {log_text}"
            if label in ("np2_numaLocalCaf_elastic", "np2_numaLocalCaf_barExpand"):
                assert "cafNumaLocal=1(" in log_text, f"Expected cafNumaLocal=1 in {log_text}"
            if label == "np2_numaLocalCaf_barExpand":
                assert "distBarGrants=" in log_text and "distBarGrants=0" not in log_text, f"Expected Dist-BAR expand in {log_text}"
            summary = [ln for ln in log_text.splitlines() if "v10-B10K" in ln]
            print(f"        [OK] {label}: exact SHA-256! {summary[-1] if summary else ''}", flush=True)

        # 3. Real --resume checkpoint recovery test (graceful stop after 3/5 ancestors, then --resume -> exact SHA-256!)
        print("  [3/5] Verifying real --resume mid-run checkpoint stop & recovery across np=2...", flush=True)
        res_wd = tmp / "wd_resume"
        res_shards = tmp / "shards_resume"
        res_hal_1 = tmp / "resume_pass1.hal"
        e_stop = base_env.copy()
        e_stop["RC_MPI_STOP_AFTER_ANC"] = "3"
        run_cmd(
            mpi_prefix(2) + [
                BIN_DIR / "rabbit-cactus-mpi",
                tmp / "js_res1", seqfile, res_hal_1,
                "--configFile", cfg_xml,
                "--workDir", res_wd,
                "--shardSubtrees", res_shards,
                "--resume",
                "--maxCores", "8", "--validate",
            ],
            env=e_stop,
        )
        assert not res_hal_1.exists(), "Pass 1 should have stopped cleanly at checkpoint before final HAL!"

        res_hal_2 = tmp / "resume_pass2.hal"
        res_log_2 = tmp / "resume_pass2.log"
        run_cmd(
            mpi_prefix(2) + [
                BIN_DIR / "rabbit-cactus-mpi",
                tmp / "js_res2", seqfile, res_hal_2,
                "--configFile", cfg_xml,
                "--workDir", res_wd,
                "--shardSubtrees", res_shards,
                "--resume",
                "--maxCores", "8", "--validate",
                "--logFile", res_log_2,
            ],
            env=base_env,
        )
        assert sha256_file(res_hal_2) == ref_sha, "Resumed HAL SHA-256 mismatch!"
        log_txt = res_log_2.read_text()
        assert ("resumedAnc=3" in log_txt or "resumedAnc=4" in log_txt), f"Expected resumedAnc>=3 in resume log, got:\n{log_txt}"
        summary_res = [ln for ln in log_txt.splitlines() if "v10-B10K" in ln]
        print(f"        [OK] --resume checkpoint recovery exact SHA-256! {summary_res[-1] if summary_res else ''}", flush=True)

        # 4. Test --remask (unmasking path) bit-exactness vs single-node
        print("  [4/5] Verifying --remask (kCtrlAssignUnmask) Mode 1A bit-exactness...", flush=True)
        rm_ref = tmp / "remask_ref.hal"
        rm_mpi = tmp / "remask_mpi.hal"
        run_cmd([BIN_DIR / "rabbit-cactus", tmp / "js_rm_ref", seqfile, rm_ref,
                 "--configFile", cfg_xml, "--remask", "--maxCores", "8", "--validate"], env=base_env)
        run_cmd(
            mpi_prefix(2) + [
                BIN_DIR / "rabbit-cactus-mpi", tmp / "js_rm_mpi", seqfile, rm_mpi,
                "--configFile", cfg_xml, "--workDir", tmp / "wd_rm", "--remask", "--maxCores", "8", "--validate"
            ],
            env=base_env,
        )
        assert sha256_file(rm_mpi) == sha256_file(rm_ref), "--remask SHA-256 mismatch!"
        print("        [OK] --remask np=2 == single-node 100% SHA-256 exact!", flush=True)

        # 5. Check zero /dev/shm leaks
        print("  [5/5] Checking /dev/shm hygiene...", flush=True)
        leaked = list(Path("/dev/shm").glob("rc_*"))
        assert not leaked, f"Leaked /dev/shm entries: {leaked}"
        print("        [OK] Zero /dev/shm leaks!", flush=True)
    finally:
        shutil.rmtree(str(tmp), ignore_errors=True)

    print("=== ALL RabbitCactus-MPI v10 E2E Tests PASSED 100%! ===", flush=True)


if __name__ == "__main__":
    main()
