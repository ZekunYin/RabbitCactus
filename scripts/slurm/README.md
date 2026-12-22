# RabbitCactus-MPI Production Slurm Templates (Phase 3.2 MTBF Fault-Tolerance)

Zero-overhead checkpoint/resume Slurm templates tailored for 10–10,000 genome runs across **nc-e**, **BSCC-M8**, and **BSCC-M9**.

## Templates

| Script | Cluster | Hardware / Partitions | Default Rank Layout |
|---|---|---|---|
| `run_b10k_nce.sbatch` | **nc-e** | `v5_192`: 719 nodes × 48C (2× Xeon 8163, 187 GiB, no-SMT) | 1 rank/node × 48C |
| `run_b10k_bscc_m8.sbatch` | **BSCC-M8** | `amd_m8_768` (192C/768 GiB), `amd_9755-m83` (256C/768 GiB), `amd_9755-m8` (256C/1024 GiB) | 2 ranks/node × 96C |
| `run_b10k_bscc_m9.sbatch` | **BSCC-M9** | `amd_m9_768`: 597 nodes × 256C / 768 GiB | 2 ranks/node × 128C |
| `mtbf_resume_guard.sh` | Any Slurm | Outer `--dependency=afternotok` chain or `--watch` resubmitter | Works with any template above |

## Built-In Fault-Tolerance Guarantees (Zero Runtime Overhead)

1. **Atomic Per-Ancestor Checkpoints (`--resume`)**: Every ancestor atomically commits its `.chal` shard (and optional `.c2h` files) via `tmp -> rename` before writing `ckpt/<anc>.done`. On restart after a node failure or `SIGKILL`:
   - Committed ancestors are skipped in `O(N)` startup time (`< 1s` even for 10,000 genomes).
   - Retired leaves already garbage-collected by `onGcEvent` are skipped without re-preprocessing.
   - Stale `.tmp.*` files, partial `paf/<anc>/` shards, and uncommitted `earlyRef` FASTAs from interrupted ancestors are purged automatically before workers launch.
   - Final monolithic HAL (when `MONOLITHIC_HAL=1`) and `manifest.toc.zst` are both committed atomically via `tmp -> rename`.
2. **Sharded B10K Output by Default (`--shardSubtrees --noMonolithicHal`)**: Avoids serial monolithic HAL export and writes `manifest.toc.zst` so `rabbit-cactus-hal2maf-mpi` opens all `9,999` subtrees with a single shared-FS `open()` + `MPI_Bcast`.
3. **Node-Local `/dev/shm` Hygiene**: Every template runs a lightweight `srun --ntasks-per-node=1` pre-launch and `EXIT` trap sweep removing stale `/dev/shm/rc_mpi_tmp_*` directories that could survive an uncatchable `SIGKILL` crash.
4. **Automatic Scale Guardrails**:
   - Enables `--dedicatedCoord` automatically at `>= 64` ranks (`DEDICATED_COORD=auto|0|1`).
   - Enforces per-node `consolidated` RAM admission (`RC_MPI_CONS_MEM_GIB=180`).

## Usage Examples

### 1. Standard Resumable Submission (with Slurm `--requeue`)
```bash
sbatch -N 32 \
  --export=ALL,SEQFILE=/path/to/birds.seq,OUTROOT=/path/to/run_dir,REF_GENOME=galGal6 \
  scripts/slurm/run_b10k_nce.sbatch
```

### 2. Multi-Window / No-Requeue Cluster via `mtbf_resume_guard.sh`
```bash
# Fire-and-forget 4-attempt Slurm afternotok dependency chain:
./scripts/slurm/mtbf_resume_guard.sh --chain 4 \
  scripts/slurm/run_b10k_bscc_m8.sbatch \
  -p amd_m8_768 -N 32 --ntasks-per-node=2 -c 96 \
  --export=ALL,SEQFILE=/path/to/birds.seq,OUTROOT=/path/to/run_dir,REF_GENOME=galGal6,MAF_PER_CHROM=1
```

### 3. Local Fault-Injection Self-Test
```bash
python3 tests/test_phase3_fault_resume.py
```
