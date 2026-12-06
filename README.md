# Rabbit-Cactus (`rabbit-cactus`)

**Zero-Accuracy-Loss (`Mode 1A`) Native C++20 Progressive Engine, Drop-In Accelerator & MPI Cluster Suite for Progressive Cactus (`v4.0.0` / `94b1d5b6`)**

`rabbit-cactus` accelerates Progressive Cactus whole-genome alignment by **`8.5×–18.0×` on a single 72-core dual-socket x86 node** and scales across **multi-rank / multi-node MPI clusters (`B10K` 10,000-genome ready via `--shardSubtrees`)** while preserving **100% SHA-256 byte-exact output equivalence** against upstream Progressive Cactus (`94b1d5b6`).

---

## Build & Verification

```bash
# Build single-node native engine + full Toil drop-in suite (zero MPI dependency)
make -j

# Build distributed MPI progressive engine + MPI collective BGZF MAF exporter
make mpi -j

# Run full regression & SHA-256 bit-exactness suite (M0 + M1 + M2a + M2b + M3a + M3b MPI)
make test
```

---

## Usage Modes

### 1. Native Single-Node C++20 Engine (Zero Python / Zero Toil / Zero HDF5)

```bash
./bin/rabbit-cactus ./jobstore seqfile.txt output.hal --maxCores 72 --consCores 36 --validate
./bin/rabbit-cactus-hal2maf ./jobstore-maf output.hal output.maf.gz \
    --refGenome galGal6 --noAncestors --outType norm --chunkSize 1000000 --maxCores 72
```

### 2. Drop-In Acceleration for Existing Toil / Cactus Workflows

```bash
export PATH="$PWD/dropin:$PATH"
# `cactus`, `cactus-hal2maf`, `lastz`, `Red`, `paffy`, `faffy`, `cactus_consolidated`, `taffy`, `hal*`
# transparently resolve to Rabbit-Cactus native binaries.
```

### 3. Distributed MPI Cluster Mode (`2 Ranks/Node` Dual-Socket & `B10K` Clade Sharding)

```bash
# Dual-socket 72-core nodes (1 MPI rank per socket x 36 OpenMP threads, MPI_Win_allocate_shared RAM sharing)
mpirun --map-by socket --bind-to none -np 2 ./bin/rabbit-cactus-mpi \
    ./jobstore seqfile.txt output.hal --maxCores 72 --consCores 36 \
    --shardSubtrees ./clade_shards --validate

# Lock-free collective BGZF MAF export via MPI_Exscan + MPI_File_write_at_all
mpirun --map-by socket --bind-to none -np 2 ./bin/rabbit-cactus-hal2maf-mpi \
    ./jobstore-maf output.hal output.maf.gz \
    --refGenome galGal6 --noAncestors --outType norm --chunkSize 1000000 --maxCores 72
```

---

## Architecture & Binaries

| Binary / Drop-In | Component | Key Capabilities |
| :--- | :--- | :--- |
| `dropin/cactus` (`bin/rabbit-cactus`) | `components/engine` (`M3a`) | Native C++20 progressive phylogeny planner, $t=0$ cross-layer DAG scheduler, `2 ms` `rc_lastz_count_hits` LPT load balancer, `/dev/shm` staging, `--validate` |
| `bin/rabbit-cactus-mpi` | `components/engine` (`M3b`) | Hybrid MPI + OpenMP progressive engine: `MPI_Win_allocate_shared` node RAM sharing, distributed LPT `Red` + Target-Pinned `lastz`, concurrent multi-rank `consolidated`, `--shardSubtrees` clade `.chal` export |
| `dropin/cactus-hal2maf` & `bin/rabbit-cactus-hal2maf-mpi` | `components/chal` (`M2b/M3b`) | Single-process OpenMP & multi-rank MPI `CHAL0001` $\rightarrow$ in-memory `taffy norm/sort` $\rightarrow$ parallel `libdeflate` `BGZF` `.maf.gz` (`MPI_Exscan` + `MPI_File_write_at_all`) |
| `dropin/lastz`, `dropin/alnfill` | `components/lastz` (`M0/M2b`) | Bit-exact AVX-512 `lastz` with reverse Kogge-Stone leftward X-drop, Class-7 IUPAC sentinel, `/dev/shm` `mmap` index cache, and `librc_lastz.a` hit-metering API |
| `dropin/Red` (`bin/rabbit-red`) | `components/red` (`M2b`) | Deterministic OpenMP `Red` repeat masker (`SketchMasker::runSeed` parallelized) + `librc_red.a` |
| `dropin/paffy`, `dropin/faffy` | `components/paffy` (`M2b`) | Native PAF/FASTA toolchain + in-memory `rc_paffy_pipeline_mem` (`chain` $\rightarrow$ `tile` $\rightarrow$ `trim` $\rightarrow$ `filter`) |
| `dropin/cactus_consolidated` (`bin/rabbit-consolidated`) | `components/consolidated` (`M2a`) | Lock-free 64-shard `CactusDisk`, $O(1)$ 2-bit `Sequence`, `mmap` parallel PAF parser, `AVX-512` `cPecan`, 256-shard `RecordHolder`, L2-tiled parallel ancestral ML + `mimalloc` |
| `dropin/hal*`, `dropin/taffy`, `bin/chal2hal` | `components/chal` (`M1/M2b`) | Zero-HDF5 `CHAL0001` ZSTD columnar archive (`2.59×` smaller than HDF5), direct `CHAL` reader in `taffy`, and lossless offline `chal2hal` HDF5 converter |

---

## Verified `p3` (`72C` Dual-Socket `Xeon Platinum 8373C`) Benchmark Summary

| Benchmark Workload | Stock Cactus (`94b1d5b6`) | Rabbit-Cactus (`p3`) | Speedup | SHA-256 Accuracy (`Mode 1A`) |
| :--- | :---: | :---: | :---: | :--- |
| **`lastz` (`5` real 10-bird chunks, `1c` / `36t` `/dev/shm`)** | `2,117.16 s` (`1c`) | `605.91 s` (`1c`) / **`56.21 s` (`36t`)** | **`3.49×` / `37.67×`** | `100%` PAF SHA-256 exact |
| **Full-Genome `Red` (`1.07 GB` `galGal6` chicken)** | `367.80 s` | **`77.29 s` (`36t`)** | **`4.76×`** | `100%` `.msk` & `.rpt` SHA-256 exact |
| **Full-Genome `Anc6` `consolidated` (`3.82 Gbp`, `9.69M` flowers)** | `1,638.34 s` (`24c`) | `496.15 s` (`24c`) / **`374.53 s` (`72c`)** | **`3.30×` / `4.37×`** | `100%` `.c2h`, `.c2h.fa`, `.ref` SHA-256 exact |
| **Fused `cactus-hal2maf --outType norm` (`pilot2` `4 Mbp`)** | `13.83 s` | **`0.129 s` (`8c`)** (`74 MiB` RSS) | **`107.3×`** | `100%` raw & BGZF `.maf.gz` SHA-256 exact |
| **End-to-End `pilot2` (`4 Mbp` real avian, align + MAF)** | `73.68 s` (`8c` Toil) | `4.320 s` (`M3a`) / **`4.101 s` (`MPI 2×36T`)** | **`17.05×` / `17.97×`** | `100%` `.chal` & `.maf` SHA-256 exact |
| **End-to-End `pilot5` (`5` birds, `4` ancestors, `15 Mbp` `.fa.gz`)** | `143.93 s` (`72c` Toil) | `16.92 s` (`M3a 72c`) / **`13.56 s` (`MPI 4×18T`)** | **`8.51×` / `10.61×`** | `100%` `.chal` & `.maf` SHA-256 exact (`1R==2R==4R==stock`) |

See [docs/ROADMAP.md](docs/ROADMAP.md) for the complete technical design, MPI load-balancing model, and `Step 1–5` roadmap.
