# Rabbit-Cactus (`rabbit-cactus`)

**Zero-Accuracy-Loss (`Mode 1A`) Native C++20 Progressive Engine, Drop-In Accelerator & MPI Cluster Suite for Progressive Cactus (`v4.0.0` / `94b1d5b6`)**

`rabbit-cactus` accelerates Progressive Cactus whole-genome alignment by **`2.70×` on the full 10-bird whole-genome (`11.19 Gbp`, `4,204` chunk-pairs: `17.31 h` $\rightarrow$ `6.41 h`, `2.47×` less CPU energy, `88.77 GiB` Peak RSS)** and **`12.75×–23.05×` on medium multi-species phylogenies (`pilot5` / `pilot2`)** on a single 72-core dual-socket x86 node, and scales across **multi-rank / multi-node MPI clusters (`B10K` 10,000-genome ready via `--shardSubtrees`)** while preserving **100% SHA-256 byte-exact (`Mode 1A`) output equivalence** against upstream Progressive Cactus (`v4.0.0` + `94b1d5b6`).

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
| `dropin/cactus` (`bin/rabbit-cactus`) | `components/engine` (`M3a`) | Native C++20 progressive phylogeny planner, $t=0$ cross-layer DAG scheduler, adaptive `12 × 6T` dual-socket sub-NUMA target-resident `RABBITLASTZ_BATCH_PIPE` scheduler, dual-socket concurrent sibling ancestor reconstruction, `--validate` |
| `bin/rabbit-cactus-mpi` | `components/engine` (`M3b`) | Hybrid MPI + OpenMP progressive engine: `MPI_Win_allocate_shared` node RAM sharing, distributed LPT `Red` + Target-Pinned `BATCH_PIPE` `lastz`, concurrent multi-rank `consolidated`, `--shardSubtrees` clade `.chal` export |
| `dropin/cactus-hal2maf` & `bin/rabbit-cactus-hal2maf-mpi` | `components/chal` (`M2b/M3b`) | Single-process OpenMP & multi-rank MPI `CHAL0001` $\rightarrow$ in-memory `taffy norm/sort` $\rightarrow$ parallel `libdeflate` `BGZF` `.maf.gz` (`MPI_Exscan` + `MPI_File_write_at_all`) |
| `dropin/lastz`, `dropin/alnfill` | `components/lastz` (`M0/M2b`) | Bit-exact AVX-512 `lastz`: L2/L3 cache-tiled `RY`-bucket CSR seed join (`IPC` `0.77` $\rightarrow$ `1.30`, L3 miss `79.9%` $\rightarrow$ `40.8%`), 4-bit nibble-packed `t_cls4` X-drop, 64-bucket dynamic work-stealing `trimIngroups` short-query batch engine (`29.4×`), `RABBITLASTZ_BATCH_PIPE` target server |
| `dropin/Red` (`bin/rabbit-red`) | `components/red` (`M2b`) | Deterministic OpenMP `Red` repeat masker (`SketchMasker::runSeed` parallelized) + `librc_red.a` |
| `dropin/paffy`, `dropin/faffy` | `components/paffy` (`M2b`) | Native PAF/FASTA toolchain + lock-free multi-threaded `rc_paffy_left_align_dechunk_mem` & `rc_paffy_pipeline_mem` (`chain` $\rightarrow$ `tile` $\rightarrow$ `trim` $\rightarrow$ `filter`) |
| `dropin/cactus_consolidated` (`bin/rabbit-consolidated`) | `components/consolidated` (`M2a`) | Lock-free 64-shard `CactusDisk`, $O(1)$ 2-bit `Sequence`, `mmap` parallel PAF parser, `AVX-512` `cPecan`, 256-shard `RecordHolder`, L2-tiled parallel ancestral ML + `mimalloc` |
| `dropin/hal*`, `dropin/taffy`, `bin/chal2hal` | `components/chal` (`M1/M2b`) | Zero-HDF5 `CHAL0001` ZSTD columnar archive (`2.59×` smaller than HDF5), direct `CHAL` reader in `taffy`, and lossless offline `chal2hal` HDF5 converter |

---

## Verified `p3` (`72C` Dual-Socket `Xeon Platinum 8373C`) Benchmark Summary

| Benchmark Workload | Stock Cactus (`v4.0.0` / `94b1d5b6`) | Rabbit-Cactus (`p3`, `72C`) | Speedup | Accuracy & Equivalence (`Mode 1A`) |
| :--- | :---: | :---: | :---: | :--- |
| **`lastz` (`5` real 10-bird `90 Mbp` chunks)** | `2,117.16 s` (`1c`) | `59.10 s` (`1` socket `36T`) / **`29.55 s` (`2`-socket equiv)** | **`35.8×` / `71.7×`** | `100%` PAF SHA-256 exact (`IPC: 0.77 -> 1.30`) |
| **`lastz` `trimIngroups` (`92,614` short records, `91 MB`)** | `217.05 s` (`1t`) | `22.65 s` (`36T`) / **`3.69 s` (`12×6T` node throughput)** | **`9.58×` / `29.4×`** | `100%` PAF SHA-256 exact (`3,685,901 B`) |
| **Full-Genome `Red` (`1.07 GB` `galGal6` chicken)** | `367.80 s` | **`77.29 s` (`36t`)** | **`4.76×`** | `100%` `.msk` & `.rpt` SHA-256 exact |
| **Full-Genome `Anc6` `consolidated` (`3.82 Gbp`, `9.69M` flowers)** | `1,638.34 s` (`24c`) | `496.15 s` (`24c`) / **`374.53 s` (`72c`)** | **`3.30×` / `4.37×`** | `100%` `.c2h`, `.c2h.fa`, `.ref` SHA-256 exact |
| **End-to-End `pilot2` (`4 Mbp` real avian, align + MAF)** | `73.68 s` (`8c` Toil) | **`3.20 s` (`72c` native)** | **`23.05×`** | `100%` `.chal` & `.maf` SHA-256 exact |
| **End-to-End `pilot5` (`5` birds, `4` ancestors, `15 Mbp` `.fa.gz`)** | `143.93 s` (`72c` Toil) | **`11.29 s` (`72c` native)** | **`12.75×`** | `100%` `.chal` & `.maf` SHA-256 exact (`8c == 72c`) |
| **Full 10-Bird Whole-Genome (`11.19 Gbp`, `9` ancestors, `4,204` pairs + MAF)** | `62,307.66 s` (`17.31 h`, `2.92M` core-s)<br>(`61,958.94 s` align + `348.72 s` MAF) | **`23,074.62 s` (`6.41 h`, `1.18M` core-s)**<br>(`22,992.67 s` align + **`81.95 s` MAF**, `88.77 GiB` RSS) | **`2.70×` total** (`2.47×` less CPU)<br>**`4.26×` `hal2maf`** | **`1,065,365,425 == 1,065,365,425`** exact `galGal6` bases in MAF blocks (`10.08 GiB` `CHAL0001`, `0 B` `/dev/shm` left) |

See [docs/ROADMAP.md](docs/ROADMAP.md) for the complete technical design, MPI load-balancing model, and `Step 1–5` roadmap.
