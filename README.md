# Rabbit-Cactus (`rabbit-cactus`)

**Zero-Accuracy-Loss (`Mode 1A`) Native C++20 Progressive Engine, Zero-Copy In-Process `BPAF` Pipeline & Socket-Native MPI Cluster Suite for Progressive Cactus (`v4.0.0` / `94b1d5b6`)**

`rabbit-cactus` (`v4`) accelerates Progressive Cactus whole-genome alignment by **`3.12×` vs stock Cactus v4.0.0 (`17.31 h` → `5.55 h`, `2.69×` less CPU energy, `95.51 GiB` Peak RSS)** and **`2.55×` vs optimized Toil Cactus v4 (`14.15 h` → `5.55 h`)** on the full 10-bird whole-genome (`11.19 Gbp`, `4,250` chunk-pairs), **`12.75×–27.8×` on medium multi-species phylogenies (`pilot5` / `pilot2`)** on a single 72-core dual-socket Xeon node, and scales across **multi-rank / multi-node MPI clusters (`1 Socket = 1 MPI Rank`, P2P barrier-free DAG + cross-rank distributed `BAR`, `B10K` 10,000-genome ready via `--shardSubtrees`)** while preserving **100% operator bit-exact (`Mode 1A`, `cmp == 0`) equivalence** against upstream Progressive Cactus (`v4.0.0` + `94b1d5b6`).

---

## Build & Verification

```bash
# Build single-node native engine + full Toil drop-in suite (zero MPI dependency)
make -j

# Build distributed MPI progressive engine + MPI collective BGZF MAF exporter
make mpi -j

# Run full regression & SHA-256 bit-exactness suite (M0 + M1 + M2a + M2b + M3a + M3b MPI + Dist-BAR)
make test
```

---

## Usage Modes

### 1. Native Single-Node C++20 Engine (Zero Python / Zero Toil / Zero HDF5 / Zero Disk Chunk Files)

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

### 3. Distributed MPI Cluster Mode (`1 Socket = 1 Rank`, P2P Async DAG + Cross-Rank `BAR` + `B10K` Sharding)

```bash
# Dual-socket 72-core nodes (1 MPI rank per socket x 36 threads, MPI_Win_allocate_shared zero-copy genomes)
RC_MPI_DIST_BAR=1 mpirun --map-by socket --bind-to none -np $((2 * NUM_NODES)) ./bin/rabbit-cactus-mpi \
    ./jobstore seqfile.txt output.hal --maxCores 72 --consCores 36 \
    --shardSubtrees ./clade_shards --validate

# Lock-free collective BGZF MAF export via MPI_Exscan + MPI_File_write_at_all
mpirun --map-by socket --bind-to none -np $((2 * NUM_NODES)) ./bin/rabbit-cactus-hal2maf-mpi \
    ./jobstore-maf output.hal output.maf.gz \
    --refGenome galGal6 --noAncestors --outType norm --chunkSize 1000000 --maxCores 72
```

---

## Architecture & Binaries (`v4`)

| Binary / Drop-In | Component | Key `v4` Capabilities |
| :--- | :--- | :--- |
| `dropin/cactus` (`bin/rabbit-cactus`) | `components/engine` (`v4.2/v4.3`) | Barrier-free subproblem async DAG (`(minTreeHeight, minAncIdx, -totalEstHits)` bottom-up priority), physical-socket-aware `consolidated` reservation, zero-copy `RcVirtualGenome` + in-process `librc_lastz → RcBpafBlock → librc_paffy` + `256 MiB` `MAP_SHARED` NUMA companion (`0` disk chunk files, `0` `/dev/shm` files) |
| `bin/rabbit-cactus-mpi` | `components/engine` (`v4.4`) | Socket-native (`1 Socket = 1 Rank`) MPI + OpenMP engine: zero-copy `MpiVirtualGenome` (`MPI_Win_allocate_shared`), cross-wave `globalTargetWarmRank` LPT affinity, barrier-free P2P `MPI_Isend` `dechunkedPieces` routing, cross-rank distributed Stage-A `BAR` (`RC_MPI_DIST_BAR=1`), `--shardSubtrees` |
| `dropin/cactus-hal2maf` & `bin/rabbit-cactus-hal2maf-mpi` | `components/chal` (`M2b/M3b`) | Single-process OpenMP & multi-rank MPI `CHAL0001` → in-memory `taffy norm/sort` → parallel `libdeflate` `BGZF` `.maf.gz` (`MPI_Exscan` + `MPI_File_write_at_all`) |
| `dropin/lastz`, `dropin/alnfill` | `components/lastz` (`v4.1/v4.3`) | Bit-exact AVX-512 `librc_lastz`: adaptive virtual-target L3 tiling (`256 Kbp` super-tiles / `16 Kbp` L2 sub-binning), 14-instruction AVX-512 tight upper-bound X-drop + dual-64B-cacheline `t_cls` software prefetch, **`Q_cat` Unified 64B-Aligned `NUL`-Separated Stream Engine** (`32,768` contigs/batch), parallel `gapped_extend` + binary `RcBpafBlock` output |
| `dropin/Red` (`bin/rabbit-red`) | `components/red` (`M2b`) | Deterministic OpenMP `Red` repeat masker (`SketchMasker::runSeed` parallelized) + `librc_red.a` |
| `dropin/paffy`, `dropin/faffy` | `components/paffy` (`v4.3`) | Native PAF/FASTA toolchain + zero-ASCII binary `rc_paffy_left_align_dechunk_bpaf` & `rc_paffy_pipeline_mem` (`chain → tile → trim → filter`) |
| `dropin/cactus_consolidated` (`bin/rabbit-consolidated`) | `components/consolidated` (`v4.2/v4.4`) | Lock-free 64-shard `CactusDisk`, `O(1)` 2-bit `Sequence`, two-stage flattened `(Flower, End)` & `cPecan` inner-task OpenMP `BAR` (`2.22×` faster than `v3`), cross-rank `RC_BAR_WORKER_MODE` worker execution, L2-tiled parallel ancestral ML + `mimalloc` |
| `dropin/hal*`, `dropin/taffy`, `bin/chal2hal` | `components/chal` (`M1/M2b`) | Zero-HDF5 `CHAL0001` ZSTD columnar archive (`2.59×` smaller than HDF5), direct `CHAL` reader in `taffy`, and lossless offline `chal2hal` HDF5 converter |

---

## Verified `p3` (`72C` Dual-Socket `Xeon Platinum 8373C`) Benchmark Summary

| Benchmark Workload | Stock Cactus (`v4.0.0` / `94b1d5b6`) | Rabbit-Cactus `v4` (`p3`, `72C`) | Speedup | Accuracy & Equivalence (`Mode 1A`) |
| :--- | :---: | :---: | :---: | :--- |
| **`lastz` single-chrom (`galGal6_0 vs cotJap2_0`, `90M × 90M`, `--step=1`)** | `~540 s` (`1c` stock) / `27.62 s` (`36T` `v3`) | **`12.66 s` (`36T` 1 socket)** / **`6.33 s` (`2`-socket equiv)** | **`2.18×` vs `v3`** (`>42×` vs `1c`) | `100%` byte-exact (`cmp == 0`) |
| **`lastz` `trimIngroups` (`98,191` short records, `101 MB`, `--step=1`)** | `217.05 s` (`1t`) / `22.65 s` (`36T` `v3`) | **`4.38 s` (`36T` `Q_cat` stream)** / **`2.19 s` (`2`-socket equiv)** | **`5.17×` vs `v3`** (`49.6×` vs `1t`) | `100%` byte-exact (`cmp == 0`, `1,852,657 B`) |
| **`lastz + paffy` multi-scaffold (`396 × 943`, `--step=4`, in-process BPAF)** | `186.10 s` (`1T` ref) | **`7.25 s` (`36T` 1 socket)** (`0.06 s` `dechunk_bpaf`) | **`25.66×`** (`1` socket) | `100%` byte-exact (`cmp == 0`) |
| **Full-Genome `Red` (`1.07 GB` `galGal6` chicken)** | `367.80 s` | **`77.29 s` (`36t`)** | **`4.76×`** | `100%` `.msk` & `.rpt` SHA-256 exact |
| **Full-Genome `Anc6` `BAR` (`3.82 Gbp`, `9.69M` flowers)** | `1,419.0 s` (`24c` stock) / `182.98 s` (`72c` `v3`) | **`82.41 s` (`72c` 2-stage flat OpenMP)** | **`17.2×` vs stock** (`2.22×` vs `v3`) | `100%` `.c2h`, `.c2h.fa`, `.ref` SHA-256 exact |
| **End-to-End `pilot2` (`4 Mbp` real avian, align + MAF)** | `73.68 s` (`8c` Toil) | **`2.58 s` (`2R×36T` MPI Dist-BAR)** / `3.20 s` (single-node) | **`28.57×`** | `100%` `.chal` & `.maf` SHA-256 exact (`sn == mpi2 == dbar2`) |
| **End-to-End `pilot5` (`5` birds, `4` ancestors, `15 Mbp` `.fa.gz`)** | `143.93 s` (`72c` Toil) | **`11.29 s` (`72c` native)** | **`12.75×`** | `100%` `.chal` & `.maf` SHA-256 exact (`8c == 72c`) |
| **Full 10-Bird Whole-Genome (`11.19 Gbp`, `9` ancestors, `4,250` pairs + MAF)** | `62,307.66 s` (`17.31 h`, `2.92M` core-s) stock<br>`50,932.34 s` (`14.15 h`, `2.38M` core-s) opt-Toil | **`19,981.97 s` (`5.55 h`, `1.08M` core-s)**<br>(`19,884.00 s` align + **`97.97 s` MAF**, `95.51 GiB` RSS; Level-0 3-ancestors **`2.21×` faster** than `v3`) | **`3.12×` vs stock** (`2.69×` less CPU)<br>**`2.55×` vs opt-Toil**<br>**`1.16×` (`-51.5 min`) vs `v3`** | **`1,065,365,425 == 1,065,365,425`** exact `galGal6` bases in MAF blocks (`10.082 GiB` `CHAL0001`, `0 B` `/dev/shm` left) |

See [docs/ROADMAP.md](docs/ROADMAP.md) for the complete `v4` technical design, hardware compute-floor proof (`99.49%` pure AVX-512 cycles), and multi-node MPI / `Mode 1B` scaling roadmap.
