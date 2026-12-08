# Rabbit-Cactus (`rabbit-cactus`)

**Zero-Accuracy-Loss (`Mode 1A`) Native C++20 Progressive Engine, Zero-Copy In-Process `BPAF` Pipeline & Socket-Native MPI Cluster Suite for Progressive Cactus (`v4.0.0` / `94b1d5b6`)**

`rabbit-cactus` (`v5`) accelerates Progressive Cactus whole-genome alignment by **`4.19×` vs stock Cactus v4.0.0 (`17.31 h` → `4.134 h` / `14,883.69 s`, `89.64 GiB` Peak RSS)**, **`3.42×` vs optimized Toil Cactus v4 (`14.15 h` → `4.134 h`)**, and **`1.34×` (`-85.0 min`) vs Rabbit-Cactus `v4` (`5.551 h` → `4.134 h`)** on the full 10-bird whole-genome (`11.19 Gbp`, `4,250` chunk-pairs) on a single 72-core (`144` SMT threads) dual-socket Xeon node — with **100% bit-for-bit SHA-256 identical `10.082 GiB` `.hal` (`04bc9363...`) and `2.521 GiB` `.maf.gz` (`c6719ae1...`)** — and scales across **multi-rank / multi-node MPI clusters (`1 Socket = 1 MPI Rank`, P2P barrier-free DAG + cross-rank distributed `BAR`, `B10K` 10,000-genome ready via `--shardSubtrees`)** while preserving **100% operator bit-exact (`Mode 1A`, `cmp == 0`) equivalence** against upstream Progressive Cactus (`v4.0.0` + `94b1d5b6`).

---

## Build & Verification

```bash
# Build single-node native engine + full Toil drop-in suite (auto-detects GCC 14 + AVX-512)
make -j

# Profile-Guided Optimization (PGO + LTO + 512-bit ZMM tuning) build for peak throughput
make pgo -j

# Build distributed MPI progressive engine + MPI collective BGZF MAF exporter
make mpi -j

# Run full regression & SHA-256 bit-exactness suite (M0 + M1 + M2a + M2b + M3a + M3b MPI + Dist-BAR)
make test
```

---

## Usage Modes

### 1. Native Single-Node C++20 Engine (Zero Python / Zero Toil / Zero HDF5 / Zero Disk Chunk Files)

```bash
./bin/rabbit-cactus ./jobstore seqfile.txt output.hal --maxCores 72 --consCores 72 --validate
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

## Architecture & Binaries (`v5`)

| Binary / Drop-In | Component | Key `v5` Capabilities |
| :--- | :--- | :--- |
| `dropin/cactus` (`bin/rabbit-cactus`) | `components/engine` (`v4/v5`) | Barrier-free subproblem async DAG, **topology-aware dual `36T-SMT` half-socket workers sharing 1 read-only `896 MiB` `MAP_SHARED` target index arena in L3** (`4` workers across `144` SMT threads + solo `72T-SMT` widening), **two-phase elastic `CAF → BAR` core lease** (`CAF` overlaps `144T` `LASTZ`; `BAR` dynamically leases `36C` or expands to full-node `72C` when `LASTZ` drains), zero disk chunk files & zero `/dev/shm` files |
| `bin/rabbit-cactus-mpi` | `components/engine` (`v4.4`) | Socket-native (`1 Socket = 1 Rank`) MPI + OpenMP engine: zero-copy `MpiVirtualGenome` (`MPI_Win_allocate_shared`), cross-wave `globalTargetWarmRank` LPT affinity, barrier-free P2P `MPI_Isend` `dechunkedPieces` routing, cross-rank distributed Stage-A `BAR` (`RC_MPI_DIST_BAR=1`), `--shardSubtrees` |
| `dropin/cactus-hal2maf` & `bin/rabbit-cactus-hal2maf-mpi` | `components/chal` (`M2b/M3b`) | Single-process OpenMP & multi-rank MPI `CHAL0001` → in-memory `taffy norm/sort` → parallel `libdeflate` `BGZF` `.maf.gz` (`MPI_Exscan` + `MPI_File_write_at_all`) |
| `dropin/lastz`, `dropin/alnfill` | `components/lastz` (`v4/v5`) | Bit-exact AVX-512 `librc_lastz` (`128T` pool, `make pgo`): **full-chunk (`<= 226 Mbp`) single-pass L3 retention** (`16 Kbp` L2 sub-binning + `oldDiagEnd`-first short-circuit), **64B write-combining non-temporal `_mm512_stream_si512` (`vmovntdq`) outbox scatter** (zero L3 eviction of `t_cls4`), **2-level `_MM_HINT_T1 + _MM_HINT_T0` X-drop prefetch**, `Q_cat` stream engine (`32,768` contigs/batch), binary `RcBpafBlock` output |
| `dropin/Red` (`bin/rabbit-red`) | `components/red` (`M2b`) | Deterministic OpenMP `Red` repeat masker (`SketchMasker::runSeed` parallelized) + `librc_red.a` |
| `dropin/paffy`, `dropin/faffy` | `components/paffy` (`v4/v5`) | Native PAF/FASTA toolchain + zero-ASCII `rc_paffy_left_align_dechunk_bpaf` + **OpenMP parallel integer sweep-line `rc_paffy_chain_parallel`** + **in-memory `rc_paffy_invert_mem`, `rc_paffy_trim_ingroups_extract_mem`, and `rc_paffy_trim_outgroups_upconvert_mem`** (zero intermediate PAF/BED/FASTA files or subprocesses) |
| `dropin/cactus_consolidated` (`bin/rabbit-consolidated`) | `components/consolidated` (`v4/v5`) | Lock-free 64-shard `CactusDisk`, `O(1)` 2-bit `Sequence`, two-stage flattened OpenMP `BAR` + `rc_elastic_bar_affinity` dynamic `libgomp` widening, **OpenMP parallel deterministic `CAF` (`printThreadSetStatistics`, `stPinchThreadSet_sortBlockSegments`, contiguous `megablocks`) & `Reference` (`RootNestedCopyTask` + dynamic root ML)** + `mimalloc` |
| `dropin/hal*`, `dropin/taffy`, `bin/chal2hal` | `components/chal` (`M1/M2b`) | Zero-HDF5 `CHAL0001` ZSTD columnar archive (`2.59×` smaller than HDF5), direct `CHAL` reader in `taffy`, and lossless offline `chal2hal` HDF5 converter |

---

## Verified `p3` (`72C / 144T-SMT` Dual-Socket `Xeon Platinum 8373C`) Benchmark Summary

| Benchmark Workload | Stock Cactus (`v4.0.0` / `94b1d5b6`) | Rabbit-Cactus `v4` (`72C`) | Rabbit-Cactus `v5` (`72C / 144T-SMT`, `PGO`) | Speedup (`v5`) | Accuracy & Equivalence (`Mode 1A`) |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`lastz` ancestral pair (`aquChr2 vs Anc3`, `100M × 100M`, `--step=1`, `4.44B` hits)** | `810.78 s` (`1c` stock) | `14.00 s` (`36T` 1 socket) | **`8.02 s/pair` (`2×36T-SMT` 1 socket)** (`4.01 s/pair` 2-socket) | **`1.75×` vs `v4`** (`101×`/socket vs `1c`) | `100%` SHA-256 exact (`6f08a74b5af7f262...`) |
| **`lastz` `trimIngroups` (`98,191` short records, `101 MB`, `--step=1`)** | `217.05 s` (`1t`) | `4.38 s` (`36T` `Q_cat`) | **`< 3.5 s` (`Q_cat` + in-mem `paffy`)** | **`> 60×` vs `1t`** | `100%` byte-exact (`cmp == 0`, `1,852,657 B`) |
| **Full-Genome `Red` (`1.07 GB` `galGal6` chicken)** | `367.80 s` | `77.29 s` (`36t`) | **`77.29 s` (`36t`)** | **`4.76×`** | `100%` `.msk` & `.rpt` SHA-256 exact |
| **Full-Genome `Anc6` `BAR` (`3.82 Gbp`, `9.69M` flowers)** | `1,419.0 s` (`24c` stock) | `82.41 s` (`72c` flat OpenMP) | **`82.41 s` (`72c` elastic lease)** | **`17.2×` vs stock** | `100%` `.c2h`, `.c2h.fa`, `.ref` SHA-256 exact |
| **End-to-End `pilot2` (`4 Mbp` real avian, align + MAF)** | `73.68 s` (`8c` Toil) | `2.58 s` (`2R×36T` MPI Dist-BAR) | **`2.58 s` (`2R×36T` MPI Dist-BAR)** | **`28.57×`** | `100%` `.chal` & `.maf` SHA-256 exact (`sn == mpi2 == dbar2`) |
| **Full 10-Bird Whole-Genome (`11.19 Gbp`, `9` ancestors, `4,250` pairs + MAF)** | `62,307.66 s` (`17.31 h`) stock<br>`50,932.34 s` (`14.15 h`) opt-Toil | `19,981.97 s` (`5.551 h`, `95.51 GiB` RSS) | **`14,883.69 s` (`4.134 h`, `89.64 GiB` RSS)**<br>(`14,796.00 s` align + **`87.69 s` MAF**) | **`4.19×` vs stock**<br>**`3.42×` vs opt-Toil**<br>**`1.34×` (`-85.0 min`) vs `v4`** | **`100%` bit-for-bit SHA-256 identical** `10.082 GiB` `.hal` (`04bc9363...`) & `2.521 GiB` `.maf.gz` (`c6719ae1...`); **`1,065,365,425 == 1,065,365,425`** `galGal6` bases |

See [docs/ROADMAP.md](docs/ROADMAP.md) for the complete `v4 → v5` microarchitectural design, `100%` SHA-256 bit-exact equivalence verification, and multi-node MPI scaling roadmap.
