# Rabbit-Cactus (`rabbit-cactus`)

**Zero-Accuracy-Loss (`1A`) Drop-In Acceleration & Supercomputer Suite for Progressive Cactus (`v4.0.0`)**

`rabbit-cactus` is an isolated high-performance comparative genomics engineering track targeting **$\ge 10\times$ single-node speedup** and **multi-node MPI strong scaling** (x86-64 clusters $\rightarrow$ **LineShine / LingKun LX2** ARMv9 `SVE/SME` + `HBM/SDMA` exascale supercomputer) while preserving **100% Progressive Cactus algorithmic accuracy**.

## Quick Usage (Drop-In Mode)

```bash
make -j
export PATH="$PWD/dropin:$PATH"
```

## Drop-In Binaries & Tools

| Drop-In / Binary | Component | Description |
| :--- | :--- | :--- |
| `dropin/lastz`, `dropin/alnfill` | `components/lastz` (`M0`) | Bit-exact AVX-512 / VNNI `lastz` replacement with reverse Kogge-Stone leftward X-drop, Class-7 IUPAC sentinel, persistent thread pool, and `/dev/shm` shared `mmap` index cache |
| `dropin/cactus_consolidated` (`bin/rabbit-consolidated`) | `components/consolidated` (`M2a`) | Bit-exact `cactus_consolidated` replacement with lock-free 64-shard `CactusDisk` / $O(1)$ 2-bit `Sequence`, zero-temp-file `mmap` parallel PAF ingestion, `AVX-512` `cPecan` + zero-`stSet` `ProgressiveMsa`, 256-shard `RecordHolder`, and L2-tiled OpenMP parallel Felsenstein ancestral ML |
| `dropin/halAppendCactusSubtree` | `components/chal` (`M1`) | Zero-HDF5 parallel `.c2h` + `.fa` $\rightarrow$ `.chal` columnar subtree builder & incremental appender |
| `dropin/halAppendSubtree` | `components/chal` (`M1`) | Zero-HDF5 `.chal` subtree stitcher (`--merge` & `--bridgeFile`) for `cactus-prepare` workflows |
| `dropin/hal2maf` (`bin/chal2maf`) | `components/chal` (`M1`) | OpenMP 3-phase parallel Interval-Run `.maf` exporter (`100%` byte-identical to stock `hal2maf`) |
| `dropin/halStats`, `dropin/halSetMetadata`, `dropin/hal2fasta` | `components/chal` (`M1`) | Sub-millisecond TOC metadata/sequence inspection & FASTA export (with automatic transparent delegation to stock binaries on legacy HDF5 `.hal` inputs) |
| `bin/chal2hal` | `components/chal` (`M1`) | Standalone offline lossless `.chal` $\rightarrow$ official HDF5 `.hal` converter (`halValidate`-clean) |

See [docs/ROADMAP.md](docs/ROADMAP.md) for the complete architecture and milestone plan (`M0` $\rightarrow$ `M4`).
