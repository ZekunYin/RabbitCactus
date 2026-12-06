# Rabbit-Cactus (`rabbit-cactus`)

**Zero-Accuracy-Loss (`1A`) Drop-In Acceleration & Supercomputer Suite for Progressive Cactus (`v4.0.0`)**

`rabbit-cactus` is an isolated high-performance comparative genomics engineering track targeting **$\ge 10\times$ single-node speedup** and **multi-node MPI strong scaling** (x86-64 clusters $\rightarrow$ **LineShine / LingKun LX2** ARMv9 `SVE/SME` + `HBM/SDMA` exascale supercomputer) while preserving **100% Progressive Cactus algorithmic accuracy**.

## Quick Usage (Drop-In Mode)

```bash
make -j
export PATH="$PWD/dropin:$PATH"
```

See [docs/ROADMAP.md](docs/ROADMAP.md) for the complete architecture and milestone plan (`M0` $\rightarrow$ `M4`).
