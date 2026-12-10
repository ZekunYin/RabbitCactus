# P3-e Investigation: Ancestor Sequence Early Release (`bottomUpRootParallel` vs `topDown + c2h + dump_halfa`)

## 1. Objective & Mode 1A Invariant Constraints

This study quantitatively evaluates whether releasing an ancestor's reference FASTA (`<event>.ref.fa`) immediately after `bottomUpNoDb(root)` — overlapping downstream `HitMeter` + `LASTZ` parent-pair preparation against `topDown + c2h + printFastaSequences` — can reduce critical-path makespan without altering `RcVirtualGenome` chunk boundaries or any Mode 1A HAL/MAF bytes.

**Hard Mode 1A / CHAL Invariants Verified by Source Audit:**
1. **Global contig & cap ordering (`components/chal/chal_c2h_builder.cpp`, `cactus/hal/impl/hal.c`, `cactus/reference/impl/getReferenceSequences.c`)**:
   - `getReferenceSequences()` emits root `Sequence` records in `flower_getSequenceIterator(root)` order (`!sequence_isTrivialSequence(seq) && length > 0`).
   - `makeHalFormatNoDb()` and `chal_c2h_builder` (`halAppendCactusSubtree`) require complete global cap ordering (`0 .. numCaps-1`) and full `.c2h` + `.c2h.fa` files before assembling an ancestor's subtree into the output `.chal`.
2. **Virtual chunking (`components/engine/rc_dag_scheduler.cpp`, `RcVirtualGenome`)**:
   - `RcVirtualGenome` splits each ancestor's `.ref.fa` deterministically into `config.chunkSize` (`90 Mbp` default) chunks strictly in `.ref.fa` contig order (`sequence_getHeader` / `cactusMisc_nameToString` order). Chunk boundaries and chunk names depend on the complete `.ref.fa` contig sequence list, so **early contig-by-contig streaming** before `bottomUpNoDb(root)` completes would alter chunk boundaries or require dynamic chunking (violating Mode 1A invariance).
3. **`bottomUpNoDb(root)` RNG & global cap indexing (`cactus/reference/impl/addReferenceCoordinates.c`, `cactus_consolidated.c`)**:
   - `bottomUpNoDb` on the root flower is seeded deterministically (`st_randomSeed(flower_getName(flower))`) and iterates sequentially across `0 .. numCaps-1` (`nonTrivialSeqIndex` / `trivialSeqIndex`), resolving ML base ambiguities via `st_random()`. Thus the full root `Sequence` strings are finalized only when `bottomUpNoDb(root)` returns.

---

## 2. Empirical Sub-Phase Timing Measurements (`RC_CONS_TIMING=1`)

Using fine-grained phase timers added in `cactus/pipeline/cactus_consolidated.c`, we measured the exact breakdown of `Reference` (`ref_*`) and `C2H/FASTA` (`c2h_*`) phases on two local benchmarks (`AMD Ryzen 9 7950X3D`, `16C/32T`, `--threads 16`):

### 2.1 `order_mini` (`Anc6`, 5 avian species, 20 MB subset)
| Phase / Sub-Phase | Wall Time (`s`) | Share of `Ref+c2h` | Notes |
|---|---:|---:|---|
| `ref_make` (`cactus_make_reference`) | `0.004` | `4.7%` | Parallel per-flower matching/ordering |
| `ref_bu_layers` (`doBottomUpTraversal`) | `0.002` | `2.4%` | Parallel bottom-up across nested flowers |
| **`ref_bu_root` (`bottomUpNoDb(root)`)** | **`0.054`** | **`63.5%`** | Serial root base assembly (`st_random` ML) |
| `ref_td` (`topDown`) | `0.003` | `3.5%` | Parallel top-down cap coordinates |
| `c2h_layers` (`doBottomUpTraversal(callHalFn)`) | `0.001` | `1.2%` | Parallel nested flower `.c2h` serialization |
| `c2h_root` (`makeHalFormatNoDb(root)`) | `0.004` | `4.7%` | Serial root `.c2h` flush |
| `c2h_halfa` (`printFastaSequences`) | `0.012` | `14.1%` | Sequence FASTA dump for HAL |
| `c2h_refseq` (`getReferenceSequences`) | `0.004` | `4.7%` | Reference `.ref.fa` dump |
| **Total `Ref + c2h`** | **`0.085`** | `100.0%` | (`total_wall_s = 0.595s`) |
| **Post-`bottomUpNoDb(root)` overlap window (`ref_td + c2h_layers + c2h_root + c2h_halfa`)** | **`0.020`** | **`23.5%`** | Can overlap parent `LASTZ` once `.ref.fa` is flushed |

### 2.2 `BIRD` (`364,680` CIGAR-rich PAF lines, `2.31M` blocks, `280 Mbp`, 4 species `Anc1`)
| Phase / Sub-Phase | Wall Time (`s`) | CPU Time (`s`) | Avg Cores | Share of `Ref+c2h` |
|---|---:|---:|---:|---:|
| `ref_make` (`cactus_make_reference`) | `5.005` | — | — | `25.2%` |
| `ref_bu_layers` (`doBottomUpTraversal`) | `0.922` | — | — | `4.6%` |
| **`ref_bu_root` (`bottomUpNoDb(root)`)** | **`5.193`** | — | **~1.0** | **`26.1%`** |
| `ref_td` (`topDown`) | `2.151` | — | — | `10.8%` |
| *Subtotal `ref_wall_s` (incl. misc overhead)* | *`14.042`* | *`72.531`* | *`5.17`* | *`70.6%`* |
| `c2h_layers` (`doBottomUpTraversal(callHalFn)`) | `1.000` | — | — | `5.0%` |
| `c2h_root` (`makeHalFormatNoDb(root)`) | `4.641` | — | ~1.0 | `23.3%` |
| `c2h_halfa` (`printFastaSequences`) | `0.171` | — | ~1.0 | `0.9%` |
| `c2h_refseq` (`getReferenceSequences`) | `0.036` | — | ~1.0 | `0.2%` |
| *Subtotal `c2h_wall_s`* | *`5.848`* | *`23.788`* | *`4.07`* | *`29.4%`* |
| **Total `Ref + c2h`** | **`19.890`** | **`96.319`** | **`4.84`** | `100.0%` |
| **Post-`bottomUpNoDb(root)` overlap window (`ref_td + c2h_layers + c2h_root + c2h_halfa`)** | **`7.963`** | — | — | **`40.0%`** |

### 2.3 Extrapolation to Full 10-Bird (`p3`, `72C/144T`, 5-Ancestor Critical Spine)
From `docs/baseline_v5.md` (`Anc6` whole-genome `72T` profile):
- `Ref` = `76.74 s`, `c2h` = `30.75 s` (`Ref + c2h = 107.49 s`, ~`7.4` avg cores).
- Applying the measured `BIRD` ratio (`40.0%` of `Ref + c2h` occurs after `bottomUpNoDb(root)` completes, i.e., `topDown` ~`11 s` + `c2h` ~`30 s` = **`~41 s` per ancestor**):
  - Across the 4 non-root critical-spine ancestors that feed downstream `LASTZ` waves (`Anc8 -> Anc7 -> Anc5 -> Anc2`), **`4 x ~35–45 s = ~140–180 s`** of `topDown + c2h + c2h.fa` work lies strictly after `.ref.fa` sequence generation.
  - Because `Anc0` (root) has no downstream `LASTZ` consumers, early `.ref.fa` release offers `0 s` overlap on `Anc0`.

---

## 3. Feasibility, Core-Contention Tradeoff, and Verdict

1. **Why streaming individual contigs before `bottomUpNoDb(root)` finishes is rejected**:
   - Root `Sequence` contigs and global `nonTrivialSeqIndex` / `st_random()` tie resolution are coupled; emitting partial contigs early risks changing `RcVirtualGenome` 90 Mbp chunk splits or requiring dynamic chunk re-discovery.
2. **Whole-`.ref.fa` Early Release right after `bottomUpNoDb(root)`**:
   - **Data-flow safety**: Once `bottomUpNoDb(flower, rh, referenceEventName, 1, generateJukesCantorMatrix)` returns (`cactus_consolidated.c:815`), all root `Sequence` bases are finalized and never modified by `topDown()` or `doBottomUpTraversal(callHalFn)`. Moving `getReferenceSequences()` to execute immediately after `bottomUpNoDb(root)` (`c2h_refseq` = `0.036 s` in `BIRD`, `<0.5 s` on 10-bird) and signaling `rc_dag_scheduler` (e.g., via a pipe/mmap flag) produces the **exact byte-identical `<event>.ref.fa`** with **zero change to `RcVirtualGenome` chunk boundaries**.
   - **Contention caveat (why `c2h` CPU usage matters)**: While `topDown` and `c2h_layers` run in OpenMP parallel (`~4–15` cores avg in `BIRD`), if `rc_dag_scheduler` immediately launches `HitMeter` + full-node `LASTZ` (`144T SMT`) while `consolidated` is still running `topDown` + `makeHalFormatNoDb` (plus holding `~50–150 GiB` flower graph RAM on `Anc1`/`Anc5`), `topDown` + `c2h` will contend on CPU/L3/memory bandwidth with `LASTZ` unless `LASTZ` only takes Socket 0 (`72T`) while `consolidated` finishes `topDown + c2h` on Socket 1 (`36C`) — in which case `HitMeter` + target index build (`~10–15 s`) overlaps cleanly with `c2h` (`~30 s`), yielding an estimated **`~80–120 s` net end-to-end gain** on 10-bird without weakening any Mode 1A invariant.
3. **Recommendation**:
   - Keep `v7` Mode 1A chunking and `consolidated` exit lifecycle clean and lock-free as implemented in P3-a..d.
   - Defer socket-isolated early `.ref.fa` release (`getReferenceSequences` moved before `topDown` + Socket-0 `LASTZ` early trigger while Socket-1 completes `topDown + c2h`, keeping `halAppendCactusSubtree` gated on full `consolidated` exit) as a clean, well-bounded `v8` follow-up once `p3` full-run traces confirm `Ref+c2h` share after P3-a/b/c speedups.
