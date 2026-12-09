# P1-7 Audit: Feasibility of Content-Addressed LASTZ Task Caching on 10-Bird (`v5`)

## 1. Objective & Rule
Per **P1 Step 7 (2)**:
- Export `(sha256(TargetChunk), sha256(QueryChunk), canonical_lastz_params)` across all `rabbitlastz` tasks in `RabbitCactus v5` (`results/p3_birds10_v5`, 10-Bird `11.19 Gbp`, `birds10.hal` SHA-256 `04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4`).
- Count **same-direction** byte-identical task tuples only (swapping Target and Query produces different LASTZ alignments due to target `--step`, target masking/seed indexing, and left/right anchor asymmetry, so `(T, Q) != (Q, T)` cannot be reused under Mode 1A).
- Decision threshold: implement content-addressed output caching if and only if the duplicate rate exceeds **5%**; otherwise document the empirical & structural conclusion without adding dead cache overhead.

## 2. Empirical Results on `results/p3_birds10_v5`

All 19 case-preserved genomes (10 leaf bird assemblies + 9 reconstructed ancestors `Anc0..Anc8`) were unpacked directly from `results/p3_birds10_v5/outputs/birds10.hal` and chunked with the exact `RabbitCactus` chunker (`chunkSize = 90,000,000`, `overlapSize = 10,000`, `trimIngroups = 1`, `unmaskAction = none`, `maxNumOutgroups = 3`), cross-checked against `results/p3_birds10_v5/01_align.log` (`4,250` executed chunk-pair jobs across 9 ancestors):

| Metric | Value | Duplicate Rate |
|---|---:|---:|
| Total genomes in `birds10.hal` (10 leaves + 9 ancestors) | `19` | — |
| Total `90 Mbp` genome chunks across all 19 genomes | `222` | — |
| Unique raw-FASTA chunk SHA-256 hashes | `222 / 222` | **`0.0000%`** (`0` collisions) |
| Unique header-stripped pure DNA sequence SHA-256 hashes | `222 / 222` | **`0.0000%`** (`0` collisions) |
| Ordered `(TargetGenome, QueryGenome, LastzParams)` pairs across 9 ancestors | `51` | **`0.0000%`** (`0` duplicates) |
| Untrimmed directional tasks (`ingroupPairs` `1,253` + `ogStage=0` `2,257`) | `3,510` | **`0.0000%`** (`0` raw, `0` seq-only) |
| Trimmed `ogStage >= 1` directional tasks (`Outgroup_k -> trim_k(Ingroup)`) | `740` | **`0.0000%`** (`0` raw, `0` seq-only) |
| **Total `v5` executed directional LASTZ tasks (`3,510 + 740`)** | **`4,250`** | **`0.0000%` (`0 / 4,250`)** |
| Full untrimmed upper-bound model (`trimIngroups=0`, all `ogStages 0..K-1`) | `7,186` | **`0.0000%`** (`0` raw, `0` seq-only) |

*(Note: Even in the hypothetical `trimIngroups=0` upper-bound model of `7,186` tasks, all `550` cross-subproblem overlaps are **opposite-direction** `(Q, T)` pairs where an ancestor later serves as an outgroup in the reverse orientation — non-reusable in LASTZ — while same-direction `(T, Q, params)` reuse remains strictly `0 / 7,186 = 0.0000%`.)*

### Per-Ancestor Task Breakdown (`v5` 10-Bird)

| Ancestor | Ingroups | Outgroups | `ingroup` Tasks | `ogStage=0` Tasks | `ogStage>=1` Untrimmed UB | `v5` Actual Trimmed `ogStage>=1` |
|---|---:|---:|---:|---:|---:|---:|
| `Anc3` | 2 | 3 | 99 | 220 | 520 | — |
| `Anc1` | 2 | 3 | 121 | 286 | 528 | — |
| `Anc6` | 2 | 3 | 169 | 338 | 650 | — |
| `Anc4` | 2 | 3 | 156 | 300 | 550 | — |
| `Anc8` | 2 | 3 | 156 | 275 | 625 | — |
| `Anc7` | 2 | 3 | 121 | 264 | 550 | — |
| `Anc5` | 2 | 2 | 132 | 299 | 253 | — |
| `Anc2` | 2 | 1 | 156 | 275 | 0 | — |
| `Anc0` | 2 | 0 | 143 | 0 | 0 | — |
| **Total** | — | — | **1,253** | **2,257** | **3,676** | **740** (`3,510 + 740 = 4,250`) |

## 3. Structural Proof (Why Same-Direction Task Reuse Is Zero in Progressive Cactus)

In a rooted phylogenetic guide tree $T = (V, E)$:
1. **Unique parent property**: Every non-root event $g \in V \setminus \{\text{root}\}$ has **at most one parent** $p(g) \in V$, and therefore participates as an **ingroup** in **at most one** subproblem ($p(g)$).
2. **Ingroup–ingroup tasks**: Every ingroup pair $(i_1, i_2)$ satisfies $p(i_1) = p(i_2) = A$, so $(i_1, i_2)$ is scheduled exclusivamente at ancestor $A$ (`0` cross-ancestor repeats).
3. **Ingroup–outgroup tasks**: Under Progressive Cactus (`trimIngroups = 1`), outgroup alignment is directed as $\text{Target} = O_k, \text{Query} = \text{trim}_k(I)$ for $I$ an ingroup of $A = p(I)$ and $O_0, \dots, O_{K-1}$ distinct outgroups of $A$. Because $I$ is an ingroup only at $A$ and $O_0, \dots, O_{K-1}$ are distinct events in $V$ (with `222/222` distinct chunk SHA-256 hashes), the ordered pair $(\text{TargetChunk} \in O_k, \text{QueryChunk} \in \text{trim}_k(I))$ is **globally unique across the entire workflow**.
4. **Target-index reuse (already exploited in `RabbitCactus`)**: While `(TargetChunk, QueryChunk, Params)` pairs never repeat (`0.0000%`), a single `TargetChunk` is queried by `9–26` distinct query chunks within the same subproblem (`4,250` chunk pairs grouped into target batches). `RabbitCactus` already caches and shares the built target CSR + `t_cls4` index in L3 / `MAP_SHARED` memory across all queries in each `TargetBatchGroup`.

## 4. Conclusion
Same-direction byte-exact LASTZ task duplicate rate on 10-Bird `v5` is **`0.0000%` (`0 / 4,250` tasks)** — far below the `5%` threshold. No content-addressed PAF/BPAF output cache is added.
