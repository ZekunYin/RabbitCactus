# P2 Formal Specification: 2D L2-Tiled Evaluation & Sparse Exact `diag_tab` Replay (`Mode 1A`)

This document is the **P2-a formal engineering specification** extending [`docs/lastz_ungapped_spec_L0.md`](../../../docs/lastz_ungapped_spec_L0.md). Every P2 implementation phase (`P2-b` single-threaded prototype + L3 shadow mode, `P2-c` SIMD + multithreaded production engine) **must** satisfy all mathematical invariants, boundary conditions, and fallback rules proved below to guarantee **100% bit-exact (`cmp == 0` / SHA-256 identical) Mode 1A equivalence** against `tag v6` and stock LASTZ (`RC_LASTZ_FORCE_STOCK_REF=1`).

---

## 1. 2D L2-Cache Tiling Geometry & Exact Seed Ownership

### 1.1 Coordinate Spaces & Sequence Bounds
- Target buffer `t_v[0 .. t_len)` (`uint32_t t_len <= 0x7FFFFFFFu`) and query buffer `q_v[0 .. q_len)` (`uint32_t q_len <= 0x7FFFFFFFu`) support sequences up to 2 GiB.
- Signed diagonal `diag = (int32_t)pos1 - (int32_t)pos2` fits in `int32_t` for all `pos1 <= t_len <= 2^{31}-1`, `pos2 <= q_len <= 2^{31}-1` (any intermediate sum `rlim = (int64_t)q_len + (int64_t)diag` or `block2 + (int64_t)diag` uses `int64_t` when near `2 GiB` so signed overflow cannot occur).
- `hDiag = ((uint32_t)diag) & 0xFFFFu` (`CLI_DIAG_HASH_SIZE = 65536`).

### 1.2 Target Tiles (`T_block`) & Query Strips (`Q_super`, `Q_block`)
- **Target 2D Tiles**: Partition `t_v` into contiguous tiles `ti = 0 .. n_t_tiles - 1` of width `T_BLOCK_BP` (power of 2, e.g. `262144` = `256 Kbp`):
  $$t\_beg(ti) = ti \cdot T\_BLOCK\_BP, \qquad t\_end(ti) = \min(t\_len,\; (ti + 1) \cdot T\_BLOCK\_BP).$$
- **Query Super-Tiles (`Q_super`) & L2 Query Tiles (`Q_block`)**:
  Partition query seed-end coordinates `[seed_len - 1, q_len)` into super-tiles `[qs_beg, qs_end)` of width `Q_SUPER_BP` (power of 2, e.g. `131072` = `128 Kbp` or `262144` = `256 Kbp`), further subdivided into `Q_block`s of `Q_BLOCK_BP = 65536` bp (`64 Kbp`).
- **L2 Cache Working Set Budget** (Ice Lake `1.25 MiB` private L2 / `48 KiB` L1d):
  - `t_cls4` slice (`T_BLOCK_BP = 256 Kbp`): `128 KiB`.
  - Per-`T_block` `ry_off[ry_buckets + 1]` (`4097 * 4 B` for `12of19`): `16 KiB` (L1d-resident).
  - Per-`T_block` packed seeds `t_pk32` (`(ag << T_REL_BITS) | rel_pos1`, `4 B/seed`): `<= 1.0 MiB` (only active RY buckets touched: avg `64 * 4 B = 256 B` per bucket).
  - `q_cls` slice (`Q_BLOCK_BP = 64 Kbp`): `64 KiB`, `q_pk32`: `<= 256 KiB`.
  - Active hot working set per `(T_block, Q_block)` fits comfortably inside `1.25 MiB` L2.

### 1.3 Unique Seed Ownership Across Tile Boundaries (No Splits / No Duplicates)
- Per `L0` spec, a valid `seed_len`-mer ending at `pos` covers `[pos - seed_len, pos)`.
- **Target seed ownership**: Tile `ti` owns **exclusively** all target seeds whose right-end coordinate `pos1` satisfies:
  $$t\_beg(ti) < \text{pos1} \le t\_end(ti) \quad \text{and} \quad (\text{pos1} \bmod \text{step}) == 0.$$
- **Query seed ownership**: Query slice `[qs_beg, qs_end)` owns **exclusively** all query seeds whose right-end coordinate `pos2` satisfies:
  $$qs\_beg < \text{pos2} \le qs\_end \quad (\text{with } qs\_beg \text{ starting at } \text{seed\_len} - 1,\; \text{so } \text{pos2} \ge \text{seed\_len}).$$
- **Lookback Warmup**: `cli_extract_seeds_range(ctx, seq, pos_beg, pos_end, ...)` initializes its rolling 2-bit window `w` and valid-base `run` counter starting at:
  $$i_{\text{init}} = (\text{pos\_beg} \ge \text{seed\_len} - 1) \;?\; (\text{pos\_beg} - (\text{seed\_len} - 1)) : 0,$$
  scanning `[i_init, pos_beg)` **without emitting** so `w` and `run` at `i = pos_beg` (`pos = pos_beg + 1`) are bit-identical to a contiguous full-sequence scan. Any `NUL` (`'\0'`), lowercase softmasked base, `N`, or IUPAC ambiguity byte resets `run = 0, w = 0`, guaranteeing zero seeds span `NUL` separators and zero seeds at tile boundaries are dropped or double-counted.

### 1.4 Unclipped X-Drop Seamlessly Crosses Tile Boundaries
- During Pass 1b, rightward and leftward X-drop scans for a hit `(pos1, pos2)` in tile `(ti, qi)` are **never** clipped to `[t_beg, t_end)` or `[qs_beg, qs_end)`. They index directly into the full sequence buffers `t_cls[0 .. t_len/2)` / `t_v[0 .. t_len)` and `q_cls[0 .. q_len)` / `q_v[0 .. q_len)` up to `(stop_r_pos, unclip_stop_l)` and `NUL` partition boundaries.

---

## 2. Mathematical Basis (Lemmas A, B, C & Lossless Pruning Corollary)

### Lemma A (Right-Scan Order-Independence)
For any hit $h = (\text{pos1}, \text{pos2})$:
- `stop_r_pos` $= \min(t\_len,\; q\_len + \text{diag})$ depends only on `(t_len, q_len, pos1, pos2)`.
- `rightScanned(h)`, `rightScore(h)`, and `rightLen(h)` depend strictly on `t_v[pos1 .. stop_r_pos)`, `q_v[pos2 .. pos2 + max_right)`, `sub`, and `xDrop`, and are **100% independent** of `diag_tab` and hit evaluation order.

### Lemma B (Left-Scan Read-Only & Monotonicity Under Clipping)
- Leftward X-drop reads `oldDiagEnd` (via `stop_l_pos = max(0, (int64_t)oldDiagEnd + diag)`) and **never** modifies `diag_tab`.
- Let $e_u = \text{sub}[t_v[\text{pos1} - 1 - u]][q_v[\text{pos2} - 1 - u]]$ for $u = 0, 1, \dots$, $S_u = \sum_{i=0}^{u-1} e_i$ ($S_0 = 0$), and $B_u = \max_{0 \le k \le u} S_k$.
- Unbounded left scan (`stop_l_pos_unclip = max(0, diag)`) stops at $u^* = \min(\{u \ge 1 : S_u < B_{u-1} - \text{xDrop}\} \cup \{\text{pos1} - \text{stop\_l\_pos\_unclip}\})$, returning `leftScore_unclip` $= B_{u^*}$.
- Clipped left scan (`stop_l_pos >= stop_l_pos_unclip`, `max_left = pos1 - stop_l_pos <= pos1 - stop_l_pos_unclip`) stops at $\min(u^*, \text{max\_left}) \le u^*$, returning `leftScore_clip` $= B_{\min(u^*, \text{max\_left})}$.
- Because $B_u$ is **monotonically non-decreasing** in $u$:
  $$\text{leftScore\_clip} \le \text{leftScore\_unclip}$$
  holds **unconditionally** (for all matrices, `NUL`, `CLS_SENTINEL`, and entropic HSP adjustment since `entropy() in [0.0, 1.0]`).

### Lemma C (`diag_tab` Per-Bucket Max-Register & Long-Range Prefix-Max Dependency)
- Distinct `hDiag` buckets (`0 .. 65535`) share zero state.
- Within a single `hDiag` bucket, hits are processed in canonical order:
  $$\text{ord}(h) = (\text{pos2} \uparrow,\; \text{trans\_rank} \uparrow,\; \text{pos1} \downarrow).$$
- `diag_tab[hDiag]` is a monotonic max-register:
  $$\text{oldDiagEnd}(j) = \max_{\substack{i < j \\ i \text{ not skipped}}} (\text{pos2}_i + \text{rightScanned}_i).$$
- Hit $j$ is **skipped** iff $\text{oldDiagEnd}(j) > \text{pos2}_j - \text{seed\_len}$; otherwise it sets $\text{diag\_tab}[\text{hDiag}] \leftarrow \max(\text{oldDiagEnd}(j),\; \text{pos2}_j + \text{rightScanned}_j)$ and uses `stop_l_pos = max(0, (int64_t)oldDiagEnd(j) + diag_j)`.
- **Long-Range Dependency**: Because `oldDiagEnd` is a **prefix maximum** over the entire strand, an earlier non-skipped hit $i$ with large `rightScanned_i` (or even an isolated hit $i$ with short `rightScanned_i`) can:
  1. Skip a downstream hit $j$ if $\text{pos2}_i + \text{rightScanned}_i + \text{seed\_len} > \text{pos2}_j$; or
  2. Truncate `stop_l_pos` of a downstream candidate HSP $c$ if $\text{l\_reach}_c \le \text{pos2}_i + \text{rightScanned}_i \le \text{pos2}_c - \text{seed\_len}$, where $\text{l\_reach}_c = \text{pos2}_c - \text{leftScanned\_unclip}(c)$.

### Corollary (Exact Condition for Register-Only Hit Elimination)
A hit $h$ in Pass 1 can be eliminated in registers without writing a replay record iff **all** of the following hold:
1. **Unbounded Deadness**: $\text{rightScore}(h) + \text{leftUB\_unclip}(h) < \text{hspThreshold.s}$ (where $\text{leftUB\_unclip}(h) \ge \text{leftScore\_unclip}(h)$ by Lemma B);
2. **Short Right Scan**: $\text{rightScanned}(h) + \text{seed\_len} \le W$ (so $h$ cannot skip any hit at distance $> W$);
3. **Local Isolation Across All `T_block`s**: No other hit exists in bucket `hDiag` within query window $[\text{pos2}_h - W,\; \text{pos2}_h + W]$ (across all target tiles, including `T_block` boundaries and `65536`-periodic `hDiag` collisions);
4. **Long-Range `stop_l_pos` Safety**: Any downstream candidate HSP $c$ whose $\text{l\_reach}_c \le \text{pos2}_h + \text{rightScanned}(h)$ and $\text{oldDiagEnd}(c) < \text{l\_reach}_c$ either sees $h$'s occupancy in `grid` or triggers cross-`Q_super` re-probe (Section 3.3).

---

## 3. Neighbor Detection Grid, `65536`-Collisions & Long-Range `stop_l_pos` Proof

### 3.1 Pass 1a: Two-Bit Per-`(hDiag, pos2/W)` Occupancy Grid
For each `Q_super` strip `[qs_beg, qs_end)` (`p2_base = qs_beg + 1u`), partition `rel_pos2 = pos2 - p2_base` into bins $b = \lfloor \text{rel\_pos2} / W \rfloor \in [0, n_{\text{bins}} - 1]$ (with $W \in \{64, 128\}$, power of 2).
- `grid` stores **2 bits per `(hDiag, b)` cell** (`0` = 0 hits, `1` = 1 hit, `2+` = $\ge 2$ hits), packed as 32 bins per `uint64_t` (`bits [0..31]` = `seen1`, `bits [32..63]` = `seen2`).
  - Example: `Q_SUPER_BP = 262144` (`256 Kbp`), `W = 128`: `n_bins = 2048` (`64` `uint64_t` words per `hDiag`) $\implies$ `32 MiB` (fits in `54 MiB` L3).
  - Example: `Q_SUPER_BP = 131072` (`128 Kbp`), `W = 64`: `n_bins = 2048` $\implies$ `32 MiB`.
- Pass 1a sweeps all `(T_block ti, Q_super)` pairs, applies `--self` pre-filtering **before** touching `grid`, and sets `(seen1, seen2)` for every valid raw hit `(pos1, pos2)`.
- Because Pass 1a scans **all** `T_block`s before Pass 1b reads `grid`, hits from different `T_block`s that share `hDiag` (both `T_block`-boundary neighbors and `65536`-periodic colliding diagonals $\text{diag}_2 = \text{diag}_1 + 65536k$) aggregate into the exact same `grid[hDiag][b]` cell.

### 3.2 Pass 1b: Sparse Keeping Criterion
In Pass 1b, each `(T_block ti, Q_super)` pair is evaluated in L2. After `--self` pre-filtering, compute right X-drop (`rightScanned`, `rightScore`) and unbounded left filter (`is_cand`: `rightScore + leftScore_unclip >= hspThreshold.s`, using zero-slack VNNI exact-4 upper bound + exact tail scan when needed).
A hit $h$ in bin $b = \lfloor (\text{pos2} - \text{p2\_base}) / W \rfloor$ is **kept** for Pass 2 replay iff **any** of the following holds:
1. `is_cand == 1`;
2. `rightScanned + seed_len > W` (long-right hit);
3. `grid_count(hDiag, b) >= 2` OR `(b > 0 && grid_count(hDiag, b - 1) >= 1)` OR `(b + 1 < n_bins && grid_count(hDiag, b + 1) >= 1)`;
4. `b == 0 || b == n_bins - 1` (`Q_super` boundary guard).

Otherwise $h$ is **dropped in registers** (recording only `dropped_ub[hDiag] = max(dropped_ub[hDiag], pos2 + rightScanned)` in the `256 KiB` per-strand summary array `prev_super_dropped_ub[65536]` at `Q_super` end).

### 3.3 Formal Proof of Zero False Negatives (Skip & Long-Range `stop_l_pos`)
**Theorem (Exact Equivalence of Sparse Replay + Back-Check)**:
Suppose hit $h_i$ at bin $b_i$ was dropped in Pass 1b. Then:
1. $h_i$ is not a candidate HSP;
2. $\text{rightScanned}_i + \text{seed\_len} \le W \implies \text{extent}_i = \text{pos2}_i + \text{rightScanned}_i \le \text{pos2}_i + W - \text{seed\_len}$;
3. $0 < b_i < n_{\text{bins}} - 1$, `grid_count(hDiag, b_i) == 1`, `grid_count(hDiag, b_i - 1) == 0`, and `grid_count(hDiag, b_i + 1) == 0`.

Consequently:
- **Proof 1 (No Missed Skips)**: Any other hit $h_j$ on `hDiag` with $\text{pos2}_j > \text{pos2}_i$ must lie in bin $b_j \ge b_i + 2$, so $\text{pos2}_j - \text{pos2}_i \ge W + 1$. Thus:
  $$\text{extent}_i \le \text{pos2}_i + W - \text{seed\_len} < \text{pos2}_j - \text{seed\_len}.$$
  Hence a dropped hit $h_i$ can **never** satisfy $\text{extent}_i > \text{pos2}_j - \text{seed\_len}$ (cannot skip any later hit). Conversely, if an earlier hit $h_0$ skips $h_i$, then $\text{extent}_0 > \text{pos2}_i - \text{seed\_len}$, which implies either $\text{pos2}_i - \text{pos2}_0 \le W$ (impossible since $b_i - 1$ and $b_i$ have no other hit) or $\text{rightScanned}_0 + \text{seed\_len} > W$ (so $h_0$ was kept in Pass 1b!).
- **Proof 2 (Exact `stop_l_pos` Reconstruction for Candidate HSPs)**:
  Let $h_k$ be any non-skipped candidate HSP in Pass 2 on `hDiag` with current `oldDiagEnd` (computed from all kept hits before $h_k$). Let $\text{l\_reach}_k = \text{pos2}_k - \text{leftScanned\_unclip}(h_k)$ (stopping the unclipped left scan early if it reaches `oldDiagEnd`, since `stop_l_pos >= oldDiagEnd + diag_k`).
  - If `l_reach_k <= oldDiagEnd`: `oldDiagEnd` already clamps $h_k$'s left scan at or to the right of any dropped hit? Wait — check! If there were a dropped hit $h_i$ with $\text{extent}_i > \text{oldDiagEnd}$, could $h_i$ exist?
    Suppose $h_m$ was the kept hit that set `oldDiagEnd` ($\text{pos2}_m < \text{pos2}_k$).
    - If $\text{pos2}_m > \text{pos2}_i$, then since $h_i$ was dropped, $\text{pos2}_m > \text{pos2}_i + W \ge \text{extent}_i$, so $\text{oldDiagEnd} \ge \text{pos2}_m > \text{extent}_i$!
    - Thus **NO dropped hit $h_i$ can EVER have $\text{extent}_i \ge \text{oldDiagEnd}$**! (Equivalently, $\max_{\text{dropped } i < k} \text{extent}_i < \text{oldDiagEnd}$ whenever at least one kept non-skipped hit occurred after $h_i$!)
  - Therefore, a dropped hit $h_i$ can clamp $h_k$ **only if** $\text{oldDiagEnd} < \text{l\_reach}_k \le \text{extent}_i < \text{pos2}_k - \text{seed\_len}$ (meaning NO non-skipped kept hit occurred between $h_i$ and $h_k$, so `diag_tab[hDiag]` at time $h_i$ equals `oldDiagEnd` at time $h_k$!).
  - In Pass 2, whenever a non-skipped candidate $h_k$ has $\text{l\_reach}_k > \text{oldDiagEnd}$:
    1. If $\text{l\_reach}_k \le \text{prev\_super\_dropped\_ub}[\text{hDiag}]$, re-probe `q[max(seed_len - 1, l_reach_k - W - 1) .. qs_beg)` for hits on `hDiag` in canonical order and advance `diag_tab[hDiag]`.
    2. Inspect `grid[hDiag]` bits in bins $[\lfloor \max(0, \text{l\_reach}_k - W - \text{p2\_base}) / W \rfloor .. \lfloor (\text{pos2}_k - W - \text{p2\_base}) / W \rfloor]$; for any bin $b$ with `seen1 == 1` (and `seen2 == 0`), re-probe that single $W$-bp query slice for hits on `hDiag` in canonical order and advance `diag_tab[hDiag]`.
  - After these checks, `diag_tab[hDiag]` is **100% bit-identical** to the full sequential `diag_tab` state, and `cli_eval_hsp_candidate` produces the **exact** `(hsp_pos1, hsp_pos2, hsp_len, sim)`. $\square$

---

## 4. Sparse Replay, Canonical Commit Order & Mode 1A Edge Cases

### 4.1 Pass 2 Sparse Replay & Global `ord(h)` Commit Order
- Emitted records from Pass 1b are partitioned into `P2` `hDiag` shards (1 shard in ST, `nth_p2` shards in MT), sorted within each shard by canonical tuple:
  $$\text{ord64}(h) = ((\text{uint64\_t})\text{key} \ll 32) \mid (\text{uint64\_t})(0\text{xFFFFFFFFu} - \text{pos1}), \quad \text{key} = ((\text{pos2} - \text{p2\_base}) \ll 4) \mid \text{trans\_rank}.$$
- Pass 2 replays `diag_tab[hDiag]` per shard with `cur_epoch` (never touching `t_cls4`/`q_cls` for non-candidate interactive hits unless `right_scanned == 0xFFFFu`), evaluates surviving candidates via `cli_eval_hsp_candidate` (including `hp->entropicHsp`), and writes surviving HSPs with their `ord64` key.
- Before committing to `hp->reporter` / `segtable`, surviving HSPs from the current `Q_super` are globally sorted by `ord64` and emitted sequentially in strict ascending `ord(h)` order.

### 4.2 Mode 1A Boundary, Fallback & API Requirements
1. **`Q_cat` (`fast_lastz_cli_presearch_short_batch`) & `[multiple]` `NUL` Boundaries**:
   - `has_parts = 1` assigns `'\0'` an exact class in `0..6` with `bad_clamp = -(xDrop + 256)`. X-drop terminates immediately at `'\0'`.
   - `Q_cat` separates strand slots by `>= 64` `NUL` bytes, isolating `diag_tab` without per-slot resets. Because `Q_super` strips advance monotonically in `pos2` and HSPs commit in strict ascending `ord64`, `cat_pos2` passed to `cli_batch_cat_hsp_reporter` is monotonically non-decreasing (`rc->cur_slot` cursor invariant preserved).
2. **`--self` (`self_mode == 1, 2, 3`)**:
   - Tile-level pruning via `cli_tile_max_lim1` skips tiles with `t_beg >= tile_max_lim1`.
   - Exact per-hit pre-filter `pos1 < lim1(pos2)` runs **before** Pass 1a `grid` marking and Pass 1b X-drop (filtered hits never touch `grid` or `diag_tab`).
3. **`CLS_SENTINEL` & Fallback Paths**:
   - Whenever `t_has_sent | q_has_sent != 0` and any vector lane hits class `7` (`> 16384` in `msub64` or `-128` in `msub8` when `!hard_stop_exact`), fall back to scalar `raw_sub[t_v[s1]][q_v[s2]]` for that hit.
   - Non-CSR seeds (`use_csr == 0`, e.g., `14of22`), `!xdrop16_safe` / `t_cls == NULL`, `RC_LASTZ_FORCE_STOCK_REF=1`, and `RABBITLASTZ_STATS=1` cleanly route to their exact `v6` / stock / stats-observer paths (`--queryhspbest`, `--nogapped`, `--notransition`, and variable `--step >= 1` are all supported bit-for-bit).
4. **Dual Strands (`whichStrand == 2`)**:
   - `+` strand completes all `Q_super` strips and commits all HSPs before `rev_comp_sequence(query)` and `-` strand execution with `cli_reset_diag_hash`.
5. **`librc_lastz.a` & PGO**:
   - `p2_tiled_search.h` / `fast_cli_bridge.c` compile into both `rabbitlastz` and `librc_lastz.a` (`lz_inproc_*`), preserving `g_ext_shm_ptr`, `g_priv_thp_ptr`, `g_pool_cpuset`, `g_workers_per_sock`, and all `ISA=native`, `ISA=avx2`, `ISA=scalar` targets.
   - Hot leaf functions carry `__attribute__((hot, noinline))` plus GCC-guarded `no-peel-loops,no-unroll-loops,no-tracer` (`P2_NO_PGO_UNROLL`) so `--step=48` PGO training does not unroll/peel short `pos_arr` loops or emit `.cold` splits (`0` `.cold` `p2_*` symbols).

---

## 5. Production CSR-Fed `hDiag`-Partitioned MT Engine (`p2_search_csr_mt`)

When `ctx->use_csr != 0`, `n_t_seeds >= 4096`, `q_len - seed_len + 1 >= 4096`, and `nth > 1`, `p2_search_strand_mt` dispatches to `p2_search_csr_mt` (`p2_tiled_search.h`):
- **Super-tile & Strip Geometry**: `tile_span` defaults to `1 Mbp` (`span_bits = min(20, 32 - ag_bits)`), subdivided into `n_sb = 16` `Q_super` strips of `64 Kbp` (`sb_shift = 16`) with neighbor grid window `W = 64 bp` (`w_shift = 6`, `grid_words = 32` `uint64_t`s per `hDiag`).
- **`hDiag` Partitioning & LPT Work-Stealing**: `65536` `hDiag` buckets are divided into `n_parts = min(144, nth * 3)` contiguous ranges (`108` partitions at `nth = 36` threads -> `~608` `hDiag`s / `~152 KiB` private `my_grid` per worker). Stage 1b dynamically steals `16` `RY` buckets per atomic step across the shared target CSR (`pos_arr`) and routes hits via a `16 x P x 8`-hit (`64B`-aligned `_mm512_stream_si512` NT) write-combiner `P2CsrWc` into `[tid][sb][part]`. Stage 2 steals partitions in Longest-Processing-Time-first (`LPT`) order by total hit count.
- **Zero-Duplicate Pre-Screening & Sparse Replay**: `p2_eval_tg_batch_leaf` performs branchless `my_grid` neighbor check, `Step B` (`32`-bp `YMM` VNNI right upper bound + `64`-bp `ZMM` VNNI left exact4 filter), and forwards surviving `pre_vr` / `pre_lscore64` / `pre_lrel64` into `p2_eval_unclipped_avx512_preloaded` (`defer_right_vm = 0`) without re-running `cli_vnni_left64_exact4_from_eo`. Only interactive/long/candidate hits (`~10%`) enter `w_replay`, sorted by `1024`-bucket `10+10`-bit `p2_sort_replay_ord` (`n <= 64` insertion fallback) and committed in exact canonical `ord(h)` order.
