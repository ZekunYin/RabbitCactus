# L0 Formal Specification: LASTZ Ungapped Seed-and-Extend Stage (`Mode 1A`)

This document specifies the **100% bit-exact (`cmp == 0`) semantics** of the LASTZ ungapped seed discovery, diagonal hash deduplication (`diag_tab`), and X-drop extension stage as implemented in stock Progressive Cactus (`v4.0.0`, `lz_glue/seed_search.c` + `lz_glue/diag_hash.h`) and `rabbitlastz` (`components/lastz/fast_cli_bridge.c`). Every `v6 / v7` optimization (`P1`, `P2`, `P2b`) **must** preserve all invariants below identically.

---

## 1. Sequence Indexing & Seed Coordinate Convention

1. **0-Based Buffer Coordinates**:
   - Target buffer `t_v[0 .. t_len)` (`uint32_t t_len`) and query buffer `q_v[0 .. q_len)` (`uint32_t q_len`) store raw ASCII nucleotide / ambiguity / separator bytes.
   - Multi-contig `[multiple]` sequences concatenate contigs in input order separated by single `NUL` (`'\0'`, byte `0x00`) bytes recorded in `seq->partition`.
   - Unified short-query batch mode (`Q_cat`) concatenates strand slots at 64-byte-aligned offsets with **at least 64 `NUL` (`0x00`) bytes** before slot `0`, between consecutive slots `s` and `s+1`, and after the final slot.
2. **Seed Validity & End-Offset Convention `(pos1, pos2)`**:
   - Let `seed_len = hitSeed->length` (e.g., `19` for `12of19`).
   - A `seed_len`-mer ending at `pos` (`seed_len <= pos <= len`, covering `[pos - seed_len, pos)`) is valid **if and only if** all `seed_len` bytes in `[pos - seed_len, pos)` are uppercase canonical bases in `{'A', 'C', 'G', 'T'}` (`upper_nuc_to_bits[ch] >= 0`).
   - Any lowercase softmasked base (`a, c, g, t`), `N`/`n`, IUPAC ambiguity code, or `NUL` separator resets the contiguous valid-base run counter `run = 0` and cannot appear inside a seed.
   - Target seeds are indexed at `0`-based start positions `s1 = 0, step, 2*step, ...` (`pos1 = s1 + seed_len`). Query seeds are probed at every `1`-bp offset `s2 = 0, 1, 2, ...` (`pos2 = s2 + seed_len`).

---

## 2. Canonical Seed-Hit Total Order

Stock LASTZ builds a per-bucket singly linked list by prepending target seeds as `pos1` scans left-to-right; therefore, within every seed key bucket, target positions are traversed in **strictly descending `pos1` order**.

1. **Query Progression (`pos2` Ascending)**:
   - Query seed end positions `pos2` are visited in strictly ascending order `seed_len, seed_len + 1, ..., q_len`.
2. **Transition Rank (`trans_rank` Ascending)**:
   - At a fixed `pos2`:
     - `trans_rank = 0` (exact seed match on all care positions `'1'` and `'T'`) is emitted first.
     - When `--transition` (`withTrans == 1`) is enabled with `ag_bits` full-care (`'1'`) positions, the `ag_bits` single-transition variants are probed in exact `hitSeed->transFlips[0 .. ag_bits - 1]` order (`trans_rank = 1 .. ag_bits`).
3. **Target List Order (`pos1` Descending)**:
   - Within a fixed `(pos2, trans_rank)`, matching target positions `pos1` are visited in **strictly descending `pos1` order**.
4. **Total Order Tuple**:
   - The canonical total order across all raw hits on a strand is:
     $$\text{ord}(h) = (\text{pos2} \uparrow,\; \text{trans\_rank} \uparrow,\; \text{pos1} \downarrow)$$
   - In `rabbitlastz`, within any `pos2_base` window (`pos2 - pos2_base < 2^{24}`), `key = ((pos2 - pos2_base) << 4) | trans_rank` and `ord64 = ((uint64_t)key << 32) | (0xFFFFFFFFu - pos1)` uniquely and strictly encodes this order.

---

## 3. `--self` Upper-Triangle Pre-Filter (`selfCompare`)

When `--self` is active, mirror/trivial self-alignments are filtered **before** touching `diag_tab`: a raw hit `(pos1, pos2)` is kept **iff** `pos1 < lim1(pos2)`, where:

1. **Same Strand (`self_mode == 1`, `target->revCompFlags == query->revCompFlags`)**:
   $$\text{lim1}(\text{pos2}) = \text{pos2}$$
   (Excludes the main diagonal `pos1 == pos2` and lower triangle `pos1 > pos2`.)
2. **Opposite Strand, Unpartitioned (`self_mode == 2`, `query->partition.p == NULL`)**:
   $$\text{lim1}(\text{pos2}) = (q\_len - 1) + 2 \cdot \text{seed\_len} - \text{pos2}$$
3. **Opposite Strand, Partitioned `[multiple]` (`self_mode == 3`)**:
   - Let partition `ix` be the unique contig partition containing `s2 = pos2 - seed_len` (`pp[ix].sepBefore < s2 < pp[ix].sepAfter`). Then:
     $$\text{lim1}(\text{pos2}) = \text{pp}[ix].\text{sepBefore} + \text{pp}[ix].\text{sepAfter} + \text{seed\_len} - s_2$$

Filtered hits (`pos1 >= lim1(pos2)`) neither read nor update `diag_tab`.

---

## 4. Diagonal Hash Table (`diag_tab`), Epoch, Skip Condition & `stop_l_pos`

1. **Diagonal & Hash Bucket**:
   - Signed diagonal: `diag = (int32_t)pos1 - (int32_t)pos2` (invariant along any ungapped alignment: `p1 - p2 == diag`).
   - Hash bucket: `CLI_DIAG_HASH_SIZE = 65536` (`2^{16}`), `CLI_DIAG_HASH_MASK = 0xFFFFu`:
     $$\text{hDiag} = (\text{uint32\_t})\text{diag} \;\ \& \;\ \text{0xFFFFu}$$
   - **Intentional Aliasing**: Diagonals differing by `65536 * k` (`k != 0`) share the same `diag_tab[hDiag]` entry. Any exact implementation **must** preserve these hash collisions.
   - **Cross-Bucket Independence**: Distinct `hDiag` buckets (`0 .. 65535`) share zero ungapped state and can be evaluated on independent threads without synchronization.
2. **Epoch Reset per Strand**:
   - Each `diag_tab[hDiag]` stores `((uint64_t)epoch << 32) | (uint64_t)end_pos2`.
   - At the start of each strand (`+` then `-`), `cur_epoch` increments (if `cur_epoch` wraps to `0`, `diag_tab` is zeroed and `cur_epoch = 1`).
   - Reading `entry = diag_tab[hDiag]`:
     $$\text{oldDiagEnd} = \begin{cases} (\text{uint32\_t})\text{entry} & \text{if } (\text{entry} \gg 32) == \text{cur\_epoch} \\ 0 & \text{otherwise} \end{cases}$$
3. **Skip Condition**:
   - If `oldDiagEnd > pos2 - seed_len` (equivalently `oldDiagEnd + seed_len > pos2`), the hit is **skipped immediately** (`diag_tab[hDiag]` is unmodified and no X-drop is performed).
4. **Scan Bounds `(stop_l_pos, stop_r_pos)`**:
   - `block2 = (int32_t)oldDiagEnd`
   - `stop_l_pos = (block2 + diag > 0) ? (uint32_t)(block2 + diag) : 0u` (`max_left = pos1 - stop_l_pos`)
   - `rlim = (int32_t)q_len + diag`
   - `stop_r_pos = ((int32_t)t_len <= rlim) ? t_len : (uint32_t)rlim` (`max_right = stop_r_pos - pos1`)

---

## 5. Rightward X-Drop, Tie-Breaking & Unconditional `diag_tab` Update

For every non-skipped hit `(pos1, pos2)` (using `maskedScoring->sub` during seed search):

1. **Rightward Scan**:
   - Initialize `s1 = pos1`, `s2 = pos2`, `runScore = 0`, `rightScore = 0`, `rightLen = 0`.
   - While `s1 < stop_r_pos` **and** `runScore >= rightScore - xDrop`:
     - `runScore += sub[t_v[s1]][q_v[s2]]`
     - `s1++`, `s2++`
     - **Strict `>` Tie-Breaking**: `if (runScore > rightScore) { rightScore = runScore; rightLen = s1 - pos1; }`
       *(Equal scores **never** advance `rightLen`; the peak closest to `pos1` wins.)*
   - `rightScanned = s1 - pos1` *(includes the step that dropped `runScore < rightScore - xDrop`, unless stopped by `stop_r_pos`)*.
2. **Order-Independence of Right Scan (Lemma A)**:
   - `stop_r_pos`, `rightScanned`, `rightScore`, and `rightLen` depend **only** on `(t_v, t_len, q_v, q_len, pos1, pos2, sub, xDrop)` and are completely independent of `oldDiagEnd` / `diag_tab`.
3. **Unconditional Max-Register `diag_tab` Update**:
   - `extent = pos2 + rightScanned` (`== (uint32_t)((int32_t)(pos1 + rightScanned) - diag)`).
   - `newDiagEnd = (extent > oldDiagEnd) ? extent : oldDiagEnd`.
   - `diag_tab[hDiag] = ((uint64_t)cur_epoch << 32) | (uint64_t)newDiagEnd`.
   - This update happens for **every** non-skipped hit, whether or not the hit reaches `hspThreshold`.

---

## 6. Leftward X-Drop, Tie-Breaking, Threshold & Entropic Adjustment

1. **Leftward Scan (Read-Only on `diag_tab`, Lemma B)**:
   - Initialize `s1 = pos1`, `s2 = pos2`, `runScore = 0`, `leftScore = 0`, `leftLen = 0`.
   - While `s1 > stop_l_pos` **and** `runScore >= leftScore - xDrop`:
     - `--s1`, `--s2`
     - `runScore += sub[t_v[s1]][q_v[s2]]`
     - **Strict `>` Tie-Breaking**: `if (runScore > leftScore) { leftScore = runScore; leftLen = pos1 - s1; }`
       *(Equal scores **never** expand `leftLen`; the peak closest to `pos1` wins.)*
   - Note: During candidate filtering, any mathematical upper bound `leftUB >= leftScore` may reject a hit early if `rightScore + leftUB < hspThreshold.s`, because `diag_tab` has already been updated in Section 5.3. Whenever a hit is **not** rejected (`rightScore + leftScore >= hspThreshold.s`), `cli_eval_hsp_candidate` re-evaluates exact `(leftLen, leftScore, rightLen, rightScore)` to guarantee exact coordinates and tie-breaking.
2. **Threshold & Entropy**:
   - `similarity = leftScore + rightScore`. If `similarity < hspThreshold.s`, discard.
   - Emitted end coordinates: `hsp_pos1 = pos1 + rightLen`, `hsp_pos2 = pos2 + rightLen`, `hsp_len = leftLen + rightLen` (segment start is `(hsp_pos1 - hsp_len, hsp_pos2 - hsp_len)`).
   - If `hp->entropicHsp` is true and `hp->hspZeroThreshold <= similarity <= 3 * hp->hspThreshold.s`:
     - `similarity = (score)(similarity * entropy(t_v + hsp_pos1 - hsp_len, q_v + hsp_pos2 - hsp_len, (int)hsp_len))`
     - If `similarity < hp->hspThreshold.s`, discard.
3. **HSP Commit Order & Downstream Stages**:
   - Surviving ungapped HSPs on a strand are committed to `segtable` (`hp->reporter`) in exact ascending `ord(h)` order, preserving downstream `reduce_to_points` / anchor sorting / `gappily_extend_hsps` (`ydrop_one_sided_align`) tie-breaking and `--queryhspbest` behavior bit-for-bit.

---

## 7. Partitions (`NUL`), 8-Class LUTs, `CLS_SENTINEL` & Dual Strands

1. **`NUL` (`'\0'`) Partition Isolation**:
   - `sub['\0'][*] = sub[*]['\0']` has `veryBadScore` (`<= -(xDrop + 1)` in `msub64`). Thus any X-drop scan touching a `NUL` separator drops immediately on that byte (`rightLen` / `leftLen` never includes `'\0'`, and `rightScanned` advances at most `1` byte onto `'\0'`).
   - In `Q_cat`, `>= 64` `NUL` bytes separate consecutive slots, so `extent <= slot_end + 1 < next_slot_first_pos2 - seed_len`, guaranteeing zero cross-slot `diag_tab` interference even without resetting `diag_tab` between slots.
2. **8-Class Encoding & `CLS_SENTINEL`**:
   - Common characters (`'\0', A, C, G, T, a/c/g/t, N/n`) map to classes `0..6` (4-bit packed in `t_cls`, 8-bit `cls << 3` in `q_cls`), with exact `int16_t` scores in `msub64[64]`.
   - Rare characters (e.g., IUPAC `R, Y, S, W, K, M, B, D, H, V`) map to class `7` (`CLS_SENTINEL`), whose `msub64` entries exceed `+16384` (and `msub8` entries equal `-128`). Whenever `t_has_sent | q_has_sent` is non-zero and any vector lane encounters `> 16384` (or `-128` in VNNI), execution falls back to scalar `raw_sub[t_v][q_v]` for that hit.
3. **Dual-Strand Execution**:
   - When searching both strands (`whichStrand == 2`), forward query (`+`, `rcf = 0`) is searched completely first, then reverse-complement query (`-`, `rcf = 1`) is searched with a fresh `diag_tab` epoch (`cli_reset_diag_hash`).
