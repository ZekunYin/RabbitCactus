# P1-3 Formal Equivalence Proof: Two-Pass Virtual Target L3 Tiling (`Pass A` + `Pass B`)

## 1. Reference Sequential Semantics (Stock `lastz` / Single-Pass `Mode 1A`)

Within each query window $[q_{\text{beg}}, q_{\text{end}})$ and for each diagonal-hash shard owned exclusively by thread $\text{tid}$ (`owner(hDiag) == tid`, since diagonal buckets are partitioned disjointly across threads by `(hDiag >> 3)`), let the seed hits after radix sort be:
$$H_0, H_1, \dots, H_{N-1}$$
ordered strictly by `key = ((pos2 - p2_base) << 4) | trans_rank` (ascending `pos2`, then seed/transition discovery rank, with target seed table order preserving tie-order).

For each hit $H_h = (\text{pos1}_h, \text{pos2}_h)$ with diagonal $d_h = \text{pos1}_h - \text{pos2}_h$ and hash slot $b_h = d_h \bmod 65536$:

1. **Diagonal Coverage Skip**:
   Let $E_h = \text{diag\_tab}[b_h]$ at the moment hit $h$ is reached (or $0$ if its epoch tag differs from `cur_epoch`).
   If $E_h > \text{pos2}_h - \text{seed\_len}$, hit $h$ is immediately skipped without modifying `diag_tab` and without emitting an HSP.
2. **Rightward Ungapped X-Drop (`oldDiagEnd`-Independent)**:
   Scanning rightward from $(\text{pos1}_h, \text{pos2}_h)$ up to $\text{stop\_r\_pos}_h = \min(t_{\text{len}}, q_{\text{len}} + d_h)$ ($\text{max\_right}_h = \text{stop\_r\_pos}_h - \text{pos1}_h$), stock `lastz` computes $(\text{rightScore}_h, \text{rightScanned}_h)$ and updates:
   $$\text{diag\_tab}[b_h] \leftarrow \max(E_h,\; \text{pos2}_h + \text{rightScanned}_h)$$
   Crucially, neither $\text{stop\_r\_pos}_h$, $\text{rightScore}_h$, nor $\text{rightScanned}_h$ depends on $E_h$ (`oldDiagEnd`).
3. **Leftward Ungapped X-Drop (`oldDiagEnd`-Bounded, Read-Only on `diag_tab`)**:
   With left boundary $\text{stop\_l\_pos}_h(E_h) = \max(0, E_h + d_h)$ and scan limit $\text{max\_left}_h(E_h) = \text{pos1}_h - \text{stop\_l\_pos}_h(E_h)$, stock `lastz` computes $\text{leftScore}_h(\text{max\_left}_h(E_h))$.
   - It **never** modifies `diag_tab`.
   - An ungapped HSP candidate is emitted iff $\text{rightScore}_h + \text{leftScore}_h(\text{max\_left}_h(E_h)) \ge \text{hsp\_s}$.

---

## 2. Two-Pass Virtual Target Tiling (`Pass A` + `Pass B`)

### Pass A (`cli_eval_virtual_tile_unblocked_avx512`)
Hits $h \in \{0, \dots, N-1\}$ are grouped into target coordinate tiles $t = \lfloor \text{pos1}_h / B_{\text{tile}} \rfloor$ and evaluated **without** reading or writing `diag_tab`, producing a 16-bit summary `xres[h]` per hit:

- `xres[h]` is set to $\text{rightScanned}_h \in [1, 32]$ **only when all five conditions hold**:
  1. $\text{max\_right}_h \ge 32$ and $\max\_\text{left\_ub}_h = \min(\text{pos1}_h, \text{pos2}_h) \ge 64$;
  2. No `CLS_SENTINEL` (NUL partition separator, IUPAC ambiguity, or out-of-LUT symbol) occurs in any accessed base;
  3. Rightward X-drop terminates strictly inside the first 32 bases (`dropped != 0`), yielding exact $(\text{rightScore}_h, \text{rightScanned}_h)$ with $1 \le \text{rightScanned}_h \le 32 < 65535$;
  4. $\text{need\_left}_h = \text{hsp\_s} - \text{rightScore}_h > 0$;
  5. Unblocked leftward X-drop over up to 64 bases (either proven via the lossless 64-bp VNNI upper bound when it drops within 64 bp, or exact 32/64-bp reverse Kogge-Stone scan that drops within 64 bp) proves an upper bound $U_h < \text{need\_left}_h$ on the unblocked leftward X-drop score $L_h(64)$.
- In **all other cases** (boundary proximity, any sentinel byte, $\text{rightScanned}_h > 32$ or no drop in 32 bp, $\text{need\_left}_h \le 0$, leftward scan not dropping within 64 bp, or $U_h \ge \text{need\_left}_h$), Pass A sets `xres[h] = 0xFFFF`.

**Thread-Safety of Barrier-Free vs. Lockstep Pass A**:
Each worker thread `tid` reads only immutable sequence/LUT buffers (`t_cls`, `q_cls`, `msub64`, `msub8`) and its own private hit buffers (`w_hits_a[tid]`, `w_tile_idx[tid]`), and writes exclusively to `w_xres[tid]`. Therefore, whether threads synchronize via `cli_spin_barrier_wait` between tiles (`lockstep=1`) or advance independently (`lockstep=0`), `w_xres[tid][0..N-1]` is bit-for-bit identical.

---

## 3. Inductive Proof that Pass B Matches Single-Pass Order Identically

**Theorem**: For every $h \in \{0, \dots, N-1\}$, at the completion of step $h$ in Pass B (`for (uint32_t h = 0; h < tot_in; h++)`), both (a) the entire table `diag_tab` and (b) the sequence of emitted HSP records in `my_hsps` are **100% identical** to single-pass sequential execution of $H_0, \dots, H_h$.

**Proof by induction on $h$**:
- *Base ($h = 0$ prior to iteration 0)*: `diag_tab` and `my_hsps` start in the identical initial state.
- *Inductive step*: Assume before step $h$, `diag_tab` and `my_hsps` match single-pass execution after $H_0, \dots, H_{h-1}$. Let $E_h$ be the current `oldDiagEnd` in `diag_tab[b_h]`.

  - **Subcase 1 (`xres[h] != 0xFFFF`)**:
    1. Pass B checks `if (oldDiagEnd > pos2 - seed_len) continue;`. If true, `diag_tab` and `my_hsps` are unchanged — identical to single-pass Rule 1.
    2. Otherwise ($E_h \le \text{pos2}_h - \text{seed\_len} < \text{pos2}_h$):
       - By Pass A conditions (1)–(3), `xres[h]` equals the exact single-pass $\text{rightScanned}_h$ (since rightward X-drop is independent of $E_h$). Thus Pass B updates `diag_tab[b_h]` to $\max(E_h, \text{pos2}_h + \text{rightScanned}_h)$ — **identical** to single-pass Rule 2.
       - Could hit $h$ emit an HSP under the true left boundary $\text{max\_left}_h(E_h)$?
         Observe that for any $E_h \ge 0$, $\text{stop\_l\_pos}_h(E_h) = \max(0, E_h + d_h) \ge \max(0, d_h) = \text{pos1}_h - \min(\text{pos1}_h, \text{pos2}_h)$, so:
         $$0 \le \text{max\_left}_h(E_h) \le \min(\text{pos1}_h, \text{pos2}_h)$$
         In leftward X-drop, truncating the scan earlier at $\text{max\_left}_h(E_h)$ takes the maximum over a prefix $[0, \min(\text{max\_left}_h(E_h), k_{\text{drop}}))$ of the unblocked leftward X-drop trajectory $[0, k_{\text{drop}})$ (where $k_{\text{drop}} \le 64$ by Pass A condition 5). Since the running maximum of a prefix of a sequence cannot exceed the maximum of the full sequence:
         $$\text{leftScore}_h(\text{max\_left}_h(E_h)) \le L_h(k_{\text{drop}}) \le U_h < \text{need\_left}_h = \text{hsp\_s} - \text{rightScore}_h$$
         Hence $\text{rightScore}_h + \text{leftScore}_h(\text{max\_left}_h(E_h)) < \text{hsp\_s}$, so single-pass Rule 3 is guaranteed **not** to emit an HSP. Pass B emits no HSP — **identical** to single-pass Rule 3.

  - **Subcase 2 (`xres[h] == 0xFFFF` fallback to `cli_run_xdrop_batch_leaf`)**:
    Pass B sets `uint32_t cur_h = h;` and invokes:
    ```c
    uint32_t nc = cli_run_xdrop_batch_leaf(
        diag_tab, ep, seed_len, ...,
        sorted, /*n_hits=*/ h + 1u, &cur_h, local_cand);
    ```
    Inside `cli_run_xdrop_batch_leaf`, the loop starts at `hp = sorted + (*cur_h) = sorted + h` and terminates at `hend = sorted + n_hits = sorted + (h + 1u)`, so it executes **exclusively for the single hit $H_h$** against the **exact current `diag_tab` state** produced by $H_0, \dots, H_{h-1}$:
    - It performs the exact `oldDiagEnd > pos2 - seed_len` check on `diag_tab[b_h]`;
    - If not covered, it computes exact $(\text{rightScore}_h, \text{rightScanned}_h)$ and updates `diag_tab[b_h]` immediately before returning;
    - It computes exact $\text{leftScore}_h(\text{max\_left}_h(E_h))$ using the exact `stop_l_pos` derived from `oldDiagEnd = E_h` (including full `cli_sentinel_hit_exact` fallback if `has_sentinel`);
    - If `nc == 1`, Pass B immediately runs `cli_eval_hsp_candidate` and appends the HSP with `ord = ((uint64_t)sorted[h].key << 32) | (0xFFFFFFFFu - hc.pos1)` to `my_hsps` before advancing to $h + 1$.

By induction, after $h = N - 1$, `diag_tab` and `my_hsps` are **100% bit-for-bit identical** to single-pass execution. $\blacksquare$
