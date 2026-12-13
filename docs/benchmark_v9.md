# RabbitCactus `v9` `CAF` 扁平连续数组重构与巨型连通分量内并行化（10-Bird 全量基准报告）

- **发布标签**：`tag v9`（核心代码提交 `3c5c836`，基于 `main` `118f914`）
- **历史对照基线**：
  - `tag v5`（`02a26ef`，详见 [docs/baseline_v5.md](baseline_v5.md)）
  - `tag v6`（`b735ccd`，详见 [docs/benchmark_v6.md](benchmark_v6.md)）
  - `tag v7`（`28362aa`，详见 [docs/benchmark_v7.md](benchmark_v7.md)）
  - `tag v8`（`3a325b8`，详见 [docs/benchmark_v8.md](benchmark_v8.md)）
- **测试平台（`p3`）**：双路 `Intel Xeon Platinum 8373C @ 2.60GHz`（Ice Lake `36C/72T` × 2 = `72` 物理核 / `144` SMT 硬件线程；每路 `54 MiB` 共享 L3；`250 GiB` RAM）
- **精度与等价性铁律**：**Mode 1A（100% 字节级等价，`cmp == 0` / SHA-256 完全一致）**，未改动任何打分、阈值、种子模板、平分规则或校验脚本（`controls/check-maf.py` 与 `--validate` 原样执行）。

---

## 1. 十鸟全基因组（`11.19 Gbp`）全量性能演进与逐字节等价校验

运行目录：`p3:~/workspace/rabbit-cactus/results/p3_birds10_v9`（命令与参数同 `v5`–`v8` 100% 一致：`--maxCores 72 --consCores 72 --validate` + `rabbit-cactus-hal2maf --maxCores 72 --refGenome galGal6 --noAncestors --outType norm --chunkSize 1000000 --batchCount 12`）。

### 1.1 `stock` / `Opt-Toil` / `v3`–`v9` 全量性能演进总表

| 版本 / 里程碑 | Stage 1 `FASTA→HAL` (s) | Stage 2 `HAL→MAF` (s) | 全流程总墙钟 | 总 CPU 线程秒 (`user+sys`) | 平均活跃线程 | 峰值 RSS (GiB) | 相对原版加速比 | 阶段收益对照 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Stock Cactus `v4.0.0`** (`72C`) | `61,958.94` | `348.72` | `62,307.66 s` (**`17.308 h`**) | `2,916,159.14` | `46.80` | `~145.0` | `1.00×` | — |
| **Opt-Toil Cactus `v4`** (`72C`) | `50,627.61` | `304.73` | `50,932.34 s` (**`14.148 h`**) | `2,376,452.60` | `46.66` | `~145.0` | `1.22×` | — |
| **RabbitCactus `v3`** (`72C`) | `22,992.67` | `81.95` | `23,074.62 s` (**`6.410 h`**) | `1,181,478.03` | `51.20` | `88.77` | `2.70×` | — |
| **RabbitCactus `v4`** (`72C`) | `19,884.00` | `97.97` | `19,981.97 s` (**`5.551 h`**) | `1,084,152.62` | `54.26` | `95.51` | `3.12×` | — |
| **RabbitCactus `v5`** (`72C/144T`, `tag v5`) | `14,796.00` | `87.69` | `14,883.69 s` (**`4.134 h`**) | `1,506,857.57` *(SMT)* | `101.24` | `89.64` | `4.19×` | `P0` 基线 |
| **RabbitCactus `v6`** (`72C/144T`, `tag v6`) | `13,982.00` | `75.47` | `14,057.47 s` (**`3.905 h`**) | `1,397,786.65` *(SMT)* | `99.43` | `100.07` | `4.43×` | vs `v5`: `-826.22 s` (`-13.8 min`) |
| **RabbitCactus `v7`** (`72C/144T`, `tag v7`) | `13,413.00` | `86.74` | `13,499.74 s` (**`3.750 h`**) | `1,288,683.44` *(SMT)* | `95.46` | `102.63` | `4.62×` | vs `v6`: `-557.73 s` (`-9.3 min`) |
| **RabbitCactus `v8`** (`72C/144T`, `tag v8`) | `12,320.00` | `54.48` | `12,374.48 s` (**`3.437 h`**) | `1,273,274.50` *(SMT)* | `102.89` | `103.28` | `5.04×` | vs `v7`: `-1,125.26 s` (`-18.8 min`) |
| **RabbitCactus `v9`** (`72C/144T`, `tag v9`) | **`11,846.00`** | **`36.86`** | **`11,882.86 s`** (**`3.301 h`**) | **`1,256,137.38`** *(SMT)* | **`105.71`**<br>*(Stage 1 `105.87`)* | **`103.41`** | **`5.24×`**<br>*(vs Opt-Toil **`4.29×`**)* | **vs `v8`: `-491.62 s` (`-8.2 min`, `1.041×`)**<br>**vs `v7`: `-1,616.88 s` (`-26.9 min`, `1.136×`)**<br>**9 祖先 `CAF` 累计墙钟 `3,246.5 s → 1,554.2 s` (`2.09×`)** |

> **关键进展**：`RabbitCactus v9` 将 `CAF` 与 `pinchesAndCacti` 底层的分块指针双向链表遍历重构为扁平连续数组与 CSR 邻接表，并打破了全基因组跨染色体重复序列形成的“单一巨型连通分量（`>98%` blocks）锁死 1 核”瓶颈。在 **100% 字节级等价（Mode 1A，`cmp == 0`）** 下，9 个祖先 `CAF` 累计墙钟从 `v8` 的 **`3,246.54 s` 压缩至 `1,554.21 s`（净省 `1,692.33 s` / `28.2 分钟`，`2.09×`）**，全节点平均活跃逻辑核从 `103.91 / 144`（`72.16%`）提升至 **`106.61 / 144`（`74.03%`）**，同时全流程总 CPU 线程秒反而减少 **`17,137.1 s`**，端到端总墙钟进一步降至 **`3 小时 18 分 02.86 秒`（`3.301 h`，相对原版 `5.24×`）**。

### 1.2 Mode 1A 逐字节等价性验证结果（`results/p3_birds10_v9/summary.txt` & `check_maf.json`）

| 校验项 | `v9` 实测值 | 与 `v8` / `v7` / `v6` / `v5` / `stock` 对照状态 |
| :--- | :--- | :---: |
| `birds10.hal` 字节大小 | `10,825,339,935` B (`10.082 GiB`，19 个基因组) | **100% 一致** |
| `cmp -s v9/birds10.hal v8/birds10.hal`（及 `v7`） | 返回码 **`0`** (`HAL_CMP_VS_V8=0`, `HAL_CMP_VS_V7=0`) | **`cmp == 0` 逐字节完全相同** |
| `birds10.hal` SHA-256 | `04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4` | **100% `EXACT_OK`** |
| `chicken.maf.gz` 字节大小 | `2,706,643,652` B (`2.521 GiB`，`2,324,734` blocks) | **100% 一致** |
| `cmp -s v9/chicken.maf.gz v8/chicken.maf.gz`（及 `v7`） | 返回码 **`0`** (`MAF_CMP_VS_V8=0`, `MAF_CMP_VS_V7=0`) | **`cmp == 0` 逐字节完全相同** |
| `chicken.maf.gz` SHA-256 | `c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c` | **100% `EXACT_OK`** |
| `ordered_alignment_record_sha256` (`controls/check-maf.py`) | `55d041e332e1e2906f2607045718dab9b145653003db0965d0e44f2a131fb699` | **100% `EXACT_OK`** |
| `raw_uncompressed_sha256` (`controls/check-maf.py`) | `8493f4dabf9c0f62e25fbb7f78cc7489543a24fd5d96f5596df7580719e1c46a` | **100% `EXACT_OK`** |
| `chicken_reference_bases_in_blocks` (`controls/check-maf.py`) | **`1,065,365,425`** | **与 `stock v4.0.0` / `v4`–`v8` 精确相等** |
| `/dev/shm` 共享内存残留 (`shm_leaks`) | **`0`** | **零泄漏** |

---

## 2. `v9` 核心技术体系：`CAF` 扁平数组数据结构与巨型分量内并行化

### 2.1 先剖析后动手：全基因组 `CAF` 真实瓶颈定位（`p3` 36 核单路基线）

在 `p3` 上对 `Anc6`（`634 MB` PAF，`2,356 万 → 980 万` blocks）与 `Anc4`（`1.73 GB` PAF，`4,123 万 → 1,325 万` blocks）做 `CACTUS_CAF_ONLY=1` + `perf record` 剖析发现：
1. **为何 36 核只跑出 `~2.1` 平均活跃核**：全基因组中散在重复序列将几乎所有染色体连成 **1 个覆盖 `>98%` blocks 的单一巨型线程连通分量**，原先按连通分量划分的外层 OpenMP 循环不仅把 98% 工作压在 1 个线程上，还因 `omp_in_parallel() == 1` 禁用了巨型分量内部的并行。
2. **非退火阶段占 `CAF` 总耗时的 `91.3%–94.2%`**：`stCaf_anneal`（存在外群得分序贪心滤波依赖）仅占 `5.8%`（`Anc6` `10.0 s`）至 `8.7%`（`Anc4` `21.4 s`）；其余 `91%+`（`stCaf_finish` `31.6%–35.8%`、`4 × meltChains` `22.2%–29.7%`、`meltRecoverableChains` `21.6%–22.4%`、`melt/trim/join` `6.7%–10.9%`）全部无得分序依赖，可通过扁平数组化与确定性并行彻底加速。

### 2.2 落地的六项 100% Mode 1A 无损重构

1. **扁平 `endRecords` 连续数组 + `blockEpoch` 伪失效修复 + 36 核并行 CSR 块端邻接表（`stPinchGraphs.c`）**：
   - 以单一连续数组 `stPinchBlockEnds *endRecords` 取代 `4096`-chunk 链表，赋予每个 block $O(1)$ 稠密 32-bit 索引 `endId = ((b->ends - endRecords) << 1) | orient`。
   - 分离 `mutationEpoch` 与 `blockEpoch`（`setSuppressGlobalInvalidation2(..., bumpBlockOrder)` + `blocksSorted` 标记），修复 `destroyBlocksJoiningRuns` 删块时误增 `blockEpoch` 导致每轮重新遍历 `8,000 万` 链表段重建 `attachEnds`（占 `Anc4` `19.75%` 总周期）及 `stCaf_finish` 重复 `sortBlockSegments` 的性能缺陷。
   - 36 核并行构建扁平 CSR 块端邻接表（`csrOffsets[]` / `csrTargets[]`）与无等待原子并查集 `threadComponentUnionAtomic`，以 L3 常驻扁平数组 + `uint8_t vis[]` 精确保持原始 DFS 发现序；对 `getRecoverableChains` 使用零堆分配栈/CSR 切片替代数千万次 `stSet` 哈希分配。
2. **32 字节对齐 `stCactusEdgeEnd` 连续内存池与巨型分量内并行 Cactus 建图（`stCactusGraphs.c`, `pinchToCactus.c`）**：
   - 将 `_stCactusEdgeEnd` 从 `56 B` 压缩至 `32 B`（指针低 2 位打包 `linkOrientation` 与 `isChainEnd`，64 字节对齐成对分配使 `getOtherEdgeEnd(e)` 退化为单条 `e ^ 32` 异或指令，零访存）。
   - 为 `stCaf_breakAtTooGreatEnoughMedianSeparation` 补齐 `endData` 记忆化，并将巨型连通分量移出外层 `tc` 并行区，使 `parallelPrememoTandems`、`parallelPrememoMedian`、`collapseToCactus` `8,200 万` 边端 CSR 构建均可跑满全部物理核；消除 `breakChainsByEndsNotInChains` 在 2 度链内节点上的冗余递归与 `2.6 亿` 次 `stList` 堆分配；利用 `minLength == 0 && prop == 0.0` 及 `minLength == INT64_MAX` 代数恒等式跳过 `recoverable`/`meltChains` 中冗余的 `8,000 万` 段链表扫描。
3. **巨型分量内并行原地切边（`trim`）、并行删块合并与并行平凡边界预筛（`stPinchGraphs.c`, `melting.c`）**：
   - 实现 36 核原地 `stPinchThreadSet_trimNonEndBlocksInPlace` 与 `stPinchThreadSet_destroyBlocksJoiningRunsParallel`，以及跨全体线程的 `joinTrivialBoundaries` 只读并行候选预筛 + `(threadIndex, start)` 确定性顺序回放，将 `Anc6` `stCaf_melt` 从 `18.66 s` 压至 **`0.97–1.56 s`（`12×–19×`）**。
4. **两阶段确定性并行 `stCaf_convertCactusGraphToFlowers` + 纯 2 度空叶花零分配直通 + 重型根花并行归并排序（`finishing.c`, `addAdjacencies.c`, `cactus*.c`）**：
   - 对占总数 `>99%`（`Anc6` `~960 万`、`Anc4` `~1,280 万`）注定在 `fillOutFlowers` 末尾被 `flower_destruct` 立即销毁的纯 2 度链内块连接节点，直接保持叶 `Group` 并精确预留 `makeTangles` 消耗的 `2` 个唯一 `Name` ID，跳过上千万次 `Flower`/`End`/`stList` 分配与 `CactusDisk` AVL 树插删，内存峰值下降 `3.2 GB`。
   - 串行骨架仅预留完全一致的连续 `Name` 区间（`3 + 3 * degree`），随后 **Pass A** 跨 `1,325 万` blocks 并行构造 `~1 亿` `Segment`，**Pass B** 对轻型花跨花并行、对重型根花（`>5,300 万` `Cap`）做花内 36 核无锁前缀定位 + `8192`-slot L1 序列去重过滤 + Siebert-Träff 对角线分割并行归并排序 + 无竞态并行 `cap_linkAdjacentAssumedClear`，将 `Anc6` `stCaf_finish` 从 `61.54 s` 压至 **`10.85 s`（`5.67×`，其中 `Pass B` 从 `29.55 s` 降至 `1.32 s`）**，`Anc4` `stCaf_finish` 从 `77.38 s` 压至 **`16.20 s`（`4.78×`）**。
5. **`BAR` 外层 OpenMP 嵌套调用安全防护（`!omp_in_parallel()`）**：
   - `BAR` 子花线程内会并发调用 `stPinchGraphs` 与 `CAF`；所有内部并行入口统一通过 `!omp_in_parallel()` 防护并对 `numNodes <= 64` 小花走纯栈缓冲快速路径，既根除了含 `melGal5`（`231,286` 条短序列）大子花在嵌套区内的分块越界隐患，又消除了 `BAR` 内部数千万次无效 `GOMP_parallel` 团队进出开销。
6. **双路服务器 NUMA 单路本地 `CAF` → 双路满载 `BAR` 拓扑感知调度（`rc_dag_scheduler.cpp`）**：
   - `p3` 实测指针密集的 `CAF` 锁定单路 NUMA（`36C` + 本地 `54 MiB` L3，与 `anneal` 页分配同路）比跨双路 UPI（`72C`）快 `11.7%`（`Anc6` `68.75 s` vs `76.81 s`）。调度器在多路服务器上自动将全节点祖先 `CAF` 绑定单路物理核，进入 `BAR` 握手瞬间无缝扩展至双路 `144T` SMT。

---

## 3. 单祖先隔离实测与 10-Bird 全流程 9 祖先分阶段实测对比

### 3.1 单祖先 36 核隔离 `CAF` 分阶段实测（`p3` Socket 1 `taskset -c 36-71 --threads 36`）

| 祖先与规模 | 子阶段 | 改造前 36C 基线 (s) | **`v9` 36C 实测 (s)** | 单阶段加速比 |
| :--- | :--- | :---: | :---: | :---: |
| **`Anc6`**<br>(`634 MB` PAF,<br>`23.56M → 9.80M` blocks) | `stCaf_anneal` | `10.016` | **`5.572`** | `1.80×` |
| | `4 × stCaf_meltChains` (`2, 32, 256, 2048`) | `38.172` | **`28.046`** | `1.36×` |
| | `stCaf_melt` (`trim + filter + join`) | `18.660` | **`1.558`** | **`11.98×`** |
| | `stCaf_meltRecoverableChains` (`3` iters) | `38.473` | **`19.111`** | **`2.01×`** |
| | `stats + breakup + sort-blocks` | `4.979` | **`1.561`** | **`3.19×`** |
| | **`stCaf_finish`（图构建 + 花层级转换）** | **`61.544`** | **`10.851`** | **`5.67×`** |
| | **`Anc6` `CAF` 合计** | **`171.896`** *(v8 生产 `418.41`)* | **`68.745`** | **`2.50×`** *(vs v8 生产 `6.09×`)* |
| **`Anc4`**<br>(`1.73 GB` PAF,<br>`41.23M → 13.25M` blocks) | `stCaf_anneal` | `21.418` | **`13.540`** | `1.58×` |
| | `4 × stCaf_meltChains` (`2, 32, 256, 1024`) | `72.717` | **`58.650`** | `1.24×` |
| | `stCaf_melt` (`trim + filter + join`) | `16.498` | **`1.848`** | **`8.93×`** |
| | `stCaf_meltRecoverableChains` (`4` iters) | `52.895` | **`39.305`** | `1.35×` |
| | `stats + breakup + sort-blocks` | `4.064` | **`2.353`** | `1.73×` |
| | **`stCaf_finish`（图构建 + 花层级转换）** | **`77.379`** | **`16.202`** | **`4.78×`** |
| | **`Anc4` `CAF` 合计** | **`245.062`** *(v8 生产 `672.22`)* | **`132.076`** | **`1.86×`** *(vs v8 生产 `5.09×`)* |

### 3.2 10-Bird 全流程 9 个祖先 `[M::rc_cons_timing]` 实测对比（`v8` vs `v9`）

> 注：在 10-Bird 全流程中，`Anc8`、`Anc6`、`Anc3`、`Anc7`、`Anc4`、`Anc5` 的 `CAF` 以 `8` 浮动线程在双路 `LASTZ` 满载期间后台流水重叠执行，`Anc1`、`Anc2`、`Anc0` 在 `LASTZ` 排空后独占 Socket 0 `36` 物理核执行。

| 祖先 | `v8` `caf_wall_s` (`avg_cores`) | **`v9` `caf_wall_s` (`avg_cores`)** | `CAF` 加速比 / 净省 | `v8 → v9` 单祖先 `total_wall_s` | `v8 → v9` 完工墙钟时刻 (s) | 关键路径提前量 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`Anc8`** | `292.92 s` (`1.35C`) | **`193.41 s` (`2.69C`)** | **`1.51×` (`-99.51 s`)** | `884.69 → 747.46 s` | `+1,813.8 → +1,676.4` | **`-137.4 s`** |
| **`Anc6`** | `418.41 s` (`1.26C`) | **`161.33 s` (`2.39C`)** | **`2.59×` (`-257.08 s`)** | `778.88 → 431.04 s` | `+2,069.7 → +4,034.6` *(让路主脊柱 Anc7 LASTZ)* | — |
| **`Anc3`** | `255.78 s` (`1.43C`) | **`154.21 s` (`2.49C`)** | **`1.66×` (`-101.57 s`)** | `637.91 → 696.77 s` *(36C vs 138T BAR)* | `+6,922.9 → +4,521.7` | **`-2,401.2 s` (`-40.0 min`!)** |
| **`Anc7`** | `555.89 s` (`1.27C`) | **`172.37 s` (`2.56C`)** | **`3.22×` (`-383.51 s`)** | `1087.61 → 833.65 s` | `+4,232.5 → +5,048.0` *(与 Anc3 双路交错)* | — |
| **`Anc4`** | `672.22 s` (`1.19C`) | **`295.45 s` (`2.29C`)** | **`2.28×` (`-376.77 s`)** | `1168.87 → 786.66 s` | `+8,216.0 → +6,330.8` | **`-1,885.2 s` (`-31.4 min`!)** |
| **`Anc1`** | `259.49 s` (`3.55C`) | **`150.79 s` (`9.25C`)** | **`1.72×` (`-108.70 s`)** | `765.60 → 569.68 s` | `+8,529.8 → +9,051.0` | — |
| **`Anc5`** | `486.84 s` (`1.22C`) | **`286.29 s` (`2.35C`)** | **`1.70×` (`-200.55 s`)** | `760.62 → 673.74 s` | `+10,130.2 → +9,826.7` | **`-303.5 s`** |
| **`Anc2`** | `194.02 s` (`2.10C`) | **`94.15 s` (`8.05C`)** | **`2.06×` (`-99.87 s`)** | `368.57 → 272.74 s` | `+11,386.9 → +10,989.0` | **`-397.9 s`** |
| **`Anc0`** | `110.98 s` (`1.94C`) | **`46.21 s` (`6.52C`)** | **`2.40×` (`-64.77 s`)** | `233.80 → 164.85 s` | `+12,085.2 → +11,619.1` | **`-466.1 s`** |
| **9 祖先累计** | **`3,246.54 s`** | **`1,554.21 s`** | **`2.09×` (`-1,692.33 s`)** | **`6,686.54 → 5,176.59 s` (`-1,510.0 s`)** | **Stage 1: `12,320 → 11,846 s`** | **全流程 `-491.62 s`** |
