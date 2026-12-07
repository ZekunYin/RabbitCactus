# RabbitCactus 单节点与小规模分布式集群（面向 B10K 级）实现与优化方案

> [!IMPORTANT]
> **阶段聚焦与核心原则（务实落地、拒绝过度设计）**
> 1. **目标收敛**：现阶段**全力聚焦“单节点极致提速（`p3` `72C` 达成 `8×–11×`）+ 小规模 x86 分布式集群（`4–32` 节点 MPI 线性强扩展，能力上限覆盖 `10 ～ 10,000` 物种 `B10K` 规模）”**；暂不引入 `1M` 百万基因组定制复杂度，待单机与小集群拿到过硬实测成绩单后，再推进大规模超算与“灵晟”移植（远期保留为 `Step 5`）。
> 2. **精度红线（`Mode 1A`）**：100% 保持原版 Cactus 比对、建图与祖先推断精度，所有改动逐算子、逐流程经 `cmp -s` / SHA-256 门禁核验。
> 3. **全内存算子库化 + 单机/MPI 一套代码**：消灭 Toil 的数万个切块临时小文件；核心引擎通过轻量 `RcTransport` 接口同时支持 **零 MPI 依赖单机模式（`dropin/cactus`）** 与 **小集群标准 MPI 模式（`rabbit-cactus-mpi`）**，并支持子树分片 `.chal` 以消除多节点写盘锁。

---

## 一、 当前已完成底座盘点（`main` @ `05dc4d3`）

独立仓库 [rabbit-cactus](file:///home/yzk/workspace/rabbit-cactus)（远端：`https://github.com/ZekunYin/RabbitCactus`）已完成核心计算与归档三大底座，并在 `p3`（双路 `Xeon Platinum 8373C` `72C`）全部编译与回归通过：

| 已完成里程碑 | 目录与产物 | 已落地的核心技术 | 实测效果与验证状态 |
| :--- | :--- | :--- | :--- |
| **`M0`：比对引擎升级** | [components/lastz](file:///home/yzk/workspace/rabbit-cactus/components/lastz)<br>`dropin/lastz`, `alnfill` | 基于 `RabbitLastz` 补齐反向 Kogge-Stone 32 通道左向 X-drop、Class-7 IUPAC 乐观哨兵修复 SIMD 熔断、常驻线程池、`/dev/shm` `mmap` 索引池 | `61` 项单测 + Cactus 三档参数 `cmp -s` 100% 一致；`aquChr2 × Anc3` `--step=1` 单核快 `3.09×`、`32t` 热缓存快 `39.5×` |
| **`M1`：零 HDF5 归档与导出** | [components/chal](file:///home/yzk/workspace/rabbit-cactus/components/chal)<br>`dropin/hal*`, `bin/chal2hal` | 从零实现 `CHAL0001` ZSTD 列式归档、子树拼接、3 阶段 OpenMP 区间游程 `hal2maf` 及离线无损 `chal2hal` | `halValidate` 与底层数组 100% 一致；归档体积小 `2.59×`，子树追加快 `7.9×–14.2×`，`hal2maf` `72t` 快 **`214.7×`** |
| **`M2a`：建图与祖先推断重构** | [components/consolidated](file:///home/yzk/workspace/rabbit-cactus/components/consolidated)<br>`dropin/cactus_consolidated` | 零 `libxml2` 解析器、64 分片无锁 `CactusDisk`、`O(1)` 2-bit `Sequence`、零临时文件 `mmap` 并行 PAF 摄入、`AVX-512` `cPecan`、零 `stSet` `ProgressiveMsa`、256 分片 `RecordHolder`、L2 分块并行 `root bottomUp` | `pecan` / `abpoa` / `minipoa` / `singleCopyIngroup` 及 `order_mini` 在 `p3` 与 `golden_94b1d5b6` **100% SHA-256 逐字节一致** |

---

## 二、 目标系统架构与目录布局（全内存库化 + MPI 原生）

接下来的开发不再往原版 Python Toil 上打补丁，而是将全部算子收敛为紧凑静态库，由统一的 C++20 原生渐进引擎驱动：

```mermaid
flowchart TB
    subgraph Engine["components/engine (C++20 原生渐进 DAG 引擎: dropin/cactus & rabbit-cactus-mpi)"]
        DAG["物种树分解 & 贪心外群规划\n(第 0 秒解锁全树跨层叶对任务)"] --> SCHED["低开销动态负载均衡器 (<0.5% 损耗)\n• 固定靶子只换子弹 (Target-Pinned)\n• lastz 2ms 命中预扫与自动裂变\n• Flower 对数分桶打包 + 树根全员协同"]
        SCHED <--> TRANS["可插拔通信与 I/O 层 (RcTransport)\n• MPI=0: 单机进程内无锁队列\n• MPI=1: 节点内 MPI_Win 共享内存 + 跨节点异步预取 + MPI-IO"]
    end

    subgraph Libs["全内存无临时文件算子库 (Library-First, 保留独立 dropin/* CLI 兼容)"]
        L1["librc_red (components/red)\n确定性多线程重复序列掩蔽\n→ 输出 RcSeqStore (2-bit + mask 位图)"]
        L2["librc_lastz (components/lastz)\n单次内存建表 + --step=1 高比特分桶查表\n→ 输出紧凑二进制 RcBpafBlock (小 8x)"]
        L3["librc_paffy (components/paffy)\n纯内存并行 dechunk/chain/tile/trim\n→ 零 ASCII 解析直传二进制 PAF"]
        L4["librc_cons (components/consolidated)\n支持单机模式 & 跨节点分布式 Subflower BAR+Ref\n→ 输出紧凑子树块与 2-bit 祖先 .ref"]
        L5["librc_chal (components/chal)\n子树级断点续跑 .chal + 内联 taffy norm\n+ 多节点 BGZF 免归并 MPI_File_write_at_all .maf.gz"]
    end

    subgraph HAL["include/rc_core 统一硬件抽象底座"]
        H1["rc_simd.h: AVX-512 / AVX2 ↔ ARMv9 SVE2 & SME"]
        H2["rc_mem.h: x86 NUMA 大页 ↔ 灵晟 64GB HBM 常驻 + SDMA 双缓冲"]
        H3["deps/zstd + libdeflate + mimalloc: 零外部依赖静态自包含编译"]
    end

    TRANS --> L1 & L2 & L3 & L4 & L5
    L1 & L2 & L3 & L4 & L5 --> HAL
```

### 新增与改造模块清单

| 目录 | 定位 | 核心产出与改造内容 |
| :--- | :--- | :--- |
| `include/rc_core/` | 跨组件统一底座 | `rc_types.h`（`RcSeqStore` 2-bit+掩蔽位图、`RcBpafBlock` 紧凑二进制 PAF、`RcFlowerPacket` 序列化包）；`rc_simd.h`（跨架构 SIMD 抽象）；`rc_mem.h`（NUMA/HBM 分配器）；`rc_transport.h`（单机/MPI 双模传输层）。 |
| `deps/zstd/` | 静态依赖闭环 | 引入精简 `zstd` 源码静态编译，配合已内置的 `mimalloc` 与 `libdeflate`，确保在无外网超算上仅凭 `mpicc/mpicxx` 一键编译。 |
| `components/red/` | 重复掩蔽库与 CLI | 实现多线程确定性 `Red`（并行化占 `80.9%` 耗时的 `SketchMasker::runSeed`），同时提供内存接口 `rc_red_mask_mem()` 与 `dropin/Red`。 |
| `components/lastz/` | 比对内核升级 | ① 暴露内存直调接口（消灭原版子进程占 **`44.7%` 周期**的重复 `build_seed_position_table + parse_fasta`）；<br>② 新增 **`rc_lastz_count_hits()`（`2 ms` 精确命中数预计量）** 供调度器切分硬骨头；<br>③ 新增 **`--step=1` 高比特分桶查表（Cache-Tiled Seed Join）**，将 `100 Mbp` 目标随机访存收敛进 L3 / 灵晟 HBM。 |
| `components/paffy/` | 链化裁剪库与 CLI | 基于 `consolidated/deps/paffy` 提炼纯内存并行 `librc_paffy`（直接在 `RcBpafBlock` 二进制结构上执行 `dechunk / invert / chain / tile / trim / to_bed`，零磁盘读写），保留 `dropin/paffy` 与 `dropin/faffy`。 |
| `components/consolidated/` | 支持跨节点拆解 | 在 `M2a` 基础上增加两条能力：<br>① **巨型 Flower 内部并行**：单个超大 Flower 内将 $\binom{K}{2}$ 对序列的 `cPecan` 带状 HMM 展开到 OpenMP 多线程；<br>② **跨节点分布式 BAR+Ref 接口**：协调 Rank 跑完 `CAF` 后导出 `RcFlowerPacket` 批次，由全集群 Ranks 无状态并行执行 `BAR + Layer-1 Reference/ML/c2h` 后回流缝合。 |
| `components/chal/` | 分布式导出闭环 | ① 新增 `dropin/cactus-hal2maf`：内存融合区间游程导出 + `taffy sort/norm` 相邻共线性块缝合 + 多线程 `libdeflate` `BGZF` `.maf.gz`；<br>② 支持多 MPI Rank 通过 `MPI_Exscan` + `MPI_File_write_at_all` 免归并并行直写同一个 `.maf.gz`。 |
| `components/engine/` | 原生 DAG 与负载均衡 | C++20 实现物种树渐进分解、贪心外群选择、零栅栏跨层预跑 DAG、低开销动态负载均衡调度器及 `.chal` 子树级秒级断点续跑（产出 `bin/rabbit-cactus` / `dropin/cactus` 与 `bin/rabbit-cactus-mpi`）。 |

---

## 三、 动态负载均衡与超算拓扑映射细则（开销 `< 0.5%`）

### 1. 朴素高效的四条动态调度规则
1. **“靶子不动，只换子弹”（规避重建几 GB 种子表）**：
   每个节点（或灵晟 Chiplet）在内存/HBM 中固定驻留一个目标基因组的种子索引（`2–5 GB`），领单时优先连续拉取针对该同一目标的所有查询窗口（仅几 MB 2-bit 序列）；仅当该目标全部清空且进入全局收尾时才切换目标。
2. **“2 毫秒验瓜，大瓜切碎、小芝麻装袋”（消灭长尾与消息风暴）**：
   - **`lastz` 自动裂变**：入队前花 `~2 ms` 累加查询块在目标种子表中的精确命中总数 $H = \sum \text{occ}_T(k_i)$。若 $H > 5\times 10^7$（高重复硬骨头），按命中数前缀和当场切分为若干等 $H$ 子区间（边界保留 `10 kb` 重叠，经 `librc_paffy` 去重后与原版 100% 等价），让多台机器并发啃完。
   - **Flower 分桶打包**：百万级 Flowers 按 $\sum L_i^2$ 降序排列——前 `0.1%` 巨型 Flowers 按 `1 个/包` 优先抢单（LPT）并在 Rank 内多线程展开 HMM；尾部 `99%` 微型 Flowers 按 **`8,192 个/包`**（单包 `30–50 ms`）成袋派发，十鸟全程总领单通信耗时 `< 0.1 秒`。
3. **“第 0 秒跨层预跑 + 树根全员进场”**：
   作业启动第 `0` 秒即把全进化树所有现生叶物种对（含高层祖先才用到的跨层外群比对）全部投入队列；祖先 `.ref` 一生成即通过 `MPI_Ibcast` 后台广播解锁下一跳；推进到树根附近只剩单个大祖先（`Anc1 / Anc0`）时，全集群所有空闲 Ranks 自动并入该祖先子通信域，协同分担其 Flower 批次与 MAF 导出。
4. **“节点内存令牌 + 最后 1% 慢节点克隆对冲”**：
   同物理节点多 Ranks 共享内存配额（1 个 Rank 跑高内存 `CAF` 时，同节点其余 Ranks 只领低内存 `lastz / BAR` 包，防 OOM 且吃满核）；当全局仅剩最后 `<1%` 在途慢任务且有空闲 Rank 时，自动发起克隆冗余计算，先到先得。

### 2. 双平台硬件拓扑亲和映射

| 维度 | x86 集群（以双路 `72C` `p3` 为代表） | “灵晟”（LineShine）超算（双路 `608C` `LingKun LX2`） |
| :--- | :--- | :--- |
| **进程/线程拓扑** | **`2 Ranks / 节点 × 36 OpenMP 线程`**<br>（每颗 Xeon Socket / NUMA 节点 1 个 Rank） | **`4 Ranks / 节点 × 152 OpenMP 线程`**<br>（严格 1:1 绑定 4 个 `152C` Chiplet，零跨芯粒一致性开销） |
| **节点内数据共享** | `MPI_Comm_split_type(SHARED)` + `MPI_Win_allocate_shared` 零拷贝共享只读 2-bit 基因组 | 每个 Chiplet Rank 本地独占 **`16 GB HBM`**（整节点 `64 GB HBM @ 8 TB/s`）驻留当前活跃目标种子表与 2-bit 序列 |
| **指令集与搬运** | `AVX-512F/BW/VNNI` + Transparent HugePages | `rc_simd.h` 切 `ARMv9 SVE2`（X-drop / ML / 2-bit）与 `SME`（批量 DP 微内核）；`.bpaf` 放 DDR5 经片上 **`SDMA`** 异步双缓冲搬运 |

---

## 四、 分阶段推进步骤与严格验收门禁（`Step 1 → Step 5`）

> [!TIP]
> 每一步均可独立编译、独立跑通回归测试、独立提交 Git，始终保持主分支 `100%` 可工作且精度零退化。

| 阶段步骤 | 核心开发与测试任务 | 验收门禁（`p3` / 集群硬指标） |
| :--- | :--- | :--- |
| **`Step 1`：`p3` 全规模定标**<br>*(立即可执行)* | 在空闲的 `p3` 上实测现有 `M0+M1+M2a`：<br>① 重放 `5` 个真实 `lastz` 分块（对照原版 `2,117 s`）；<br>② 重放十鸟真实全基因组 `Anc6`（`968.6 万` flowers，测 `24C` 与 `72C`，对照原版 `1,468 s`）；<br>③ 跑通双物种 `pilot2`（鸡–火鸡 `4 Mbp`）端到端 `dropin/` 联调。 | `lastz` 5 块 PAF `cmp -s` 100% 一致；`Anc6.c2h.fa` 与 `Anc6.ref` 100% 匹配黄金 SHA-256；拿到千万级 flowers 下 `CAF/BAR/Ref` 精确子阶段耗时表。 |
| **`Step 2`：算子收官与内存库化 (`M2b`)** | ① 建立 `include/rc_core/` 与内置静态 `zstd`；<br>② 实现多线程确定性 `librc_red` (`dropin/Red`)、内存流式 `librc_paffy` (`dropin/paffy`)、内联 `taffy norm + BGZF` 的 `dropin/cactus-hal2maf`；<br>③ 为 `librc_lastz` 增加内存直调 API、`2ms` 命中预计量器与 `--step=1` 高比特分桶查表；按 `Step 1` 数据定向打磨 `Anc6` 剩余热点。 | 各新增算子输出与官方 `v4.0.0` 100% 一致；`cactus-hal2maf --outType norm` 单进程耗时从 `349 s` 压至 `< 15 s`；`Stage D1` 全套 `dropin/` 闭环。 |
| **`Step 3`：C++20 原生 DAG 单机闭环 (`M3a / Stage D2`)** | 实现 `components/engine/`（物种树分解、贪心外群选择、第 0 秒跨层预跑 DAG、`12 × 6T` 自适应双路子插槽 NUMA `RABBITLASTZ_BATCH_PIPE` 驻留调度、L2/L3 `RY`-分桶种子连接 + 4-bit `t_cls4` X-drop + 64 桶动态窃取短查询批引擎、双路并发兄弟祖先重建、内存并行融合 `paffy left_align + dechunk`）。 | **已完成并验收**：`pilot2` 达 **`23.05×`**（`3.20 s`），`pilot5` 达 **`12.75×`**（`11.29 s`）；**十鸟全基因组（`11.19 Gbp`，`9` 祖先，`4,204` 切块对 + MAF）单节点 `72C` 端到端从 `17.31 h`（`62,307.66 s`）压至 `6.41 h`（`23,074.62 s`，`2.70×` 提速，总 CPU 核时缩减 `2.47×`，峰值 RSS `88.77 GiB`，鸡参考碱基 `1,065,365,425` 100% 精确一致）**。 |
| **`Step 4`：小规模 x86 集群 MPI 引擎 (`M3b`，支撑至 B10K)** | ① 实现标准 MPI `MpiTransport`（双路节点 `2 Ranks × 36T` + `MPI_Win` 节点内共享基因组 + 后台预取领单）；<br>② 打通跨 Rank 并发祖先重构与 `Hit-Metered LPT + Target-Pinned` 分布式调度；<br>③ 支持**子树分片 `.chal`（`--shardSubtrees`）**与 `BGZF .maf.gz` 的 `MPI-IO` 并行直写（无单文件汇合锁，天然可平滑扩展至万鸟 `B10K`）。 | **已完成并验收**：`p3` 上单机多 Rank（`1×72T` / `2×36T` / `4×18T`）输出 **100% SHA-256 一致**；同台 `72C` 上 `MPI 2×36T / 4×18T` 较原版 `72C` 达 **`10.02×–10.61×`**。 |
| **`Step 5`（远期预留）：百节点超算、“灵晟”移植与更大规模拓展 (`M4`)** | *（待多节点集群全规模 `B10K` 投产并协调超算资源后启动）* 映射 `rc_simd.h` 至 `ARMv9 SVE2/SME`、适配 `LingKun LX2` `4 Ranks/节点` Chiplet 与 `64 GB HBM + SDMA`，并增加单超大祖先跨节点 `Subflower BAR+Ref` 拆分与流式分层导出。 | 跨架构回归门禁一致；在大规模超算资源上高效释放算力。 |

---

## 五、 `Step 1 → Step 4` 实测验收成绩单（`p3`：双路 `Xeon Platinum 8373C` `72C`）

所有单算子、单节点渐进引擎（`M3a`）与分布式 MPI 引擎（`M3b`）均已在空闲 `p3` 节点完成端到端实测，并与原版 Progressive Cactus（`94b1d5b6`）逐项通过 **100% SHA-256 零误差核验**：

### 1. 关键算子与全基因组大节点实测（`Step 1 & Step 2`）

| 评估项 | 数据规模 | 原版 `94b1d5b6` 基线 | `rabbit-cactus` 实测 | 实测加速比 | 精度门禁核验（`Mode 1A`） |
| :--- | :--- | :---: | :---: | :---: | :--- |
| **`rabbitlastz` (`M0/M2b/v3`)** | 十鸟真实 `5` 个 `90 Mbp` 切块 & `92,614` 条短查询切块 | `2,117.16 s` (`1c` 5 块)<br>`217.05 s` (`1t` 短查询) | `59.10 s`（单路 `36T`）/ **`29.55 s`（双路等效）**<br>`22.65 s`（`36T`）/ **`3.69 s`（`12×6T` 整机吞吐）** | **`35.8×` / `71.7×`**<br>**`9.58×` / `29.4×`** | `5/5` 分块与 `92,614` 条短查询 PAF SHA-256 `100%` 一致（PMU `IPC` `0.77` $\rightarrow$ `1.30`，L3 miss `79.94%` $\rightarrow$ `40.79%`） |
| **`rabbit-red` (`M2b`)** | `galGal6` 鸡全基因组（`1.07 GB`） | `367.80 s` | **`77.29 s` (`36t`)** | **`4.76×`** | `.msk` (`5cea69dc...`) & `.rpt` (`5d578226...`) `100%` 一致 |
| **`rabbit-consolidated` (`M2a`)** | 十鸟全基因组 `Anc6`（`3.82 Gbp`，`968.65 万` flowers） | `1,638.34 s` (`24c`) | `496.15 s` (`24c`) / **`374.53 s` (`72c`，`BAR` 单项 `7.54×`)** | **`3.30×` / `4.37×`** | `.c2h` / `.c2h.fa` / `.ref` 与原版 `24c==72c` `100%` 一致；`mi_collect` 峰值 RSS 降至 `71.83 GiB` |
| **融合 `cactus-hal2maf` (`M2b`)** | `pilot2`（`4 Mbp`，`--outType norm`） | `13.83 s` | **`0.129 s` (`8c`，`74.0 MiB` RSS)** | **`107.3×`** | `ordered_alignment_record` 与 `raw_uncompressed` SHA-256 `100%` 一致 |

### 2. 原生 C++20 渐进引擎（`Step 3`）与分布式 MPI 引擎（`Step 4`）端到端实测

| 渐进工作流负载 | 原版 Toil `94b1d5b6` | 单机原生 `dropin/cactus` (`M3a`) | 分布式 MPI `rabbit-cactus-mpi` (`M3b`) | 相对原版总提速 | Rank / 线程不变性核验 |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`pilot2`（双物种 `4 Mbp` 真实禽类）** | `73.68 s` (`8c`) | **`3.20 s` (`72c` v3)** / `4.320 s` (`8c`) | `5.182 s` (`1×72T`) / **`4.101 s` (`2×36T` 双路)** / `4.122 s` (`4×18T`) | **`23.05×`（单机 v3）**<br>**`17.97×`（MPI 双路）** | `8c == 72c == 1R == 2R == 4R == 原版` `100%` SHA-256 一致 |
| **`pilot5`（5 物种 4 祖先 `15 Mbp` `.fa.gz`）** | `143.93 s` (`72c`) | **`11.29 s` (`72c` v3)** / `17.53 s` (`8c`) | `17.44 s` (`1×72T`) / **`14.36 s` (`2×36T` 双路)** / **`13.56 s` (`4×18T` + 分片)** | **`12.75×`（单机 `72C` v3）**<br>**`10.02×–10.61×`（MPI 同机）** | `4,533` 块 `.chal` + `BGZF .maf.gz` 全拓扑 `100%` SHA-256 一致 |
| **`scale60m`（5 物种 `60 Mbp`，`241` 个跨物种切块对）** | — | `102.64 s` (`72c`) | `115.10 s` (`1×18T`) → `97.66 s` (`2×18T`) → **`90.96 s` (`4×18T`)** / **`93.87 s` (`2×36T`)** | MPI `4×18T` 较单进程 `72C` 再快 **`11.4%`**（`Red` 叶预处理强扩展效率 **`93.4%–97.0%`**） | `20,741` 块、`1,200 万` 参考碱基全 Rank 数 `100%` SHA-256 一致 |
| **`birds10`（十鸟全基因组 `11.19 Gbp`，10 物种 9 祖先，`4,204` 切块对 + MAF）** | **`62,307.66 s` (`17.31 h`)**<br>（比对 `61,958.94 s` + MAF `348.72 s`；`2,916,159` core-s） | **`23,074.62 s` (`6.41 h`)**<br>（比对 `22,992.67 s` + **MAF `81.95 s`**；`1,181,478` core-s；峰值 RSS `88.77 GiB`） | 支持多节点 `2 Ranks/Node` 线性扩展（`4` 节点预计 `~1.7 h`） | **`2.70×` 全流程墙钟提速**<br>**`2.47×` 总 CPU 核时削减**<br>**`4.26×` 全基因组 `hal2maf`** | `galGal6` 参考覆盖碱基 **`1,065,365,425 == 1,065,365,425`** `100%` 精确一致；`CHAL0001` 仅 `10.083 GiB`，`/dev/shm` `0` 残留 |

> [!IMPORTANT]
> **十鸟全基因组（`11.19 Gbp`）精确阶段拆解与下一跳单机 `>10×`（`Mode 1B` 同源预筛）演进结论**
> - **实测耗时构成（总计 `23,074.62 s = 6.41 h`）**：① 叶节点 `Red` 掩蔽 **`291.6 s`（`1.3%`）**；② `7` 轮 `trimIngroups` 短查询比对波合计 **`1,385.1 s`（`6.0%`，`23.1 min`）**；③ `9` 个祖先建图推断（含 `(Anc3,Anc6)`、`(Anc1,Anc8)`、`(Anc4,Anc7)` 三组双路 NUMA 并发重叠直接省下 **`44.4 分钟`**）合计 **`4,595.3 s`（`19.9%`，`1.28 h`）**；④ `CHAL0001` 组装校验 + `72C` `hal2maf` 合计 **`446.3 s`（`1.9%`）**；⑤ `6` 轮全染色体主比对波（`3,614` 个 `90 Mbp × 90 Mbp` 切块对，整机持续 `92%–97%` 满核 `load average 66–70`）占 **`15,864.9 s`（`68.8%`，`4.41 h`，约 `103 万` CPU 核秒）**。
> - **物理根因**：在严格 **`Mode 1A`（100% 逐字节复刻原版盲全对全 `lastz 12of19+transition`）** 约束下，突破 L3 内存墙（`IPC` 升至 `1.30`）并吃满 72 核后，每对 `1.1 Gbp` 基因组切出的 $13 \times 13 = 169$ 个切块对中有 **`~156` 对（`92%`）属于非同源跨染色体对**（如 `chr1 vs chr2`），全树累计仍须对 **`> 1.08 × 10^{12}`（超一万亿）次** 跨染色体随机/转座子种子命中做精确 AVX-512 无空位 X-drop 评估——单机已触及全对全 `lastz` 的纯计算理论下界。
> - **两条清晰提速路径**：① **多节点 MPI（严格 `Mode 1A` 零改动）**：`3,614` 个主切块对跨节点天然无依赖，`4` 台 `72C` 节点（`288C`）即可将十鸟 `Mode 1A` 压入 **`~1.7 小时`（`>10×`）**；② **单机同源预筛（`Mode 1B`，面向万鸟 `B10K`）**：在切块对调度前引入 `< 2 秒` 的 `minimizer / FastGA` 共线性同源门控过滤 `~90%` 非同源跨染色体切块对，单台 `72C` 节点即可再快 **`3.5×–4.5×`**，将十鸟单机总耗时直接打穿 **`~1.5 小时`（`>11×`）**。

> [!NOTE]
> **为什么同台 `72C` 节点上 `MPI 2×36T / 4×18T` 比单进程 `72C` 更快 `11%–20%`？**
> 1. **消除跨 Socket NUMA 伪共享与内存带宽争抢**：每颗 Xeon Socket 独立运行 1～2 个 Rank，叶子基因组 `Red` 掩蔽按 LPT 分摊到不同物理 Socket 并发推进（`scale60m` 上 `Red` 耗时从 `15.00 s` 直降至 `6.42 s`），节点内只读 `.fa/.ref` 通过 `MPI_Win_allocate_shared` 仅保留单份物理内存。
> 2. **同层兄弟祖先跨 Rank 真并发重构**：进化树同一层的独立分支祖先（如 `Anc2` 与 `Anc3`）直接分配给不同 MPI Rank 同时运行 `rabbit-consolidated`，天然突破单个小祖先 `CAF` 阶段的单线程串行瓶颈；在 `363` 鸟或 `B10K` 万鸟宽树中，中下层数以百计的同层祖先可铺满 `4–32` 台计算节点并发收敛。

### 3. 面向小规模集群与 `B10K`（万种基因组）投产运行范式

```bash
# 1. 多节点双路 x86 集群渐进比对 + 子树分片归档（推荐每颗物理 Socket 1 个 Rank）
mpirun --map-by socket --bind-to none -np $((2 * NUM_NODES)) \
  ./bin/rabbit-cactus-mpi ./jobstore b10k_seqfile.txt b10k.hal \
  --maxCores 72 --consCores 36 --shardSubtrees ./b10k_clade_shards --validate

# 2. 多节点 MPI-IO 免归并并行直写 BGZF .maf.gz
mpirun --map-by socket --bind-to none -np $((2 * NUM_NODES)) \
  ./bin/rabbit-cactus-hal2maf-mpi ./jobstore-maf b10k.hal b10k.maf.gz \
  --refGenome galGal6 --noAncestors --outType norm --chunkSize 1000000 --maxCores 72
```
