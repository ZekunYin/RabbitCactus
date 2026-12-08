# RabbitCactus 单节点与小规模分布式集群（`v4` 架构与面向 B10K 级）实现与实测总结

> [!IMPORTANT]
> **阶段聚焦与核心原则（务实落地、零精度损失）**
> 1. **目标收敛**：聚焦 **“单节点极致算力压榨（`v4` 零拷贝内存融合 + L2/L3 缓存分块 + 无栅栏异步 DAG）+ 小规模 x86 分布式集群（`1 Socket = 1 MPI Rank` P2P 异步流式 + 跨 Rank 分布式 `BAR`，平滑扩展至 `10 ～ 10,000` 物种 `B10K` 规模）”**；远期百节点超算与“灵晟” ARMv9/HBM 移植保留为 `Step 5`。
> 2. **精度红线（`Mode 1A`）**：零改动保留原版 Cactus `12of19+transition`、`--step=1`、`HOXD70`、IUPAC 惩罚、对角线哈希状态机及 `CAF / BAR / Reference` 全部算法语义；每个算子修改均通过 `cmp == 0` / SHA-256 逐字节门禁核验。
> 3. **全内存零临时文件 + 单机/MPI 同源架构**：彻底消灭磁盘切块临时文件、`/dev/shm` 文件拷贝与子进程 `fork/exec` + ASCII PAF 解析开销；同时提供零 MPI 依赖单机引擎（`bin/rabbit-cactus`）与原生 P2P MPI 集群引擎（`bin/rabbit-cactus-mpi`）。

---

## 一、 `v4`（`Phase 1 → Phase 4`）核心架构升级总览

```mermaid
flowchart TB
    subgraph Engine["components/engine (C++20 无栅栏子问题级异步 DAG & P2P MPI 引擎)"]
        VGEN["零拷贝内存虚拟切块 (RcVirtualGenome / MpiVirtualGenome)\n• fmemopen 内存流直喂 librc_lastz，0 个磁盘切块文件，0 个 /dev/shm 文件\n• MPI 同节点 MPI_Win_allocate_shared 单份物理内存共享"]
        DAG["自底向上无栅栏异步 DAG ((minTreeHeight, minAncIdx, -totalEstHits))\n• Level-0 叶子祖先 (Anc3/Anc6/Anc8) 优先收敛，完工即刻重叠启动 consolidated\n• 物理插槽感知 CPU 预留 (physSockConsReserved)，比对与建图双路并行不抢核"]
        MPI["v4.4 Socket-Native P2P MPI (1 Socket = 1 Rank)\n• 跨波次 globalTargetWarmRank LPT 靶标驻留复用\n• 无栅栏 P2P MPI_Isend 直推 ownerRank + 跨 Rank 分布式 Stage-A BAR"]
        VGEN --> DAG --> MPI
    end

    subgraph Operators["v4 全内存算子加速栈 (100% Mode 1A 逐字节等价)"]
        LZ["v4.1 + v4.3: librc_lastz (components/lastz)\n• 自适应虚拟靶标 L3 分块 (256 Kbp 超块 + 16 Kbp L2 子分桶)\n• 14 条指令 AVX-512 紧上界 X-drop + 双缓存行 t_cls 软件预取\n• Q_cat 64B 对齐 NUL 分隔统一流引擎 (单批拼装 32,768 条短序列/支架)\n• 单/多序列并行 gapped_extend → 直接输出紧凑二进制 RcBpafBlock"]
        PF["v4.3: librc_paffy (components/paffy)\n• rc_paffy_left_align_dechunk_bpaf 零 ASCII 解析直消 RcBpafBlock\n• 90M×90M dechunk+left_align 仅耗时 0.060 s"]
        CS["v4.2 + v4.4: librc_cons (components/consolidated)\n• 两阶段扁平化 (Flower, End) & cPecan 内部任务 OpenMP 并行 (Anc6 BAR 快 2.22x)\n• 支持 RC_BAR_WORKER_MODE 跨 MPI Rank 分布式执行 Stage-A BAR"]
        CH["M1 + M2b + M3b: librc_chal (components/chal)\n• 零 HDF5 CHAL0001 列式 ZSTD 归档 (体积小 2.59x)\n• OpenMP / MPI_File_write_at_all 免归并并行 BGZF .maf.gz"]
    end

    Engine --> LZ --> PF --> CS --> CH
```

### `v4.1 → v4.4` 四阶段落地明细与单算子 `p3` 实测提速

| 阶段 | 核心技术落地 | `p3`（Xeon Platinum 8373C）实测提速 | `Mode 1A` 精度门禁 |
| :--- | :--- | :--- | :--- |
| **`Phase 1` (`v4.1`)**<br>`lastz` L2/L3 分块与 AVX-512 紧致核 | 自适应虚拟靶标 L3 Tiling（`256 Kbp` 超块 + `16 Kbp` L2 子分桶）、14 指令 AVX-512 紧上界无空位 X-drop、双 64B 缓存行 `t_cls` 预取、`has_sentinel == 0` 编译期特化、单长染色体并行 `gapped_extend`、`2 × 36T` 插槽独占拓扑 | `galGal6_0 vs cotJap2_0`（`90M × 90M`, `--step=1`, 单路 `36T`）：<br>`v3` `27.619 s` → **`12.660 s`（快 `2.18×`）** | `CMP: EXACT 0 DIFF` |
| **`Phase 2` (`v4.2`)**<br>无栅栏异步 DAG 与两级并行 `BAR` | 移除全局波次栅栏，改为子问题级异步解锁 + `(minTreeHeight, minAncIdx, -totalEstHits)` 优先级队列 + 物理 Socket `consolidated` 预留；`BAR` 重构为 `(Flower, End)` 与巨型 Flower `cPecan` 内部任务两阶段扁平 OpenMP 调度 | 十鸟全基因组真实 `Anc6`（`968.65 万` flowers，`72T`）：<br>`BAR` 耗时从原版 `1,419 s` / `v3` `182.98 s` → **`82.414 s`（较 `v3` 快 `2.22×`，较原版快 `17.2×`）** | `.c2h` / `.c2h.fa` / `.ref` 与 `golden_94b1d5b6` `100%` SHA-256 一致 |
| **`Phase 3` (`v4.3`)**<br>进程内零拷贝 `BPAF` 融合与 `Q_cat` 统一流引擎 | `RcVirtualGenome` 内存虚拟切块 + `rc_lastz_align_bpaf → rc_paffy_left_align_dechunk_bpaf` 进程内二进制直连 + 启动期预 `fork` `256 MiB` `MAP_SHARED` Socket 1 伴随进程（`0` 切块文件、`0` `/dev/shm` 文件）；**`Q_cat` 64B 对齐 `>=64 NUL` 分隔统一流引擎**将最多 `32,768` 条短序列拼入 `cli_csr_mt_run_job` 36 核流水线 | ① `98,191` 条真实十鸟 `trimIngroups`（`101 MB`, `--step=1`, `36T`）：`v3` `22.65 s` → **`4.38 s`（快 `5.17×`）**；<br>② `396 × 943` 多支架 `galGal6_9 vs melGal5_6`（`--step=4`, `36T`）：**`7.253 s`**（较单核 `186.10 s` 快 **`25.66×`**，`dechunk_bpaf` 仅 `0.060 s`） | `CMP: EXACT 0 DIFF`（代数严格等价：`NUL` `veryBadScore` 阻断跨界延伸且 `oldDiagEnd < off_s` 零串扰） |
| **`Phase 4` (`v4.4`)**<br>Socket 原生 P2P MPI 与跨 Rank 分布式 `BAR` | `1 Socket = 1 MPI Rank` NUMA 绑定、`MPI_Win_allocate_shared` 零拷贝 `MpiVirtualGenome`、跨波次 `globalTargetWarmRank` 靶标亲和复用、P2P `MPI_Isend / MPI_Iprobe` 直推 `ownerRank`（消灭 `nJobs` 全局 `MPI_Bcast`）、跨 Rank 分布式 Stage-A `BAR`（`RC_MPI_DIST_BAR=1`） | `p3` `pilot2` `2 Ranks × 36T`（开启 `RC_MPI_DIST_BAR=1`）：**`2.579 s`**（较原版 `73.68 s` 快 **`28.57×`**） | `sn.hal == mpi2.hal == dbar2.hal` `CMP: EXACT 0 DIFF`，全套 `7` 组本地测试 `100%` 通过 |

---

## 二、 十鸟全基因组（`11.19 Gbp`）`p3`（72 物理核）端到端实测成绩单

在空闲 `p3` 节点（双路 `Intel Xeon Platinum 8373C`，`72` 物理核 `cpuset 0-71`）上，使用完全一致的 10 鸟输入（`11,194,017,386 bp`，`10` 现生物种，`9` 祖先，`4,250` 切块对）与官方校验脚本 `controls/check-maf.py` 完成全流程对比：

| 版本 / 配置 | Stage 1: `FASTA → HAL/CHAL` | Stage 2: `HAL/CHAL → MAF` | 全流程总墙钟 | 总 CPU 核秒 | 平均用核 | 峰值 RSS | 相对原版提速 | `galGal6` MAF 覆盖碱基数 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **原版 Cactus `v4.0.0`**（Toil，`72C`） | `61,958.94 s` (`17.21 h`) | `348.72 s` | `62,307.66 s` (**`17.31 h`**) | `2,916,159.14` | `46.80` | `~145 GiB` | `1.00×` | `1,065,365,425` |
| **官方优化版 Toil Cactus `v4`**（`lastz-hybrid` + ZSTD，`72C`） | `50,627.61 s` (`14.06 h`) | `304.73 s` | `50,932.34 s` (**`14.15 h`**) | `2,376,452.60` | `46.66` | `~145 GiB` | `1.22×` | `1,065,365,425` |
| **RabbitCactus `v3`**（单节点原生，`72C`） | `22,992.67 s` (`6.39 h`) | **`81.95 s`** | `23,074.62 s` (**`6.41 h`**) | `1,181,477.77` | `51.20` | **`88.77 GiB`** | `2.70×` | `1,065,365,425` |
| **RabbitCactus `v4`**（单节点全内存零拷贝异步 DAG，`72C`） | **`19,884.00 s`** (**`5.52 h`**) | `97.97 s` | **`19,981.97 s`** (**`5.55 h`**) | **`1,084,152.62`** | **`54.26`** | `95.51 GiB` | **`3.12×`**（较优化版 Toil 快 **`2.55×`**，较 `v3` 再快 **`51.5 分钟` / `1.16×`**） | **`1,065,365,425`**（`2,324,734` blocks，`/dev/shm` `0` 残留） |

### `v4` 全流程内部阶段拆解与关键突破点
1. **底层祖先（Level-0 `Anc3 + Anc6 + Anc8`）收敛提速 `2.21×`**：
   得益于 `(minTreeHeight, minAncIdx, -totalEstHits)` 自底向上优先级与无栅栏重叠建图，`Anc6` 在 `+1,908.8 s` 即开始与 Socket 1 `lastz` 并发建图（耗时 `407.7 s`），`Anc8`（`+3,281.3 s`）与 `Anc3`（`+5,153.6 s`）紧随其后——三颗底层祖先在 **`1.43 小时`（`5,153.6 s`）** 全部建图完毕，而 `v3` 波次栅栏模式下直到 **`3.16 小时`（`11,380.6 s`）** 才完成。
2. **零 I/O 与零 IPC 损耗**：
   Stage 1 全程 `preprocess = 278.31 s`、`align + overlapped consolidated = 19,238.10 s`、`hal_export (--validate) = 363.32 s`，系统态 `sys` 时间仅占总 CPU 时间的 **`0.36%`**（`3,920.96 s / 1,082,269.59 s`），切块临时文件与 `/dev/shm` 文件数均为 **`0`**。

---

## 三、 严格 `Mode 1A` 单节点算力物理下界证明与 `< 1.35 h`（`>= 13×`）达标路径

> [!IMPORTANT]
> **为什么单台 72 核节点在严格 `Mode 1A`（盲全对全 `lastz --step=1`）下的纯计算下界在 `~4.2–5.5 h`？**
> 1. **在线 `perf` 硬件采样实证（已彻底打穿内存墙，100% 处于纯 AVX-512 算力极限）**：
>    在 `p3` 十鸟 `v4` 实跑期间对双路 worker 进程做硬件周期采样，**`99.49%` 的 CPU 周期**全部消耗在纯用户态核心 SIMD 算子上（`63.63% cli_run_xdrop_batch_leaf` + `35.86% cli_csr_mt_run_job`，I/O、锁与管道开销合计 `< 0.5%`）。
> 2. **`96 MiB` 3D V-Cache 零 L3 Miss 交叉实验验证**：
>    将同一对 `90 Mbp × 90 Mbp`（`--step=1`）切块放在拥有 `96 MiB` L3 3D V-Cache 的 `Ryzen 9 7950X3D`（`42.9 MiB` `t_cls4` 100% 锁入 L3、零 DRAM 容量缺失）上对照测试，单对消耗 `1,765 GHz-core-s`，而在 `p3` Xeon Ice Lake AVX-512 上仅消耗 `1,048 GHz-core-s`——证明 `v4` 的 `256 Kbp / 16 Kbp` L2/L3 分块与双缓存行预取**已彻底消除内存带宽瓶颈**，当前速度完全由 AVX-512 512-bit `ZMM` 向量算术指令吞吐决定。
> 3. **全对全 `--step=1` 种子命中基数决定总核时（`1.08M` CPU core-s）**：
>    在严格 `Mode 1A` 下，不能跳过任何跨染色体非同源切块对（占全部 `4,250` 切块对的 `~92%`），且 `--step=1` 含高分值祖先序列对（`Anc3/Anc4/Anc7/Anc2/Anc5` 等，占全部切块对 `~80%`）在全树累计产生 **数万亿次（`> 10^{12}`）** 耦合于 `diag_tab` 状态机的原始 `12of19+transition` 种子命中，仅精确评估这些命中即需 `~840,000` Xeon AVX-512 核秒，加上 9 个祖先 `CAF/BAR/Reference` 的 `~240,000` 核秒，单次运行刚性总计算量为 **`1,084,153` 核秒**（72 核 100% 理想无依赖理论下界为 `1,084,153 / 72 = 15,058 s = 4.18 h`，含树根 `Anc1 → Anc0` 串行拓扑依赖后实际 `5.55 h`）。

### 突破 `<= 1.35 小时`（`>= 13×`）的两条即刻可用路径

| 路径 | 精度模式 | 机制与配置 | 十鸟（`11.19 Gbp`）预计墙钟 | 适用场景 |
| :--- | :---: | :--- | :---: | :--- |
| **路径 A：`v4.4` 多节点 P2P MPI 横向扩展** *(代码已就绪)* | **100% `Mode 1A`**<br>（零算法改动） | 直接使用已验收的 `bin/rabbit-cactus-mpi`（`1 Socket = 1 Rank` + `RC_MPI_DIST_BAR=1`），在 **`4–5` 台 `72C` 节点（`288–360` 核）** 上并行分发 `4,250` 个切块对与跨 Rank Stage-A `BAR` | **`~1.25 – 1.45 小时`**<br>（`12× – 14×`） | 对上游 Cactus 输出有 100% 严格 `Mode 1A` 合规要求的基准评测与小规模集群投产 |
| **路径 B：单节点 `Mode 1B` 共线性同源门控** *(面向 B10K 演进)* | **`Mode 1B`**<br>（同源对保留 100% `lastz` 精度，剔除非同源空跑） | 在 `RcVirtualGenome` 切块对入队前用 `< 3 s` 的 `minimizer / FastGA` 草图预筛掉 `~90%` 无共线性同源信号的跨染色体切块对（如 `chr1 vs chr2`），仅对真实同源块跑完整 `Mode 1A` `lastz` | **单节点 `72C` `~1.30 小时`**<br>（`> 13×`，`4` 节点 `< 25 分钟`） | `363` 鸟与 `B10K` 万种基因组大规模生产运行 |

---

## 四、 面向小规模集群与 `B10K`（万种基因组）投产命令参考

```bash
# 1. 多节点双路 x86 集群渐进比对 + 跨 Rank 分布式 BAR + 子树分片归档（每颗物理 Socket 1 个 Rank）
RC_MPI_DIST_BAR=1 mpirun --map-by socket --bind-to none -np $((2 * NUM_NODES)) \
  ./bin/rabbit-cactus-mpi ./jobstore b10k_seqfile.txt b10k.hal \
  --maxCores 72 --consCores 36 --shardSubtrees ./b10k_clade_shards --validate

# 2. 多节点 MPI-IO 免归并并行直写 BGZF .maf.gz
mpirun --map-by socket --bind-to none -np $((2 * NUM_NODES)) \
  ./bin/rabbit-cactus-hal2maf-mpi ./jobstore-maf b10k.hal b10k.maf.gz \
  --refGenome galGal6 --noAncestors --outType norm --chunkSize 1000000 --maxCores 72
```
