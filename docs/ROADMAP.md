# RabbitCactus 单节点极致 `Mode 1A`（`v5`）与小规模分布式集群（`v4.4`）架构及十鸟全基因组实测总结

> [!IMPORTANT]
> **核心成果与“死守 `Mode 1A`”铁律（零精度妥协、全量 `10.082 GiB` `.hal` 与 `2.521 GiB` `.maf.gz` 100% SHA-256 逐比特一致）**
> 1. **绝对 `Mode 1A` 算子级逐比特等价**：不跳过任何跨染色体切块对（完整执行全部 `4,250` 对）、不跳过任何 `12of19+transition` / `--step=1` 种子命中、不改动任何 LASTZ 打分/阈值与 Cactus `CAF / BAR / Reference` 算法语义；所有单算子及端到端回归测试（含 `1c == 72c/144T-SMT` 与 `golden_94b1d5b6`）均通过 SHA-256 逐字节门禁。
> 2. **`v5` 微架构深度压榨突破 `v4` 理论下界**：通过 **全块单遍 L3 驻留（修复 `96 Mbp` 分块悬崖）+ `vmovntdq` 非时间写入（NT-Outbox 零 L3 驱逐）+ 双级 `_MM_HINT_T1/T0` 预取 + 单插槽双 `36T-SMT` 伴生进程共享单份只读 L3 靶标索引 + 全内存 OpenMP 并行 `paffy chain/invert/trim` + 两阶段弹性 `CAF → BAR` 动态扩缩核 + `CAF/Reference` 确定性并行 + `GCC 14.2.1` PGO/LTO**，在单台双路 `72C/144T` `p3` 节点上将十鸟全基因组（`11.19 Gbp`）端到端墙钟从原版 `17.31 h` / `v4` `5.551 h` 进一步压至 **`4.134 小时`（`14,883.69 s`）**。
> 3. **全基因组级 100% 比特级复现**：`v5` 产出的 `10,825,339,935` 字节 `birds10.hal`（SHA-256 `04bc9363916ee1c0edf96cd2aca0376ff9e7c45189b2777f436b08dddaa243f4`）与 `2,706,643,652` 字节 `chicken.maf.gz`（SHA-256 `c6719ae11165da5cd1b581d9da43b9770ceb649dca748a6490fd5037e7a23f9c`）与 `v4` **逐比特 100% 完全一致**，`galGal6` 参考覆盖碱基 **`1,065,365,425 == 1,065,365,425`**，且峰值内存从 `95.51 GiB` 进一步降至 **`89.64 GiB`**。

---

## 一、 `v4 → v5` 全栈架构总览

```mermaid
flowchart TB
    subgraph Engine["components/engine (C++20 拓扑感知双半路 SMT 异步 DAG & P2P MPI 引擎)"]
        VGEN["零拷贝内存虚拟切块 (RcVirtualGenome / MpiVirtualGenome)\n• 0 个磁盘切块文件，0 个 /dev/shm 文件\n• 每颗物理插槽仅 1 块 896 MiB MAP_SHARED 靶标索引共享区"]
        SUB["v5 双半路共享 L3 伴生调度 (2 Sockets × 2×36T-SMT = 144T)\n• 按物理 core_id + SMT sibling 精确划分为互不重叠的半插槽 (18C/36T × 2)\n• 同插槽双 worker 共享同一份只读 L3 靶标索引，单尾查询自动扩至满插槽 72T-SMT"]
        ELAS["v5 两阶段弹性 CAF → BAR 核池租约 (elasticCAF->BAR)\n• CAF 阶段不阻塞任一插槽，144T LASTZ 双路满载并行\n• BAR 阶段按对列负载动态授予 1 颗物理插槽 (36C) 或自动扩展至全节点 (72C)"]
        VGEN --> SUB --> ELAS
    end

    subgraph Operators["v5 全内存算子加速栈 (100% Mode 1A 逐比特等价)"]
        LZ["v5: librc_lastz (fast_cli_bridge.c / rc_lastz_lib.c)\n• 全块 <= 226 Mbp 单遍 L3 驻留 (消除 100 Mbp 切块 96 Mbp 分块悬崖，省 36% 周期)\n• 64B WC 缓冲 + _mm512_stream_si512 (vmovntdq) 非时间写穿 outbox_sb，零 L3 污染\n• 双级 _MM_HINT_T1 (h+28, L2) + _MM_HINT_T0 (h+8, L1d) 精准预取 + Q_cat 短序列流"]
        PF["v5: librc_paffy (rc_paffy_mem.cpp)\n• OpenMP 并行整数扫描线 DP rc_paffy_chain_parallel (消除单线程 stHash/strcmp 瓶颈)\n• 全内存并行 invert / trimIngroups / trimOutgroups+upconvert (零中间 PAF/BED/FASTA 文件)"]
        CS["v5: librc_cons (caf.c / stPinchGraphs.c / addReferenceCoordinates.c / bar.c)\n• 两阶段扁平化 OpenMP BAR + libgomp 动态亲和性扩核\n• OpenMP 确定性并行 CAF 统计/块排序 + Reference 嵌套拷贝与动态 ML 调度"]
        CH["M1 + M2b + M3b: librc_chal\n• 零 HDF5 CHAL0001 列式 ZSTD 归档 + 单进程 OpenMP / 多节点 MPI 并行 BGZF .maf.gz"]
    end

    Engine --> LZ --> PF --> CS --> CH
```

### `v5` 六大核心 `Mode 1A` 优化落地明细与单算子实测

| 模块 | 核心源码文件 | `v5` 关键微架构与系统优化 | `p3`（双路 Xeon 8373C）实测收益 | `Mode 1A` 核验结果 |
| :--- | :--- | :--- | :--- | :--- |
| **1. LASTZ L3 常驻与 NT-Outbox** | `components/lastz/fast_cli_bridge.c`<br>`components/lastz/rc_lastz_lib.c` | ① 将单遍 L3 阈值从 `0.85 × LLC`（`96.2 Mbp`，恰好漏掉 Cactus `100.01 Mbp` = `47.7 MiB` 切块）提升至 `2 × LLC`（`<= 226 Mbp`），保留 `oldDiagEnd` 优先短路；<br>② Stage 1b 引入 64B 对齐 `MtSbWcStaging` + `_mm512_stream_si512`（`vmovntdq`）非时间流式写入，彻底杜绝 `outbox_sb` 驱逐 L3 中的 `t_cls4`；<br>③ 升级为 `h+28`（L2 `T1`）+ `h+8`（L1d `T0`）双级预取 | `aquChr2 vs Anc3`（`100M × 100M`, `--step=1`, `4.44B` hits）：<br>单路耗时从 `v4` `14.004 s` 降至 **`8.94 s`**（单工） | SHA-256 `6f08a74b...` `100%` 精确一致 |
| **2. 单插槽双 `36T-SMT` 共享 L3 并发** | `components/engine/rc_dag_scheduler.cpp`<br>`components/lastz/rc_lastz_lib.c` | 解析 `/sys/devices/system/cpu/cpu*/topology/core_id` 配对物理核与超线程兄弟核；每路划分为两个互不重叠的 `18C/36T-SMT` 半插槽伴生进程，通过 `RC_LASTZ_EXT_SHM_PUBLISH / ATTACH` **共享同一块只读 L3 靶标索引**（重叠 `mt_p1` 访存与 `mt_p2` AVX-512 计算，并将 `N×N` outbox 扇出减半）；队列尾单查询自动拓宽至 `72T-SMT` | 同一颗物理插槽并发跑 2 对 `aquChr2 vs Anc3` 仅需 `16.036 s` = **等效 `8.018 s / 对`（较 `v4` 提速 `1.75×`，较原版单核 `810.78 s` 提速 `101×`/插槽）** | `1c == 72c/144T-SMT` `100%` SHA-256 一致 |
| **3. 全内存并行 `paffy` 算子链** | `components/paffy/rc_paffy_mem.cpp`<br>`include/rc_core/rc_paffy_api.h` | 用按 `(query, target)` 桶划分的 OpenMP 并行纯整数扫描线 DP `rc_paffy_chain_parallel` 替换单线程 `paf_chain`；并把 `paffy invert`、`to_bed + faffy extract`（`trimIngroups`）及 `to_bed + faffy extract + upconvert`（`trimOutgroups`）全部内存化并行执行 | 消灭每祖先 `> 1 GB` 中间 PAF/BED/FASTA 磁盘读写与全部 `paffy`/`faffy` 子进程 | `test_m2b_operators.py` 与 CLI 逐字节 `100%` SHA-256 一致 |
| **4. 两阶段弹性 `CAF → BAR` 调度** | `components/engine/rc_dag_scheduler.cpp`<br>`components/consolidated/cactus/pipeline/impl/rc_elastic_bar_affinity.c` | 通过管道协议（`RC_CONS_BAR_NOTIFY_FD / ACK_FD`）解耦 `CAF` 与 `BAR`：`CAF` 运行期不锁死任何插槽，`144T` `LASTZ` 全速并发；进入 `BAR` 时支持批次内未启动查询抢占重入队，并在 `LASTZ` 已排空时将 `libgomp` 线程池无缝扩至全节点 **`72` 物理核** | 十鸟实跑中 `Anc3/6/8/1/4` 的 `CAF`（合计 `> 2,200 s`）与 `144T` `LASTZ` 100% 重叠，`Anc5` 进入 `BAR` 时自动扩容至全节点 `72` 核 | 确定性输出与核数完全无关 |
| **5. 确定性并行 `CAF` 与 `Reference`** | `caf.c` / `stPinchGraphs.c` / `addReferenceCoordinates.c` | OpenMP 并行化 `printThreadSetStatistics`（保持顺序浮点累加）、`stPinchThreadSet_sortBlockSegments`、`megablocks` 连续扫描、`RootNestedCopyTask` 内存填充及根节点动态粒度 ML 推断 | `Anc7` 耗时从 `v4` `1,076.2 s` 降至 **`938.0 s`**，`Anc2` 从 `589.7 s` 降至 **`522.1 s`**，`Anc0` 从 `305.5 s` 降至 **`283.9 s`** | 与 `golden_94b1d5b6` 及 `stock-native` `100%` SHA-256 一致 |
| **6. `GCC 14.2.1` + AVX-512 `ZMM` + `make pgo`** | `Makefile` 及各组件 `Makefile` | 自动检测 `gcc-toolset-14`（`GCC 14.2.1`）与 `-mprefer-vector-width=512`，新增两阶段真实工作负载训练的 `make pgo`（`-fprofile-generate` → `-fprofile-use` + `-flto=auto`） | 消除热循环分支预测失误与寄存器溢出 | 全部 7 套回归门禁 `100%` 通过 |

---

## 二、 十鸟全基因组（`11.19 Gbp`）`p3` 端到端实测成绩单（`v5` vs `v4` vs `v3` vs 原版）

在空闲 `p3` 节点（双路 `Intel Xeon Platinum 8373C`，`72` 物理核 / `144` 超线程）上，使用完全相同的 10 鸟输入（`11,194,017,386 bp`，`10` 现生物种，`9` 祖先，`4,250` 切块对）与官方校验脚本 `controls/check-maf.py` 完成全流程验收（详见 `results/p3_birds10_v5/birds10_v5_summary.json`）：

| 版本 / 配置 | Stage 1: `FASTA → HAL/CHAL` | Stage 2: `HAL/CHAL → MAF` | 全流程总墙钟 | 峰值 RSS | 相对原版提速 | 相对优化版 Toil 提速 | `Mode 1A` 全量 SHA-256 与 `galGal6` 覆盖核验 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **原版 Cactus `v4.0.0`**（Toil，`72C`） | `61,958.94 s` (`17.21 h`) | `348.72 s` | `62,307.66 s` (**`17.31 h`**) | `~145 GiB` | `1.00×` | `0.82×` | `1,065,365,425` bases |
| **官方优化版 Toil Cactus `v4`**（`lastz-hybrid` + ZSTD，`72C`） | `50,627.61 s` (`14.06 h`) | `304.73 s` | `50,932.34 s` (**`14.15 h`**) | `~145 GiB` | `1.22×` | `1.00×` | `1,065,365,425` bases |
| **RabbitCactus `v3`**（单节点原生，`72C`） | `22,992.67 s` (`6.39 h`) | `81.95 s` | `23,074.62 s` (**`6.41 h`**) | `88.77 GiB` | `2.70×` | `2.21×` | `1,065,365,425` bases |
| **RabbitCactus `v4`**（全内存异步 DAG，`72C`） | `19,884.00 s` (`5.52 h`) | `97.97 s` | `19,981.97 s` (**`5.551 h`**) | `95.51 GiB` | `3.12×` | `2.55×` | `.hal` `04bc9363...`<br>`.maf.gz` `c6719ae1...` |
| **RabbitCactus `v5`**（**双半路 `144T-SMT` 共享 L3 + NT-Outbox + 弹性 `CAF→BAR` + `PGO`**） | **`14,796.00 s`** (**`4.110 h`**) | **`87.69 s`** | **`14,883.69 s`** (**`4.134 h`**) | **`89.64 GiB`** | **`4.19×`** | **`3.42×`**<br>（较 `v4` 再快 **`1.34×` / `-85.0 分钟`**，较 `v3` 快 **`1.55×` / `-136.5 分钟`**） | **`.hal`（`10.082 GiB`）与 `.maf.gz`（`2.521 GiB`）同 `v4` 100% 逐比特 SHA-256 完全一致！**<br>`galGal6` `1,065,365,425 == 1,065,365,425`，`/dev/shm` `0` 残留 |

### `v5` vs `v4` 十鸟全流程逐里程碑实测对比

| 渐进建树里程碑 | `v4` 完成时刻 | `v5` 完成时刻 | `v5` 累计领先时间 | 关键驱动因素 |
| :--- | :---: | :---: | :---: | :--- |
| **10 物种 `Red` 重复序列掩蔽** | `+278.3 s` | **`+277.7 s`** | `-0.6 s` | OpenMP 确定性并行内存掩蔽 |
| **首波 `1,688` 对分块比对 → `Anc3` 启动** | `+1,623.7 s` | **`+1,141.3 s`** | **`-482.4 s`（波次内快 `1.58×`）** | 双半路 `144T-SMT` + NT-Outbox + 并行内存 `paffy` |
| **`Anc3`（1/9）完成 & `Anc6`（2/9）启动** | `+2,454.7 s` / `+2,720.7 s` | **`+1,975.1 s` / `+1,975.1 s`** | **`-745.6 s`（`12.4 min`）** | `Anc3` `CAF` 期间 `144T` `LASTZ` 提前排空 `Anc6` 输入，零间隔接续 |
| **`Anc8`（3/9）完成（全部 Level-0 叶子祖先收官）** | `+5,153.6 s` (`1.43 h`) | **`+3,878.6 s` (`1.08 h`)** | **`-1,275.0 s`（`21.3 min`）** | 较 `v3`（`11,380.6 s`）提速 **`2.93×`** |
| **`Anc8` 后 `253` 对 `--step=1` 波次完成** | `+6,494.9 s`（波次耗时 `1,329.2 s`） | **`+4,516.6 s`**（波次耗时 **`618.8 s`**） | **`-1,978.3 s`（单波快 `2.15×`！）** | 全块单遍 L3 常驻 + 双 `36T-SMT` 共享 L3 靶标索引 |
| **`Anc1`（4/9）完成 & `Anc4`（5/9）+ `Anc7`（6/9）双路并发** | `+11,205.2 s` / `+12,412.6 s` | **`+8,139.7 s` / `+8,345.1 s`** | **`-4,067.5 s`（`67.8 min`）** | `Anc1` `CAF`（`503 s`）期间 `LASTZ` 提前跑完 `Anc4/Anc7` 全部 `trim` 比对 |
| **`Anc5`（7/9）完成（触发 `BAR` `36C → 72C` 全节点扩容）** | `+16,365.2 s` | **`+11,858.1 s`** | **`-4,507.1 s`（`75.1 min`）** | `BAR phase lease for Anc5: granted 72 cores (expanded to full node!)` |
| **`Anc2`（8/9）与根祖先 `Anc0`（9/9）完成** | `+18,460.6 s` / `+19,511.5 s` | **`+13,522.1 s` / `+14,423.1 s`** | **`-5,088.4 s`（`84.8 min`）** | 并行 `CAF` + `Reference` + PGO |
| **`CHAL0001` 导出校验 + `BGZF MAF` 导出完成** | **`19,981.97 s` (`5.551 h`)** | **`14,883.69 s` (`4.134 h`)** | **`-5,098.28 s`（`85.0 min`）** | 全流程平均活跃硬件线程达 **`101.24`** |

---

## 三、 多节点横向扩展命令参考（100% `Mode 1A`）

结合 `v5` 的单节点 `4.134 h` 算子栈与 `v4.4` 已就绪的 `bin/rabbit-cactus-mpi`（`1 Socket = 1 Rank` + `RC_MPI_DIST_BAR=1`），在 **`3–4` 台同规格 `72C` 双路节点**上即可在 **100% 严格 `Mode 1A`** 下将十鸟全基因组压入 **`~1.1 – 1.4 小时`（`12× – 15×`）**：

```bash
# 1. 多节点双路 x86 集群渐进比对 + 跨 Rank 分布式 BAR + 子树分片归档
RC_MPI_DIST_BAR=1 mpirun --map-by socket --bind-to none -np $((2 * NUM_NODES)) \
  ./bin/rabbit-cactus-mpi ./jobstore b10k_seqfile.txt b10k.hal \
  --maxCores 72 --consCores 36 --shardSubtrees ./b10k_clade_shards --validate

# 2. 多节点 MPI-IO 免归并并行直写 BGZF .maf.gz
mpirun --map-by socket --bind-to none -np $((2 * NUM_NODES)) \
  ./bin/rabbit-cactus-hal2maf-mpi ./jobstore-maf b10k.hal b10k.maf.gz \
  --refGenome galGal6 --noAncestors --outType norm --chunkSize 1000000 --maxCores 72
```
