# Cactus-HPC 10× 纯性能重构与超算移植路线规划（Drop-In 零精度损失版）

## 核心设计原则（已锁定）
1. **100% 算法精度零妥协（纯 `1A` 性能优化）**：现阶段**绝不修改任何比对与建图算法模型或启发式剪枝参数**，严格保持 `Progressive Cactus v4.0.0` 的 `LASTZ` 打分/种子/延伸语义、`CAF` 退火建图、`BAR (cPecan / abPOA)` 后验解码与 `Reference` 排序精度。
2. **先行构建 Cactus 无缝 `Drop-In` 替换（`export PATH=.../dropin:$PATH`）**：延续 [RabbitLastz](file:///home/yzk/workspace/fastga-neo/fast_lastz/README.md) 的成功范式，分两步实现零侵入替换——**先做内部核心二进制 Drop-In（逐算子独立 `cmp -s` 核验）**，**再做顶层 `cactus / cactus-hal2maf` CLI Drop-In（彻底移除 Python Toil 进程海并直通 MPI 超算）**。
3. **采用 `3B` 归档与极速导出架构（`.chal` + 秒级 `.maf` + 离线 `chal2hal`）**：主流程剥离沉重的 `HDF5` 依赖，以与 HAL 1:1 严格同构的紧凑列式归档 `.chal` 配合区间级树切分直出 `.maf.gz`（将 `83 分钟` 压缩至 `< 30 秒`），并附带离线无损转换工具 `chal2hal` 保证 100% 生态兼容。

---

## 一、 严格 `1A` 口径下的瓶颈根因深挖与单机 `>10×` 时间预算

基于 `p3`（双路 `Xeon 8373C` `72` 物理核）10 鸟全基因组（`11.19 Gbp`）实测数据（[supplementary_material.md](file:///home/yzk/workspace/fastga-neo/RabbitLastz%20paper/supplementary_material.md#L103-L126)）与源码审查，定位到支撑纯性能突破 `10×`（目标总墙钟 **`≤ 6,230 s / 1.73 h`**）的四大精确根因：

### 1. 重大代码级发现：为什么 `RabbitLastz v1.1` 在 Cactus 中仅提速 `1.39×`（远缘块仅 `1.35×`）？
审查 [fast_cli_bridge.c](file:///home/yzk/workspace/fastga-neo/fast_lastz/fast_cli_bridge.c#L958-L1056) 与第 `4036–4053` 行发现三个纯工程瓶颈（修复后 `100% cmp -s` 位精确）：
- **瓶颈 A — 单碱基 IUPAC 触发全分块 SIMD 熔断（`t_cls == NULL`）**：
  Cactus 固定传入 `target.fa[multiple]`（占用类槽 `0: NUL`）与 `--ambiguous=iupac,100,100`。`build_dynamic_xdrop_lut` 的 8 个等价类被 `(NUL, A, C, G, T, softmask, N, X)` 占满，导致 `R, Y, S, W, K, M, B, D, H, V` 全部标为未映射（`0x80`）。只要 `100 Mbp` 分块内出现**哪怕 1 个 IUPAC 简并碱基**，`cli_encode_mcls` 即返回 `0`，令 **`t_cls = NULL`**——直接导致**整块数十亿次种子命中的 `AVX-512 VNNI` 8-bit X-drop 预滤与 `cli_search_mt` 多线程路径被 100% 整体关闭**，退化回上游标量 X-drop（这直接解释了为何 `10M × 10M` 提速 `6.22×`，而 `aquChr2 × Anc3` `98M × 95M` 骤降至 `1.35×`）！
  - **零损修复**：将罕见 IUPAC 字符映射到**乐观上界哨兵类（打分设为 `+100` 上界）**。由于 SIMD 预滤仅做**阴性淘汰（拒绝 `>99.9%` 噪音命中）**，乐观上界在数学上保证**零假阴性漏检**，存活的 `<0.1%` 候选进入标量精修时使用精确 `ms->sub` 矩阵，**`100% cmp -s` 位精确且全程满血开启 `AVX-512 VNNI` 与 32 线程并行**！
- **瓶颈 B — `100 Mbp` `--step=1` 跨 L3 缓存随机访存墙**：
  `100 Mbp` 目标的 `pos_arr`（`~400 MB`）+ `t_cls`（`100 MB`）超出单路 `54 MiB` L3 缓存近 `10×`，每次种子命中触发两次跨页随机 DRAM 缺失。通过**查询侧按目标坐标高比特分桶（Cache-Tiled Radix Join）**或内联 2-bit 侧翼签名，可将随机访存全部收敛在 L2/L3（及后续“灵晟” HBM）内。
- **瓶颈 C — `4,250` 个子进程重复构建索引与切块重叠冗余**：
  同一目标块被重复建表 `15–30` 次，且 `faffy` 切块/去切块与 Toil 进程派生带来额外开销。

### 2. 单节点（`72` 核 x86）纯性能优化时间预算表（严格 `1A` + `3B`）

| 阶段模块 | 原版 Cactus (`72C`) | 现 `RabbitLastz` Drop-In | **重构目标 (`72C` 单节点)** | **16 节点 x86 / 2 节点灵晟** | 纯性能加速手段（零算法改动） |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **1. `lastz` 全灵敏度比对 (`1A`)** | `41,932 s` (`11.65 h`) | `30,164 s` (`8.38 h`) | **`3,600 – 4,300 s`** (`~10×–11.6×`) | **`~260 s`** | 修复 IUPAC `t_cls==NULL` 熔断 + `--step=1` 缓存分块连接 + 全基因组单次共享索引 + `32t` NUMA 常驻调度 |
| **2. `cactus_consolidated` (`×9`)** | `13,345 s` (`3.71 h`, 仅 `19.5C` 活跃) | `13,253 s` (`3.68 h`) | **`1,150 – 1,350 s`** (`~10×–11.6×`) | **`~280 s`** | `FlatPinch` 紧凑内存池（`125G → 16G`，解锁同层祖先并发与 `72C` 满跑）+ 连通分量并行 `CAF/Ref` + `AVX-512` 缩放浮点 `cPecan` + `BAR` LPT 窃取 |
| **3. 归档与导出 (`3B`: `.chal + .maf`)** | `4,971 s` (`1.38 h`, `1C` 串行写 HAL) | `4,985 s` (`1.38 h`) | **`≤ 30 s`** (`>165×`) | **`≤ 8 s`** | 废除串行 HDF5 `halAppendSubtree` 与逐碱基 `toRight()` $\rightarrow$ 多线程 ZSTD `.chal`（`~12s`）+ 区间切分流式 `.maf.gz`（`~15s`） |
| **4. 调度、掩蔽与链化** | `2,060 s` (`0.57 h`, Toil `7,824` 作业) | `1,417 s` (`0.39 h`) | **`≤ 110 s`** (`~19×`) | **`≤ 20 s`** | 多线程 SIMD `Red` 掩蔽 + 原生 C++ DAG 调度器替代 Python Toil 文件拷贝与进程风暴 |
| **端到端总计 (`FASTA → .chal + .maf.gz`)** | **`62,308 s` (`17.31 h`)** | **`49,819 s` (`13.84 h`, `1.25×`)** | **`4,890 – 5,790 s` (`1.36 – 1.61 h`, `10.8×–12.7×`!)** | **`~570 s` (`< 10 min`, `>109×`)** | **严格保持 Cactus 100% 算法精度前提下，单节点突破 `10×`，集群突破 `100×`！** |

---

## 二、 渐进式双层 `Drop-In` 替换架构（从无缝嵌入到超算原生）

为保证每一步修改都可与原版逐字节对拍验证，采用与 `RabbitLastz/dropin` 完全一致的 **`PATH` 劫持渐进替换架构**：

```mermaid
flowchart TD
    subgraph StageD1["阶段 D1：算子级二进制 Drop-In (保留原版 Cactus CLI 外壳，逐组件对拍)"]
        P1["export PATH=/path/to/cactus-hpc/dropin:$PATH"] --> B1["dropin/lastz\n(IUPAC 乐观哨兵修复 + /dev/shm 索引复用 + 缓存分块)"]
        P1 --> B2["dropin/cactus_consolidated\n(FlatPinch 内存压缩 + 并行 CAF/Ref + SIMD cPecan/BAR)"]
        P1 --> B3["dropin/halAppendSubtree & dropin/hal2maf\n(底层透明读写 .chal 列式归档 + 区间流式 .maf + chal2hal)"]
        P1 --> B4["dropin/Red\n(多线程共享 k-mer 表重复掩蔽)"]
    end

    subgraph StageD2["阶段 D2：顶层工作流 CLI Drop-In (同命令行无缝接管，去 Toil 直通超算)"]
        C1["dropin/cactus & dropin/cactus-hal2maf\n(兼容原版 seqFile / config.xml / CLI 参数)"] --> C2["纯 C++20 / MPI 原生内存 DAG 引擎\n(零 Python 依赖、零临时 FASTA/PAF 切块落盘)"]
        C2 --> C3["x86 集群多节点扩展\n(进化树分支并行 + 单祖先 Subflower 跨节点分片)"]
        C3 --> C4["“灵晟” LineShine 超算移植\n(LingKun LX2 608核/节点 + SVE/SME + 64GB HBM/SDMA + LingQi)"]
    end

    StageD1 -->|"全部算子通过 cmp -s / Golden 回归后无缝切换"| StageD2
```

### 第一层（`Stage D1`）：内部核心可执行文件 Drop-In（零风险逐个击破）
无需改动用户脚本或 Cactus Python 顶层命令，直接在 `dropin/` 下提供同名高性能替代二进制：
1. **`dropin/lastz`（`RabbitLastz v2`）**：
   - 修复 `[multiple]` + `--ambiguous=iupac,100,100` 下 `t_cls == NULL` 熔断；
   - 增加基于目标文件哈希 + 种子参数的 **`/dev/shm` 只读共享内存索引池**：Toil 在同机派生的数十个同目标 `lastz` 进程首次 `0.2 s` 建表，后续进程 `0.1 ms` 直接 `mmap` 零拷贝复用，消除重复建表与多进程内存翻倍；
   - 优化 `100 Mbp` `--step=1` 缓存分块种子连接（Cache-Tiled Seed Join），`cmp -s` 100% 字节一致。
2. **`dropin/cactus_consolidated`（`RabbitCons`）**：
   - 100% 兼容 [original-argv.json](file:///home/yzk/workspace/cactus-ancestor-audit-20261127/stock-native/original-argv.json) 中的全部命令行参数（`--seqFile`、`--alignments`、`--params`、`--outputFile .c2h`、`--outputHalFastaFile`、`--outputReferenceFile`、`--threads`）。
   - **第一步（确定性与内存池化）**：将 `sonLib` 指针地址哈希固定为确定性整数 ID 哈希；用紧凑 Slab/32-bit 索引池替代 `stPinch` 零散 `malloc`，将单祖先峰值内存从 `76–125 GiB` 压至 `12–18 GiB`（同步提供轻量环境变量覆盖 Toil 内存虚高预估，释放同层祖先并发与 72 核满载）。
   - **第二步（全阶段众核化与 SIMD）**：
     - **CAF & Reference**：提取 `stPinchThreadSet` 的连通分量（Connected Components），在互不耦合的连通子图上用 OpenMP 并行执行退火/融化（Annealing/Melting）与 Blossom5 匹配排序，严格按确定性分量 ID 归并，**输出与单线程逻辑等价**；
     - **BAR（`cPecan` + `abPOA`）**：将 `cPecan` 标量 `double` 对数域前向-后向算法重写为**带定期缩放重归一化的 `FP32` `AVX-512` 向量化内核**（消除昂贵的 `log/exp` 调用，后验概率精度 `< 1e-6`，生成的基级比对与原版一致），并用按缺口面积 $\sum L_i^2$ 排序的 **LPT 动态工作窃取队列** 喂饱全部核心；
     - 同时额外写出紧凑二进制 `.bc2h` 旁路文件，供下游 `.chal` 免解析直读。
3. **`dropin/halAppendSubtree` + `dropin/hal2maf` + `dropin/cactus-hal2maf`（方案 `3B` 落地）**：
   - 当外层调用 `halAppendSubtree` 构建归档时，直接高速汇总各祖先 `.bc2h / .c2h` 写出零 HDF5 依赖的扁平列式归档 **`.chal`**（`2-bit DNA` + `TopSegment[]` + `BottomSegment[]` + 多线程 ZSTD 块索引，耗时 `~10 s`）；
   - `dropin/hal2maf`（及顶层 `dropin/cactus-hal2maf`）直接 `mmap` 读取 `.chal`，通过 **无缺口段区间切分（Interval-Run Splitting）+ 线程内原生 `taffy` 相邻共线性块缝合 + SIMD 2-bit 解包 + 多线程 `libdeflate` BGZF**，在 **`12–20 s`** 内输出与官方 `cactus-hal2maf` 100% 等价的 `.maf.gz`；
   - 配套独立工具 **`chal2hal`**：随时可将 `.chal` 无损转写为标准 HDF5 `.hal`（通过官方 `halValidate` 与全量数组比对）。
4. **`dropin/Red`**：将原版单线程重复序列掩蔽并行化，加速预处理阶段。

### 第二层（`Stage D2`）：顶层 `dropin/cactus` 原生 C++/MPI 驱动器（突破单机 `10×` 并直通超算）
在 `Stage D1` 所有算子通过严格对拍后，提供同名顶层入口 `dropin/cactus`（解析原版完全相同的 `seqFile`、Newick 进化树与 `cactus_progressive_config.xml`）：
- **彻底废除 Python Toil**：不再生成 `7,824` 个细粒度 Python 任务与数千个 `faffy` 切块临时文件；全基因组序列一次性加载进 NUMA 大页内存镜像（`.cseq`）。
- **进程内全基因组多线程 `RabbitLastz`**：直接以 `32` 线程/Socket 跑全基因组对（无 `10 kb` 切块边界重复计算、无进程拉起开销、单份索引跨所有查询物种常驻复用）。
- **全内存流式衔接**：`RabbitLastz` 二进制 PAF 内存流 $\rightarrow$ `RabbitCons` $\rightarrow$ 内存直接构建 `.chal` 并导出 `.maf.gz`。

---

## 三、 超算两步走移植路线（x86 集群 $\rightarrow$ “灵晟” LineShine）

由于 `Stage D2` 已实现 **零 Python 依赖 + 零 HDF5 主路径依赖（方案 `3B`）+ 纯 C/C++20 `MPI + OpenMP` 架构**，向超算移植将极其干净：

### 第一步：面向 x86 集群的多节点强扩展架构
1. **双层 MPI 并行消解进化树串行瓶颈**：
   - **外层（跨分支与跨层预跑）**：不同进化分支及所有不依赖直接子祖先序列的跨层外群比对（Leaf-to-Outgroup）在作业启动第 0 秒即铺满整个集群并发执行；
   - **内层（单祖先 `Subflower` 跨节点分片）**：当进化树收敛到上层大祖先（乃至根节点 `Anc0`）时，主节点运行轻量 `CAF` 得到连通分量/桥接块（Bridge-Connected Subflowers）后，将数千个相互独立的 `BAR + Reference` 子问题通过 **MPI 动态工作窃取分发到集群所有 x86 节点**并行求解，彻底打破“越靠近树根越退化为单节点串行”的魔咒！
2. **零元数据风暴 I/O**：全程无小文件落盘，终态 `.chal` 与 `.maf.gz` 采用 `MPI_File_write_at_all` 聚合顺序写，完美适配 Lustre / BeeGFS。

### 第二步：面向“灵晟”（LineShine）百亿亿次超算的硬件协同优化
针对国家超算深圳中心“灵晟”（每节点 `2 × LingKun LX2` = **`608` 个 `1.55 GHz` ARMv9 核心**、`4` 个 `152` 核 Chiplet、每颗 CPU 板载 **`32 GB HBM @ 4 TB/s` + `256 GB DDR5` + 片上 `SDMA`**、**`1.6 Tb/s` 灵栖 `LingQi` 互连**）：
1. **统一 `ISA-HAL` 向量与矩阵后端（`AVX-512` $\rightarrow$ `ARMv9 SVE/SME`）**：
   - 从 `M1/M2` 起即用统一头文件隔离 SIMD 原语，将 `RabbitLastz` 的 8-bit 预滤、16-bit Kogge-Stone 前缀扫描、`SIMD-cPecan` 及 `2-bit` MAF 解码无缝映射到 **`ARMv9 SVE/SVE2`**；
   - 针对 `--step=1` 超高密度种子窗口与 `cPecan` 分块状态转移，利用 `LX2` 内置的 **`SME`（可伸缩矩阵扩展）** 做批量 `INT8 / FP32` 矩阵微内核加速（保持 100% 数值等价）。
2. **`4 Rank / 节点` Chiplet 亲和与 `HBM + SDMA` 显式分层存储**：
   - 每个 `152` 核 Chiplet 绑定 `1` 个 MPI Rank（单节点 `4` Rank $\times$ `152` OpenMP 线程），彻底规避跨芯粒缓存一致性开销；
   - 得益于 `FlatPinch` 内存压缩与 `.chal`（`3B`）紧凑设计，将**全套 2-bit 序列、CSR 种子索引、活跃 Pinch 图数组与 `.chal` 段表全部显式驻留在板载 `64 GB/节点 HBM`（聚合带宽 `8 TB/s`！）**，精准击穿 `LASTZ` 种子查表、`CAF` 图遍历与 `.chal → .maf` 区间跳转的随机访存瓶颈；
   - 大体积 `.bpaf` 流与 DP 回溯缓冲放在外挂 `DDR5`，通过 **`LX2` 片上 `SDMA` 异步双缓冲搬运**与计算完全重叠。

---

## 四、 实施里程碑与严格验收门禁（`M0 → M4`）

| 里程碑 | 周期 | 交付物（全部位于独立新仓库/目录，零污染现有基线） | 精度门禁（零退化硬指标） | 性能里程碑目标（`p3` `72C` 10 鸟基准） |
| :--- | :---: | :--- | :--- | :--- |
| **`M0` 脚手架与快速突破** | `第 1–2 周` | ① 捕获并固化单算子黄金回放集（`lastz` 远/近缘块、`Anc6/Anc3/Anc8` `consolidated`、`.c2h → .maf`）；<br>② **修复 `RabbitLastz` 的 IUPAC `t_cls==NULL` 熔断 + `/dev/shm` 索引池**，产出 `dropin/lastz`。 | 所有测试块与 `lastz 1.04.58` **`100% cmp -s` 字节一致**。 | `aquChr2 × Anc3` 单核从 `1.35×` 跃升至 **`~4.5×–6×`**；Toil 内 `lastz` 阶段从 `30,164 s` 降至 **`~8,000 – 10,000 s`**。 |
| **`M1` 方案 `3B` 极速归档与导出** | `第 3–4 周` | 实现 `.chal` 列式归档器、区间切分 + 线程内 `taf` 缝合并行导出器（`dropin/halAppendSubtree`、`dropin/hal2maf`）及离线 `chal2hal` 工具。 | `chal2hal` 产出的 `.hal` 通过 `halValidate` 且数组 `100%` 一致；导出的 `.maf` 与官方 `cactus-hal2maf` 块/坐标/碱基 `100%` 对齐。 | 归档 + 导出阶段从 **`4,971 s`（`83 分钟`）骤降至 `≤ 30 s`**！ |
| **`M2` `RabbitCons` 与 `Stage D2` 单机 `10×` 达成** | `第 5–9 周` | ① 实现 `dropin/cactus_consolidated`（确定性哈希 + `FlatPinch` 内存压缩 + 并行 `CAF/Ref` + `AVX-512` `cPecan` + `BAR` LPT）；<br>② 实现 `dropin/cactus` 原生 C++ DAG 驱动器（移除 Python Toil，内嵌多线程 `Red` 与常驻 `32t` `RabbitLastz`）。 | 固定种子下与原版 Cactus 全基因组多视角（`galGal6 / taeGut2 / aquChr2`）直系同源、共直系同源、CDS、UCE、FDR **100% 等价（零精度损失）**。 | `consolidated` 降至 **`≤ 1,300 s`**（RSS `< 20 GiB`），`lastz` 降至 **`~3,800 s`**，**端到端总墙钟 `≤ 5,500 s`（`~1.5 h`，单节点正式突破 `>11×`！）**。 |
| **`M3` x86 集群 MPI 分布式版** | `第 10–13 周` | 完成 `MPI + OpenMP` 跨分支流水线 + 单祖先内部 `Subflower` 跨节点分片调度 + `MPI-IO` `.chal/.maf.gz` 写出。 | 单节点与多节点（1 vs 16 节点）运行输出 **100% 确定性一致**。 | 16 节点 x86 集群上 10 鸟全流程 **`< 10 分钟`（`>100×`）**；百物种级测试线性强扩展效率 `>70%`。 |
| **`M4` “灵晟” LineShine 移植与调优** | `第 14–18 周` | 完成 `ISA-HAL` 的 `ARMv9 SVE/SME` 后端（本地 QEMU SVE 预验证）、`4 Rank/节点` Chiplet 拓扑、`64 GB HBM` 热驻留与 `SDMA` 双缓冲适配。 | `ARMv9 SVE/SME` 与 `x86 AVX-512` 输出在 Tier-1/Tier-2 门禁下完全一致。 | 单台 LineShine 节点（`608C`）吞吐达双路 x86 节点的 **`2.5×–4×`**，支撑千基因组级超算大规模运行。 |

---

## 五、 已落地里程碑实测进展（`a5000` 双路 `Xeon Platinum 8373C` `72C`）

| 里程碑 | 状态 | 核心实现 | 精度验证结果 | `a5000` 实测加速比 |
| :--- | :---: | :--- | :--- | :--- |
| **`M0`：`dropin/lastz` 零损加速** | **已完成 (`853c743`)** | 反向 Kogge-Stone 32 通道左向 X-drop 扫描 + Class-7 IUPAC 哨兵修复 `t_cls==NULL` 熔断 + 常驻线程池 + `/dev/shm` 128-bit 内容哈希只读 `mmap` 索引池 | `183/183` 多 ISA 单测 + `aquChr2_3 × Anc3_5` (`98.2M × 94.7M`) 全量 PAF `cmp -s` **100% 字节一致** | 单核 `3.09×` (`780.97s → 252.56s`)；`32t` 热缓存 **`39.5×`** (`19.77s`)；IUPAC `'R'` 块 **`28.4×`** (`124.77s → 4.39s`)；`72C` `18×4t` Toil 波次 **`59.8×`** (`13.05s`，内存增量 `27.25G → 16.10G`) |
| **`M1`：方案 `3B` `.chal` 列式归档与极速 MAF** | **已完成** | 零 HDF5 追加式 SoA 列式归档 `.chal` (`CHAL0001` + 并行块级 ZSTD) + `dropin/{halAppendCactusSubtree,halAppendSubtree,halStats,halSetMetadata,hal2fasta,hal2maf}` + 3 阶段 OpenMP 区间游程（Interval-Run）MAF 导出器 + 离线无损 `chal2hal` | `chal2hal` 通过官方 `halValidate` 与 `h5py` 底层 `DNA/TOP/BOTTOM/SEQIDX` 数组 SHA-256 **100% 一致**；真实鸟类 20 MB `Anc6` 及 3 层渐进树全模式 `.maf` **100% 字节一致** | 10 物种 19 基因组 (`475 Mbp` DNA，`346.6 MiB` MAF)：归档体积缩小 **`2.59×`** (`97.2 → 37.5 MiB`)；子树追加快 **`7.9×–14.2×`**；`hal2maf` 单核快 **`54.3×`** (`105.9s → 1.95s`)、`72t` 快 **`214.7×`** (`105.9s → 0.49s`)！ |

