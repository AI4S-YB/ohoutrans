# 基准记录

## 2026-08-16 · ohoutrans-kmer count vs jellyfish count+dump（首条）

- **数据**: sample_data/test_Trinity_Assembly PE reads（reads.left/right + reads2.left/right 合并，
  按 DigiNorm both.fa = cat left right 的真实用法），取前 400k 行 = **100,000 条 reads**，
  fq→fa 后 `/tmp/bench.fa` = 11.3 MB。
- **参数**: `-m 25 --canonical`；线程对齐 4（jellyfish `-t 4`，Rust `RAYON_NUM_THREADS=4`）。
- **规模**: 去重 canonical 25-mer（计数 ≥1）= **518,514**；dump 输出 15.1 MB。
- **机器**: 128 核登录节点（本机）。

| 步骤 | wall（3 次取代表） | RSS |
|---|---|---|
| jellyfish count -s 100M -t 4 | 0.84 s（0.82/0.85/0.84） | 626 MB |
| jellyfish dump -L 1 | 0.11 s | 3 MB |
| **jellyfish count+dump 合计** | **~0.95 s** | **~626 MB** |
| Rust ohoutrans-kmer count（含 dump 输出，单进程） | **0.30 s**（0.31/0.30/0.29） | **86 MB** |

注：spec 命令原样 `-s 2G` 时 jellyfish 为 8.82 s / 8.7 GB RSS——大头是 2G 槽位哈希预分配
（518k k-mer 用不到），对本文数据无代表性，故公平对比取尺寸合适的 `-s 100M`。

- **等价性**: `cmp <(sort b.jf.dump) <(sort b.rs.dump)` → **BENCH-EQUIV**（排序后逐字节相等；
  两方遍历序均为哈希序不定，等价性按多重集判定）。
- **结论**: 同等 4 线程下 Rust 计数+落 dump 一体化比 jellyfish count+dump 两步快 ~3.2×、
  峰值内存 ~1/7，输出多重集逐字节等价。

## P1 最终审查补记（2026-08-16）：计数器内存随线程数放大（P5 工作项依据）

稠密数据实测（200k PE reads/100bp，~7.9M distinct 25-mer，45.8MB both.fa）：

| 场景 | 峰值 RSS |
|---|---|
| diginorm 全流程（88MB PE fq，默认 128 线程） | 2.32 GB（~26× 输入） |
| 同上 RAYON_NUM_THREADS=4 | 1.04 GB（~12×） |
| 仅 count：4T / 16T / 64T / 128T | 824 MB / 1.25 GB / 1.94 GB / 2.22 GB |

**结论**：rayon fold 的每个并发累加器在稠密数据上趋近全表大小，峰值 ≈ 表 × 并发段数，随核数线性增长。P1 计划偏离注记的"~18B/kmer"被此实测证伪（该估算仅在固定 4 线程的基准下近似成立）。外推 10M PE reads（4.4GB fq）峰值 25–45+ GB。

**P5 正式工作项**（据此立项）：
1. 分片开放寻址表（按 kmer 哈希分片，内存 = 1× 表、与线程数无关）——spec §5.2 原设计
2. ohoutrans-common 按记录块边界的零拷贝迭代器（替代整文件读入 + Vec<Vec<u8>> 拷贝）
3. diginorm 各阶段管道化（raw/fa/both/stats 行/排序副本多份并存 → 流式）
4. --JM/--max_memory 护栏接线（estimate_hash_size 目前无生产调用方）
5. 多文件逗号列表 / --left_list（ReadsInput 单路径 → 列表）

## 2026-08-16 · ohoutrans-inchworm vs 原版 inchworm（P2 门）

- **数据**: sample_data/test_Trinity_Assembly `reads.left.fq.gz` 全量 fq→fa（3.4 MB）→
  jellyfish `-m 25 --canonical -s 100M` dump = **288,470 kmers**（8.4 MB dump 文件）。
- **参数**（主线形态，Trinity:2654-2712 同形）: `--kmers <dump> --run_inchworm -K 25
  --monitor 1 --DS --min_any_entropy 1.0 -L 25 --no_prune_error_kmers`；并行轮加
  `--num_threads 6 --PARALLEL_IWORM`（单线程轮 `--num_threads 1`）。
- **oracle**: `trinityrnaseq-v2.15.2/Inchworm/bin/inchworm`（本机已 make）。
- **方法**: 每配置 3 次独立复测，`/usr/bin/time -v` 取 wall 与峰值 RSS；
  机器同前（128 核登录节点）。二进制均为 release/profile 构建。

| 配置 | 原版 wall ×3 | 原版 RSS 峰值 | Rust wall ×3 | Rust RSS 峰值 |
|---|---|---|---|---|
| 单线程 | 0.72 / 0.73 / 0.52 s | 26.1 MB | **0.36 / 0.41 / 0.35 s** | **22.5 MB** |
| 6 线程 PARALLEL | 0.72 / 0.81 / 0.80 s | 22.1–25.0 MB（随竞态波动） | **0.36 / 0.37 / 0.41 s** | 24.2–25.2 MB |

- 单线程 ~**2.0×** 快、RSS 低 ~14%；6 线程 PARALLEL ~**2.1×** 快、RSS 持平。
  该输入规模（28 万 k-mer，亚秒级）下并行对**两侧都无收益**——线程池/竞态开销主导
  （原版还多 per-thread tmp 文件往返）；扩展数据下的并行收益待 P3+ 复测。
- **contig 数**: 单线程 824 vs 824（两侧同）；PARALLEL 双方 run-to-run 漂移
  （原版 838/836/833，我们 834/828/841）——弱一致清零竞态，by-design
  （各自两次运行的 rc 不变多重集自差也各有 26/838、22/834）。
- **等价性**: 单线程 rc 不变序列多重集差 **26/824（3.2%）**，在既定种子平局带内
  （T5/T7 轮 822 contig 实测 **3.6%**（kmers 模式）/ 4.4%（reads 模式）；本轮 dump
  为 jellyfish 重建、哈希序漂移致数字小幅波动）；以原版 `--monitor 2` 种子序**重放则
  逐字节一致**（smoke / sample_data kmers / reads 三组 BYTE-MATCH，T5/T7 结论）——
  残余差异全部归因种子平局排序序，非贪心核心。
- **结论**: 主线参数形态下 Rust inchworm 单线程与 6 线程 PARALLEL 均约 2× 于原版、
  峰值内存单线程低 14%（并行持平），正确性由重放逐字节 + 多重集平局带双锚定。

## 2026-08-17 · ohoutrans-chrysalis 全链路 vs 原版六程序串联（P3 门）

- **数据**: fixtures/p3 链（sample_data 真实数据）：`gff.iworm.fa`（219 contig，
  原版 inchworm 产物过滤所得）+ `gff.reads.fa`（61,150 reads）→ 55 组件 / Cbin0。
- **双方管线**: 原版 = GraphFromFasta → `sort -k9,9gr` → BubbleUpClustering →
  CreateIwormFastaBundle → ReadsToTranscripts → `LC_ALL=C sort` → FastaToDeBruijn
  → partition perl → QuantifyGraph ×55（shell 串联，`/usr/bin/time -v` 计全程）；
  Rust = `ohoutrans-chrysalis chrysalis-all -t N` 单进程全链（内含排序与逐组件 quantify）。
  参数同 Trinity:2180 实参形态。二进制均为 release 构建；每配置 3 次独立复测。

| 配置 | 原版 wall ×3 | 原版 RSS 峰 | Rust wall ×3 | Rust RSS 峰 |
|---|---|---|---|---|
| -t 1 全链 | 12.09 / 11.39 / 11.45 s | 466 MB | **9.31 / 9.98 / 10.35 s** | **147 MB** |
| -t 4 全链 | 4.40 / 4.69 / 4.29 s | 466 MB | 8.76 / 9.04 / 8.77 s | 147 MB |

- 分阶段（-t 4，大头三项；3 次代表值）：

| 阶段 | 原版 wall | Rust wall | 备注 |
|---|---|---|---|
| graph-from-fasta | 0.97–1.04 s | **0.49–0.56 s**（~1.9× 快） | |
| reads-to-transcripts | **2.52–2.98 s** | 6.26–6.57 s（~2.4× 慢） | Rust t4 与 t1 几乎持平——本版 rtt 并行度不足，P4 优化项 |
| quantify ×55 组件 | 4.19–4.24 s | **2.22–2.39 s**（~1.8× 快） | 逐组件串行，双方同形态 |

- **RSS**: 全链峰值 147 MB vs 466 MB（~1/3.2）——原版大头在 GraphFromFasta 的
  weldmer/对齐结构（其 RSS 不随 -t 变化）。
- **等价性**: xcheck-chrysalis 7/7（边多重集 24 边全等 / bundle 逐字节 / 分区逐字节
  55 组件 / quantify 刀口边白名单 c0 8 + c2 4 行 / chrysalis-all 自一致）。
- **结论**: 单线程全链 Rust 快 ~1.2×、峰值内存 ~1/3.2；-t 4 下原版 OMP 并行
  （GFF + ReadsToTranscripts）占优（~2.1× 于我们）——我们的 ReadsToTranscripts
  多线程未生效是唯一短板，已记 P4 优化项；正确性由七重对拍锚定。

## 2026-08-18 · ohoutrans-butterfly vs 发布版 Butterfly.jar（P4 门）

- **数据**: fixtures/p3/quantify 的 c0/c1/c2（orig.graph.out + orig.reads.out，
  原版 Chrysalis 真实产物；reads 条数 N = 4342 / 9773 / 7669）。
- **形态**: EM 主线（`-N <reads> -L 200 -F 10000 -R 2 -C prefix`，jar 加 `-V 10`）。
  jar = `$TRINITY_SRC/Butterfly/Butterfly.jar`（发布版 312f…，裁定见 setup.md），
  `java -Xmx4g`；Rust = `target/release/butterfly`。每配置 3 次独立复测，
  `/usr/bin/time -v` 取 wall 与峰值 RSS；机器同前（128 核登录节点）。

| 组件 | jar wall ×3 | jar RSS 峰 | Rust wall ×3 | Rust RSS 峰 |
|---|---|---|---|---|
| c0 (N=4342) | 1.28 / 1.09 / 1.11 s | 239–249 MB | **0.03 / 0.03 / 0.03 s** | **9.2 MB** |
| c1 (N=9773) | 1.82 / 1.54 / 1.99 s | 358–493 MB | **0.55 / 0.55 / 0.55 s** | 355 MB |
| c2 (N=7669) | 1.71 / 1.79 / 1.65 s | 347–360 MB | **0.66 / 0.67 / 0.66 s** | 403 MB |

- **wall**: Rust 快 **~2.5×（c1/c2）至 ~40×（c0）**——c0 上 jar 的 JVM 启动 + 类加载
  （~1s）占绝对大头；Rust 侧无固定开销，小组件差距被放大。
- **RSS**: c0 上 Rust 9.2 MB（jar 的 ~1/27）；c1/c2 上两侧同量级（Rust 略高 ~10%，
  组件线程大栈 + 全量 read 装载），jar 的 JVM 基线 (~200MB) 使其下限更高。
- **等价性**: xcheck-butterfly 6 检查点 = 3 PASS + 3 PASS-WARN
  （c0/em 序列多重集全等仅顺序差；c2 各多 1 条 [2182] 短异构本——jar 侧丢弃，
  黄金序列全覆盖，见 porting-map 验证资产节）。
- **结论**: 主线参数形态下 Rust butterfly 对小组件快一个量级、对中组件 ~2.5×，
  峰值内存小组件低 ~27×、中组件持平；正确性由 8 层对拍 + 组件端到端锚定。

## 2026-08-18 · P5-T4：全管线 RSS 基准（护栏接线 + backlog 裁定依据）

- **数据**: sample_data/test_Trinity_Assembly 全量 PE（reads+reads2 各侧合并，
  fq.gz 4 文件合计 ~5.0 MB gz / 118 MB 解压 fq；diginorm 后 both.fa ≈ 21.7 MB）。
- **命令**: `trinity-cli --seqType fq --left ... --right ... --max_memory 2G --CPU 8 --output ...`
  （`/usr/bin/time -v` 取 wall 与峰值 RSS；release 构建）。

| 配置 | wall | 峰值 RSS | 产出 |
|---|---|---|---|
| `--CPU 8`（inchworm 6T PARALLEL） | **17.4 s** | **868 MB**（0.40× max_memory） | 92 transcripts |
| `--CPU 1` | ~35 s | <868 MB | 91 transcripts（inchworm 种子平局序差异, 原版固有） |

- **确定性**: `--CPU 1` vs `--CPU 8 --inchworm_cpu 1` 最终 `*.ohoutrans.fasta`
  **逐字节一致**——GFF Phase1 / RTT 查询 / quantify 组件池的显式 -t 池
  均与线程数无关。
- **RTT 查询并行**（单元基准, 2000 reads × 300nt × 4 bundles）: -t1 3.50 s →
  -t4 0.99 s（**3.5×**），输出逐字节一致。
- **裁定**: RSS 0.40× max_memory → 分片表/流式/diginorm 管道化记入
  `docs/backlog.md`（含 revisit 触发条件），P5 不做。

## 2026-08-19 · P5 收官：端到端 wall + 断点续跑演示

### 全管线 wall 对照（sample_data，fast 档 = 截断 50000 PE reads）

`cargo xtask xcheck-trinity` 同机双侧计时（release，--CPU 8 --max_memory 2G）：

| 侧 | wall |
|---|---|
| 原版 Trinity（--no_bowtie --no_salmon） | 32.3 s |
| trinity-cli | **24.3 s**（独立直跑冷缓存下同输入 9.9 s，见下行演示首跑） |

全量（T4 记录，同上表命令不变仅去截断）：`--CPU 8` **17.4 s** / 峰值 RSS 868 MB / 92 transcripts。

### 断点续跑演示（`/tmp/p5-resume-fast`，50000 PE reads，--CPU 8）

同一 workdir 三次运行（`.ok` checkpoint 与原版同名同位）：

1. **全量首跑**（空目录）→ `FULL_WALL=9.90 s`，RSS 798 MB，94 transcripts。
2. **删 chrysalis 树 + `.quantify_graph.ok`/`.butterfly.ok` + 最终 fa 后重跑**——
   stderr 三行跳过（归一化/jellyfish/inchworm 链）：
   ```
   ---- Trinity (rust) checkpoint found, skipping: .../insilico_read_normalization/normalization.ok
   ---- Trinity (rust) checkpoint found, skipping: .../.iworm.25.asm.ok
   ---- Trinity (rust) checkpoint found, skipping: .../iworm_renamed.25.asm.ok
   ```
   → `RESUME_WALL=5.71 s`；最终 `*.ohoutrans.fasta` **序列多重集与首跑完全相等**
   （header 内图节点编号为并行编号差异，属已知带）。
3. **什么都不删再跑**——5 个 checkpoint 全部跳过，只剩 harvest 汇总 →
   `NOSKIP_NEEDED_WALL=0.14 s`。

反例（语义边界）：若删除 `inchworm.fa` 但保留 `.iworm.25.asm.ok`，下游
chrysalis 报 `no Inchworm output is detected` 非零退出——与原版 Pipeliner
"产物缺失但 .ok 在"行为一致（prep 侧会重建，chrysalis 侧要求上游产物在）。

## 2026-08-27 · 线程扩展性基准（8/16/32/64 线程）

- **数据**: 真实数据 DRR095137 前缀子集（1000 万 PE reads，R1/R2.fq.gz 合计 ~1.1 GB gz）。
- **构建**: HEAD `1f02611`（含 IO/系统开销优化与 mimalloc）；release profile。
- **配置**: `--CPU {8,16,32,64} --max_memory 64G --scratch /tmp（本地 ext4）`，输出目录在 NFS；
  每档全新跑（非续跑），`/usr/bin/time -v` 计量。机器：128 核登录节点。
- **判定**: 四档均 exit 0；转录本数 32733-32822，在 inchworm 并行平局序既定不确定带内。

| 线程 | wall | user | sys | 峰值 RSS | 转录本 |
|---|---|---|---|---|---|
| 8  | 11:20 | 2529s | 146s | 22.7 GB | 32779 |
| 16 | 9:12  | 2743s | 194s | 28.5 GB | 32749 |
| 32 | 8:00  | 3185s | 275s | 33.7 GB | 32733 |
| 64 | 7:37  | 4041s | 738s | 37.2 GB | 32822 |

- **扩展效率**: 8→64 线程 wall 680s→457s（1.49× / 8× 线程）；分档加速比 8→16 为
  1.23×、16→32 为 1.15×、32→64 仅 1.05×——**32 线程后基本饱和**。
- **代价**: user time 随线程数上升（+60% @64T，并行竞态重算与固有非确定段）；
  峰值 RSS 随线程数单调上升（k-mer 计数器并发累加器效应，~22.7→37.2 GB）；
  64 线程 sys 占比升至 15%（锁竞争/分配抖动仍存，但绝对值远低于优化前：
  同档基线 sys 2056s，现 738s，-64%）。
- **参照**: 同数据 8 线程在 IO 优化前为 ~17 min（M7 口径），现 11:20（-33%）；
  相对 v0.0.1 移植版基线 ~54 min 累计 -79%。
- **结论**: 本数据规模（10M PE）推荐 16-32 线程（wall/RSS 性价比拐点）；
  更大规模数据下并行收益需另行测量。

## 2026-12-29 · 前端分片直通计数与 IRKE 峰值 RSS 压缩（`33 ≤ k ≤ 64`）

- **数据与环境（匿名）**：同一份全量双端 RNA-seq 样本（约 2,238 万对）经 Stage 1–2 归一化后的同一份 `both.fa`；默认多 k `49,63`、`--CPU 24 --max_memory 128G --no-regroup --no_cleanup`。三臂共享同一 `both.fa` 与 Stage 1–2 断点，只跑到 K63 IRKE 完成（额外等 2s 收尾后停止进程组）。
- **内存口径**：直接读取程序内部 `.stage_memory` 记录的内核 `VmHWM`（进程生命周期单调高水位，单位 GiB = kB / 1,048,576），不依赖外部定时轮询 `/proc/<pid>/status` 的采样间隔（外部负载高时 0.2s 轮询会漏掉短尖峰）。两臂计时期间存在外部负载波动，wall 时间仅作趋势参考。

### 峰值 RSS 消融（内核 VmHWM，GiB）

| 阶段 | Base（旧窄链：合并 u128 大表 + DashMap 目录 + 全量 Option 收集） | Opt1（仅分片直通计数） | Opt2（分片直通 + IRKE 收集/释放优化） |
|---|---:|---:|---:|
| `iter_k49` `kmer_count` | 36.88（末 RSS 16.82） | 23.60（末 RSS 17.39） | **23.40**（末 RSS 17.28） |
| `iter_k49` `inchworm` | 36.88（末 RSS 0.22） | **32.06**（末 RSS 0.33） | **23.40**（末 RSS 0.39） |
| `iter_k63` `kmer_count` / `kmer_load` | 37.40（末 RSS 16.77） | 32.06（末 RSS 17.19，HWM 沿用前轮） | **23.40**（末 RSS 16.93） |
| `iter_k63` `inchworm` | 37.40（末 RSS 0.20） | 32.06（末 RSS 0.26） | **23.40**（末 RSS 0.30） |
| **全程峰值** | **37.40**（40.16 GB） | **32.06**（−14.3%） | **23.40**（**−14.00 GiB / −37.4%**） |

三处叠加收益对应的根因：
1. **免全量终点合并**：旧窄链 512 个分片表统计完后合并进一个新 `FxHashMap<u128, u32>`（约 2.7 亿键），合并期两代表格并存，把计数峰值顶到 ~37 GiB；新链保留分片表不交合并（键按 hash 分片互不相交），trusted 注入与逐分片剪枝直接在分片上原地完成。
2. **IRKE 目录零拷贝包装**：旧链把窄表再整体插入 `DashMap` 才启动 IRKE，新链用 `RwLock<FxHashMap>` 直接包装那 512 个分片表，保留原有「惰性置 0 不删键」清除语义与固定 `size()` 语义。
3. **IRKE 收尾紧凑收集与种子提前释放**：`parallel_greedy_core` 内各 chunk 直接 `push` 非空 `IwormRecord`（旧实现先建满容量 `Vec<Option<IwormRecord>>` 再 `flatten` 成双份驻留），并行循环一结束立即 `drop(kmers)` 释放约 4.1 GiB 种子 `Vec` 再汇总记录；非空记录的相对先后顺序与旧实现逐条一致，故后续 hash 首次去重和 FASTA 输出顺序逻辑不变。Opt1→Opt2 把 IRKE 自身峰值从 32.06 GiB 压到 ≤23.40 GiB（低于计数峰值，不再冒头）。

### 精确性与断点兼容

- 落盘 `TRM3` 文件（9 字节头 `TRM3` + u32 k + u8 ds，之后每条 36 字节 = 32B `KmerId` LE + 4B count LE）与旧 `save_counts_bin128` / `load_counts_bin` **格式完全互通**，`load_counts_sharded128` 用 8 MiB `BufReader` 流式装载。
- K49（272,943,556 条）与 K63（279,101,522 条）的 `TRM3` 记录多重集经 numpy 结构化数组多项校验（`n`、键 `lo/hi` 和、计数和 `sum_cnt`、`xor_mix`）：**Opt1 / Opt2 与 Base 全部 100% 一致**（`sum_cnt` K49 = 2,370,137,107，K63 = 2,044,815,088）。
- K63 注入 K49 `trusted` 后的 `Kcounter hash size` 在 Opt 各臂间相差约 300–470 / 2.80 亿（0.00017%），源于 K49 并行 IRKE 跨次运行的 contig 边界非确定性改变 trusted 输入集合，而非计数差异（K49 初始计数表本身逐整数完全相同）。单元测试对拍验证：同一表上分片剪枝结果与原窄表剪枝 `flatten` 后逐键相等；trusted 注入 vacant-only 计数一致；`TRM3` 保存→既有 `load_counts_bin` 读取与 `load_counts_sharded128` 往返一致。
- `k < 33` 或 `k > 64` 时 `orchestrate` 仍走原 `CountMap` 宽链路径，行为完全不变。

### 下游有参组装质量核验（同版本 Stage 3–6 fresh）

把 Base 与 Opt2 两组真实 K63 `inchworm.DS.fa` 分别作为 `--guided-contigs` 传给同一个旧版 release 二进制，在**本种参考**下跑全新有参组装（`--CPU 12 --max_memory 96G --no-regroup --no_cleanup --guided-engine bin`，两臂并行各 12 线程），取每基因最长转录本跑 BUSCO 6.1.0 `-m transcriptome`（离线 `embryophyta_odb10`，`n=1,614`）：

| 指标 | Base contigs | Opt2 contigs | 差值 |
|---|---:|---:|---:|
| 表达蛋白 `id95_cov90`（TPM≥1） | 84.05% | 84.03% | −0.02pp |
| BAM 支持蛋白集 `id95` | 96.59% | 96.57% | −0.02pp |
| 参考主转录本 `R90` | 0.6593 | 0.6590 | −0.0003 |
| 精确内含子链占比 `iprec` / recall | 0.3120 / 0.6474 | 0.3125 / 0.6480 | +0.0005 / +0.0006 |
| 主 fasta 转录本数 / N50 | 172,440 / 1,759 | 172,447 / 1,759 | +7 / 0 |
| manifest full / partial / missing | 17,065 / 9,626 / 8,967 | 17,102 / 9,572 / 8,984 | full +37 |
| BUSCO C（S / D / F / M，整数） | 93.2%（1477 / 28 / 59 / 50） | 93.4%（1477 / 30 / 59 / 48） | C +2，S 不变，F 不变，M −2，D +2 |

两臂 IRKE contig 池（长度 ≥100 过滤）的蛋白 `id95`（TPM≥1）分别为 79.28%（13,388 条）与 79.179%（13,371 条）。上述所有差异（蛋白/BAM/R90 ≤0.03pp、`iprec` ≤0.05pp、BUSCO C 差 2/1614）均处于并行 IRKE 同参数跨次运行的正常波动带内。BUSCO 的 `S+D=C`、`S/D/F/M` 与 JSON 及 `full_table.tsv` 去重计数交叉核验通过，主 fasta 条数与 `gene_trans_map` 行数相等断言通过。

测试与静态检查：`cargo test --workspace` debug **792 passed / 0 failed**；`ohoutrans-kmer` / `ohoutrans-inchworm` / `ohoutrans` 三 crate release（含 all targets）**369 passed / 0 failed**；`cargo check --workspace --all-targets` 零编译警告，新增代码无新 clippy 警告。
