# ohoutrans

**[English](README_English.md)** | 中文

ohoutrans 是一个用 Rust 独立实现的短读长 RNA-seq **转录组组装器**，支持两种模式（**有参考时推荐优先用 `--ref` 有参模式**）：
- **参考引导有参（`--ref`，推荐模式）**：只要你有本种或同属近缘参考（参考基因组+GFF3/GTF，或近缘转录本/CDS FASTA），优先选它。不用 bowtie 比对基因组，而是用「锚点定位 + reads 招募 + 局部位点组装 + 未招募救援」产出**带参考基因归属**的多异构体转录本；本种/近缘参考下表达蛋白精确复现和 BUSCO 保守基因完整度都优于纯无参。唯一可选外部工具是 `miniprot`（Conda 环境已自带）。
- **经典 de novo（无参备选，零外部依赖）**：不传 `--ref` 时的默认运行方式。适合**没有合适参考**、或参考分歧大到**跨属远缘**（跨物种招募损失可能超过无参）的场景，也可作为有参的补充对照。一个二进制跑完归一化、多 k 组装与去冗余。

仓库地址：https://github.com/shengxinzhuan/ohoutrans

---

## 一、安装

要求 Linux（x86_64 为主），运行不需要 root。支持 Rust **≥ 1.87** 和 C 编译器（仅源码编译时需要）。完整参数与所有高级开关统一看 `ohoutrans --help`。

### 方式 A：Conda 一键部署（推荐，自带编译链和 `miniprot 0.18`）

机器已有 `conda` 即可（没有的话先用官方 Miniforge 安装器免 root 装到 `$HOME/miniforge3`）。进入仓库后跑：

```bash
git clone https://github.com/shengxinzhuan/ohoutrans.git
cd ohoutrans

bash scripts/install_conda.sh                # 直连 conda-forge 快时用这条
bash scripts/install_conda.sh --cn-mirror    # 国内网络慢时用这条（临时用中科大镜像，不改全局配置）
conda activate ohoutrans
ohoutrans --version
```

常用选项：`--update-env`（`git pull` 后顺带更新环境包）、`--in-current-env`（装进当前已激活的 conda 环境）、`--help`。重跑脚本默认复用已有环境直接快速重编安装。

**Conda 两个常见卡点**：
- `conda activate` 报 `CommandNotFoundError`：先执行 `source "$(conda info --base)/etc/profile.d/conda.sh"` 再激活（或运行一次 `conda init bash` 后重开终端）。
- 环境建好但 `cargo` 拉 crates.io 很慢/超时：在 `~/.cargo/config.toml` 配置国内 sparse 镜像后重跑 `bash scripts/install_conda.sh --in-current-env`。

### 方式 B：手动 cargo 编译（机器已有 Rust ≥ 1.87 + gcc/clang）

```bash
cargo build --release --bin ohoutrans
# 可执行文件：target/release/ohoutrans
```

也可以运行 `bash scripts/release.sh` 打成 tar.gz 分发包拷到同架构机器直接运行。纯 de novo 编译后零外部依赖；有参模式要调用 `miniprot`（建议 0.18，`conda install -c bioconda miniprot=0.18` 即可）。

---

## 二、默认用法（有参考时优先用 `--ref`）

### 1. 推荐模式：参考引导有参（`--ref`）

> **为什么推荐**：有本种或同属近缘参考时，`--ref` 用默认参数就能拿到比纯无参更高的表达蛋白精确复现和更低的 BUSCO 缺失（完整 BUSCO 90.7%–92.8% vs 无参 86.1%），并直接给出参考 `gene_id` 归属、两列 `gene_trans_map` 和每基因 `full`/`partial`/`missing` 清单。推荐优先使用 `--no-regroup` 保留每个参考基因下的全部样本 isoform（下面命令已带，想去掉家族去冗余以外的差异可自行去掉）。

默认走 `--guided-engine bin`：三通道定位 contig（DNA 唯一锚点、纯 Rust 蛋白锚点、miniprot `cs` 块）→ 原始 reads 投票招募进基因分箱（含样本 contig 中介投票 `auto`）→ 位点内 IRKE 延伸干净 contig + unitig 图多异构体组装 → 未招募 reads 自行 de novo 并双轨 miniprot 救援。**输出碱基 100% 来自样本，不填参考序列碱基。**

模式 A：参考基因组 + GFF3/GTF（推荐 `--no-regroup` 如果你只关心按参考基因输出的 isoform 全集；去掉 `--no-regroup` 则额外做家族去冗余）：

```bash
ohoutrans --seqType fq --left R1.fq.gz --right R2.fq.gz \
  --ref genome.fa --gff annotation.gff3 \
  --CPU 16 --max_memory 32G --scratch /path/to/bigdisk/scratch \
  --output /path/to/results/sample_guided --no-regroup
```

模式 B：参考转录本 / CDS FASTA（不带 `--gff`）：

```bash
ohoutrans --seqType fq --left R1.fq.gz --right R2.fq.gz \
  --ref ref_transcripts.fa --ref-gene-map ref_tx_to_gene.tsv \
  --CPU 16 --max_memory 32G --scratch /path/to/bigdisk/scratch \
  --output /path/to/results/sample_guided_tx --no-regroup
```

> **重要**：`--ref-gene-map` 是两列 TSV（`参考序列ID<TAB>基因ID`，`#` 开头为注释）。参考 FASTA 里同一基因有多条 isoform 时**务必提供它**；不传时默认**每条参考序列各自算一个独立基因位点**。GFF 模式下输出的 `gene_id` 取基因 feature 的 `ID`（或 GTF `gene_id`）。

关于 `miniprot`：默认在 PATH 中查找并用于第三通道定位和未招募救援。PATH 找不到时只打印 `WARNING` 并自动跳过这两部分（DNA 和纯 Rust 蛋白通道照常跑，不中断）；显式传了 `--miniprot-bin` 但路径不存在才会报错。

### 2. 无参备选：经典 de novo

双端（最常见）：

```bash
ohoutrans --seqType fq --left R1.fq.gz --right R2.fq.gz \
  --CPU 16 --max_memory 32G --scratch /path/to/bigdisk/scratch \
  --output /path/to/results/sample
```

- 单端：`--seqType fq --single SE.fq.gz`（与 `--left/--right` 二选一，不能混用）。
- 多样本分文件：逗号分隔，如 `--left A_R1.fq.gz,B_R1.fq.gz --right A_R2.fq.gz,B_R2.fq.gz`（顺序一一对应）。
- 链特异文库：加 `--SS_lib_type FR` 或 `RF`（单端用 `F` 或 `R`）；默认不设为非链特异。FASTA 输入写 `--seqType fa`（`.gz` 自动识别）。

### 3. 输出文件（位于 `--output` 的同级目录）

假设 `--output /data/sample`，结果写在 `/data/` 下、以 `sample.` 开头（`/data/sample/` 目录本身放运行侧文件，主要结果不在里面）：

| 文件 | 内容与用途 |
|---|---|
| `sample.ohoutrans.principal.fa` | **去冗余代表集（regroup 默认开启）**：每个家族挑一条代表（原始 reads 投票），默认只保留长度 **≥500 bp** 且票数 **≥10** 的代表。适合 BUSCO、基因集统计、功能注释 |
| `sample.ohoutrans.fasta` | **全量转录本集（不去冗余）**：保留所有 isoform 与候选。适合建库定量、可变剪接分析；有参模式下记录名为 `<gene_id>_i1`、`<gene_id>_i2`…… |
| `sample.ohoutrans.family_map` | 两列 TSV：`家族ID<TAB>转录本名`，`principal.fa` 序列名前缀即家族 ID |
| `sample.ohoutrans.fasta.gene_trans_map` | 两列 TSV：`基因ID<TAB>转录本名`，可直接供下游 `regroup` 等流程使用 |

- 加 `--no-regroup`：只产出 `.ohoutrans.fasta` 与 `.ohoutrans.fasta.gene_trans_map` 两个文件。
- **有参模式额外侧车文件**（都以 `sample.ohoutrans.` 为前缀）：
  - `gene_manifest.tsv`：每个参考基因的覆盖清单（10 列 TSV）。关键看 `status`：**`full`** = 位点外显子覆盖 ≥90%；**`partial`** = 有覆盖但未达 `full`；**`missing`** = 无归属转录本且参考覆盖为 0。其余列给出转录本数、参考外显子长度、覆盖比例、一致度、定位来源和招募/片段支持数。
  - `placements.tsv`：contig 片段定位到哪个基因、链向、坐标区间与定位通道来源。
  - `novel.fa`：未定位到参考基因且长度 ≥ `--min_contig_length` 的 de novo contig（`novg000001`……）。是否并入主 fasta 由 `--contig-novel`（默认 `auto`）控制：`auto` 在跨属分歧（非 DNA 单独定位占比 >4%）时把长度 ≥ `--novel-min-len`（默认 600 bp）的 novel 以同号 `novg*` 并入主 fasta 和 `gene_trans_map`，本种/近缘自动关闭只留侧车；可用 `on`/`off` 或 `--no-contig-novel` 覆盖。

### 4. BUSCO 完整性对比（每基因最长转录本）

全部按同一规则取每个基因最长的一条转录本（`ohoutrans` 按 `gene_trans_map` 的 `gene_id` 分组；StringTie 按其 GTF `gene_id` 分组），用 **BUSCO 6.1.0 `-m transcriptome`**（默认 Metaeuk + HMMER）、离线 **`embryophyta_odb10`**（`n=1,614`）评估。有参各臂均为默认 `--guided-engine bin`、默认 `auto` 招募、默认开启救援、默认 `--contig-bridge auto` 与默认 `--contig-novel auto`（本种/近缘 novel 自动关闭；跨属自动开启，最长集中包含并入的 novel 基因）：

| 组装来源（同一目标样本） | 最长转录本数 | N50 (bp) | C（完整） | S（单拷贝） | D（重复） | F（片段） | M（缺失） |
|---|---:|---:|---:|---:|---:|---:|---:|
| 无参 de novo（经典默认多 k） | 62,394 | 1,580 | 86.1% | 84.1% | 2.0% | 7.6% | 6.3% |
| **有参·本种参考（`--ref`）** | 23,503 | 1,945 | **92.1%** | 90.3% | 1.8% | 3.7% | 4.2% |
| **有参·近缘种参考 A（`--ref`）** | 22,659 | 1,933 | **92.8%** | 90.6% | 2.1% | 3.5% | 3.8% |
| **有参·近缘种参考 B（`--ref`）** | 21,513 | 1,946 | **90.7%** | 88.7% | 2.0% | 3.9% | 5.4% |
| 有参·跨属外类群参考 C（`--ref`） | 23,419 | 1,989 | **89.5%** | 86.1% | 3.4% | 3.9% | 6.6% |
| HISAT2+StringTie（本种基因组比对组装，对照） | 22,792 | 2,103 | 95.4% | 93.1% | 2.3% | 3.2% | 1.4% |
| 本种 EviAnn 官方注释（参照上界） | 35,658 | 1,914 | 95.5% | 93.1% | 2.4% | 1.9% | 2.6% |

读表要点：
- **本种与同属近缘 `--ref` 明显优于无参**：完整度 `C` **90.7%–92.8%** vs 无参 86.1%，缺失 `M` 从无参 101 个降到 **61–87 个**（少漏 14–40 个核心保守基因），`D` 保持 1.8%–2.1% 低位；这三档 `contig-bridge` 与 `contig-novel` 两个 `auto` 均自动关闭。本版起 miniprot 第三定位通道默认放宽次级输出比例（避免默认 `--outs=0.99` 在大靶标池压制跨物种正交命中），使四档 `full` 基因数增加 353–426 个、蛋白 `id95` 微升 0.06–0.14pp（本种/近缘精确内含子链占比微降 0.3–0.5pp）。
- **跨属远缘参考现已反超纯无参 BUSCO**：在 `--contig-bridge auto` 之上，`--contig-novel auto` 自动把跨属未定位样本 contig 中长度 ≥600 bp 的 3,677 条并入主结果（序列 100% 来自样本，无参考碱基），叠加定位改进后跨属 `C` 从 82.6% 升至 **89.5%**（高于无参 86.1%），`M` 从 225 降到 **106**、`S` 79.1%→**86.1%**、`D` 3.5%→**3.4%**；蛋白 `id95` **73.50%→77.14%**、BAM 支撑 **85.33%→89.48%**。代价：最长集因纳入 novel 基因 N50 2,067→**1,989 bp**，`F` 3.5%→3.9%，精确内含子链占比 26.50%→25.92%（−0.58pp）；与无参比 `C`/`S` 更高、`F` 更低，但 `D`（3.4% vs 2.0%）和 `M`（6.6% vs 6.3%）略高。
- **互补性与结构口径**：无参与本种有参完整 BUSCO 互补（无参独有 65 个、本种有参独有 162 个，**并集 1552 / 96.2%**）；跨属有参与无参互补同样强（跨属独有完整 **154 个**、无参独有 **99 个**，**并集 1,544 / 95.7%**）。本种精确内含子链占比 **31.54%**（仍高于 StringTie 30.41%）。四档均为纯默认全新全链实测（BUSCO 经 JSON 与 `full_table.tsv` 双重核对），机制与消融取舍见 [`docs/guided-benchmark.md`](docs/guided-benchmark.md) 第十节。

### 5. 断点续跑与必避的坑

- **断点续跑**：用**同一个 `--output`**（若指定过 `--scratch` 也用同一个）重跑同一命令，已完成的 `.ok` 阶段直接跳过。`.ok` **不核对参数是否改变**——换了输入或上游参数要换 `--output` 或先删掉旧断点/中间目录（有参切换 `--ref`/`--gff` 有防串保护；有参重算救援或局部组装会自动复用前置定位与 `bins/`）。
- **`--scratch` 尽量显式给大硬盘目录**：默认在 `${TMPDIR:-/tmp}` 下按输出路径哈希建目录。如果 `/tmp` 是 tmpfs（内存盘），几十 GB 中间文件直接吃内存导致 OOM；显式指定 `--scratch` 后程序不再做空间预检也不自动换目录。
- **`--max_memory` 不是硬内存上限**：只接受正整数加 `G`（如 `32G`，不支持 `1.5G`/`16000M`）。它只在归一化和 k-mer 计数前做预算下限检查并指导哈希表预分配，**不会阻止操作系统 OOM**。被 OOM 杀掉：先确认 scratch 不在 tmpfs，再降低 `--CPU`、保留默认归一化后重跑续跑。
- **不要传 Trinity / bowtie 专有参数**：`--no_bowtie`、`--no_salmon`、`--genome_guided`、`--JM` 等一律不认识并报错退出（退出码 1）。有参需求用 `--ref`。
- **改 k 值注意拼写**：单 k 用 `--KMER_SIZE`（不是 `-K`），单独给会自动切单 k 模式；它与 `--multi-k`、`--no-multi-k`、`--recursive` 互斥。
- **不要让两个任务并发用同一个 `--output`**：共用中间目录和 `.ok` 会互相踩踏。另外并行组装同分种子顺序不固定，两次运行结果不能用 `diff`/`cmp` 逐字节比，应按序列集合或指标比较。

---

## 三、若干推荐参数

**模式选择建议**：有本种或同属近缘参考时优先 `--ref` 推荐模式（参考越近收益越大，本种/近缘最稳）；跨属远缘参考下默认 `--ref` 的 BUSCO 完整度（89.5%）已高于纯无参（86.1%）且与无参高度互补（并集 95.7%），推荐 `--ref` 与无参并用互补；追求更低重复 `D` 或保守无参考对照时可配纯无参。

原则：**默认值就是调好后的推荐起点**，下面的表只在你有特定需求时才需要改。全部参数（含高级调优项）以 `ohoutrans --help` 为准。

### 1. 通用与资源

| 场景 | 推荐写法 | 说明（默认值） |
|---|---|---|
| 多核加速 | `--CPU 16` | 默认 `2`；线程越多峰值内存也会升高 |
| 内存预算 | `--max_memory 32G` | **必填**；按作业分到的真实内存留点余量填写，不建议虚高 |
| 中间文件位置 | `--scratch /data/big/scratch` | 强烈建议显式给物理硬盘路径（避免 `/tmp` tmpfs 吃内存） |
| 最短输出长度 | `--min_contig_length 200` | 默认 `200`（最小允许 `100`）；有参下也是 novel 侧车长度门槛 |
| k 值策略 | 保持默认 `auto` | 默认按读长自动选多 k（顶 k ≤63，如 150bp 选 `49,63`）。自定义列表用 `--multi-k 25,49,63`（严格递增 `15..=127`）；特殊对比才用 `--KMER_SIZE 25` 单 k |
| k-mer 最小计数 | `--min_kmer_count 1` | 默认 `1`（别名 `--min_kmer_cov`）；极低深度数据不建议盲目调高 |

### 2. 去冗余（regroup，默认开启）

| 场景 | 推荐写法 | 说明 |
|---|---|---|
| 只保留全量转录本 | `--no-regroup` | 关闭去冗余，只产 `.fasta` 与 `gene_trans_map` |
| 觉得代表集太少/短序列被滤掉 | `--principal-min-len 200 --principal-min-supp 2` | 默认长度门槛 `500`、票数门槛 `10` |
| 只改长度门槛、保留 reads 投票 | `--principal-min-len 300` | 票数门槛仍保持 `10` |
| 不设门槛、每个家族出最长序列 | `--principal-min-len 0 --principal-min-supp 0` | **注意**：`--principal-min-supp 0` 会同时关闭原始 reads 投票，改按最长序列选代表（也不再扫原始 reads） |
| 家族合并得更宽松 | `--regroup-cov 0.6` | 默认 `0.7`（0~1）；数值越低合并越多、家族数越少 |

调 regroup 参数时不要再加 `--no-regroup`（会忽略或报语义冲突）。

### 3. 有参模式（`--ref`）推荐参数

| 场景 | 推荐写法 | 说明（默认值） |
|---|---|---|
| 本种/近缘参考标准跑法 | 只加 `--ref`（+`--gff`），或按需加 `--no-regroup` | 默认 `bin` 引擎、contig 招募 `auto`、未招募救援开、miniprot 通道开 |
| 跨物种 / 远缘参考 | 直接用默认 `auto`；特别远缘可试 `--contig-recruit on` | `auto` 在「非 DNA 通道单独定位 contig 占比 >4%」时自动开启样本 contig 中介投票招募（跨属分歧约 10% 会自动开，本种/近缘约 2% 自动关）。`--no-contig-recruit` 强制关（不能与 `--contig-recruit` 同传） |
| 远缘/跨物种参考下切片断缝桥接 | 保持默认 `--contig-bridge auto` | 默认 `auto`：与 `--contig-recruit auto` 同一个分歧判据（非 DNA 单独定位 contig 占比 >4% 自动开启，实测本种 ~1.9%、近缘 ~2.0–2.4%、跨属 ~9.6%）。开启后把定位完整样本 contig 追加进局部位点图（`--guided-engine bin`），修复切片切碎长 contig 丢内部 k-mer 的问题；关闭零额外开销，本种/近缘自动关闭保持原输出。可手动 `on`/`off` 或用 `--no-contig-bridge` 强制关 |
| 未招募救援 | 保持默认开启；想省约半分钟可关 `--no-unrec-rescue` | 未招募 reads 自 de novo + 严格/宽松双轨 miniprot 拆解与块回喂局部图。`--unrec-min-contig`（默认 `120`，≥60）控制进 miniprot 的 unitig 最短长度 |
| novel 并入主结果 | 保持默认 `--contig-novel auto` | 默认 `auto`：非 DNA 单独定位占比 >4%（跨属）自动把长度 ≥ `--novel-min-len`（默认 `600`）的未定位 novel 并入主 fasta 与 `gene_trans_map`，本种/近缘自动关；`on`/`off`/`--no-contig-novel` 可覆盖，`--novel-min-len 0` 不限长度。旧 `--guided-include-novel` 仍兼容（未给 `--novel-min-len` 时按 0 全量并入） |
| 限制每基因 isoform 数 | `--guided-max-isoforms 5` | 默认 `10`（≥1），按净外显子有效分排序优先保留干净 isoform |
| 局部组装灵敏度/内存 | `--guided-local-k 31`、`--guided-min-cov 2` | 局部位点 de Bruijn k（默认 `31`，15..=31）与最低 k-mer 计数（默认 `2`，≥1）；另有 `--guided-max-reads-per-locus`（默认 `2000000`）防爆 |
| 实验引擎 A/B：`graph` | 同 `--output`/`--scratch` 加 `--guided-engine graph` | 参考骨架进图 + 双证据解图 + 样本见证门控（默认仍是 `bin`）。`--guided-ref-weight`（默认 `1.0`，设 `0` 为纯样本对照）、`--guided-witness-cov`（默认 `2`）。两引擎前置 contig/定位/分箱共用，局组装缓存与 `.ok` 分开互不覆盖，切换引擎不用重跑前置 |
| miniprot 路径或关闭 | `--miniprot-bin /path/to/miniprot` 或 `--no-miniprot` | 默认 PATH 中的 `miniprot`；`--no-miniprot` 跳过 miniprot 定位通道与未招募救援。还有 `--miniprot-max-intron`（200000）、`--miniprot-min-contig`（300）、`--miniprot-keep-frac`（0.5） |
| 参考 DNA/蛋白锚点微调 | 一般用默认即可 | `--guided-seed-k`（21）、`--guided-min-anchors`（2）、`--guided-min-margin`（2.0）、`--guided-protein-k`（5，设 `0` 关蛋白锚点）等完整见 `--help` |

**有参模式兼容性约束**：不能与 `--recursive` 或非 `classic` 的 `--path-engine`（`rnaspades`/`gtasm`）同用（直接报错）；`--gap-close-spades`/`--graph-clean-rnaspades`/`--stitch` 在有参下忽略并警告。反过来，不带 `--ref` 时传 `--guided-*` 等参数只会警告并忽略，不影响经典 de novo。

---

## 四、能力的变化（版本迭代）

### 当前主线（main 分支，v0.7.0 之后，尚未打新 tag）

- **项目与产物更名**：二进制、crate 与默认产物后缀统一为 `ohoutrans`（如 `*.ohoutrans.fasta` / `*.ohoutrans.principal.fa`，旧版 `.Trinity.*` 后缀已替换）。**老脚本若写死 `.Trinity.*` 路径需同步改**（v0.7.0 及更早 tag 编译出的二进制仍是旧后缀）。
- **一键部署与 CLI 自检**：新增 `environment.yml` 与 `scripts/install_conda.sh`（含 `--cn-mirror`），所有发布二进制补齐 `--help` / `--version` 与参数报错校验。
- **新增非 Trinity 路线的参考引导有参模式（`--ref`）**：支持基因组+GFF3/GTF 与参考转录本/CDS FASTA；三通道 contig 定位（DNA 唯一锚点、纯 Rust 6 帧蛋白锚点、miniprot `cs` 块）、IRKE + unitig 局部多异构体组装，序列 100% 样本碱基；兼容两列 `gene_trans_map` 与默认 `regroup`，附 `gene_manifest.tsv`（`full`/`partial`/`missing`）等侧车，支持断点续跑与换参考防串。
- **位点解图双引擎与跨物种能力持续增强**：`--guided-engine bin` 持续优化，另提供参考骨架进图的 `graph` 引擎供 A/B（样本见证门控保证不输出纯参考未见证碱基）。随后加入净外显子有效分候选选优、样本 contig 中介投票招募 `auto`（跨属蛋白净提升）、未招募 reads 自 de novo + miniprot 救援，以及本轮的**局部图参考投影首尾外推 + 双轨未招募救援**（严格长路径 + 宽松 `cs` 外显子块回喂局部图，并修复跨物种未锚定头尾导致的相邻 unitig 误断边）。
  - 当前默认（已合并下条微泡清理）全新 `auto` 端到端实测：表达蛋白 `id95_cov90` 本种参考 **83.99%**、近缘种参考 A **81.42%**、跨属外类群参考 C **73.50%**；BAM 支撑蛋白 `id95` 分别达 **96.53% / 93.72% / 85.33%**；另对局部位点输出合并 **1–2 bp 移码微泡**并保留簇内连续阅读框最长者当代表，使四档参考最长集 BUSCO 完整度提升 **+2.7～+3.6pp**（novel 与峰值内存不变；精确参考内含子链占比小幅回落 1.3–1.8pp）；另新增 `--contig-bridge auto`（跨属分歧参考自动开启完整 contig 桥接进局部图，本种/近缘自动关闭零改动），跨属蛋白 `id95` 再升 6.15pp、BUSCO `C` 再升 2.6pp；随后再引入 **miniprot 3c 定位宽松次级输出**与 **`--contig-novel auto`（`--novel-min-len` 默认 600）**，纯默认全新 E2E 后四档表达蛋白 `id95` 达 **84.05% / 81.56% / 80.53% / 77.14%**（本种/近缘 A/近缘 B/跨属 C），BAM `id95` 达 **96.56% / 93.81% / 92.56% / 89.48%**，跨属 BUSCO `C` 达 **89.5%**（本种 92.1%）。详见 [`docs/guided-benchmark.md`](docs/guided-benchmark.md)。
- **大规模数据稳定性与内存优化**：修复千万级 reads 归一化时逐条小分配导致的 VMA 耗尽（`vm.max_map_count`）崩溃——平铺缓冲后峰值 VMA 约 800–900（上限 65,530），**不需要 root 改内核参数**；reads/contig 存储、计数表与图缓冲全面改为连续内存布局，峰值 RSS 与耗时显著下降（早期同规模测试峰值 RSS 从 ~83 GB 降至 ~21 GB 量级，具体取决于数据与线程数）。

### 已发布 tag 一览（时间倒序）

| 版本 | 日期 | 核心能力变化 |
|---|---|---|
| `v0.7.0` | 2026-10-29 | **去冗余交付链 `regroup` 默认开启**：按家族拆分、原始 reads 投票选代表，同时交付 `principal.fa`（代表集）与全集；支持 `--no-regroup` 等调档。（此 tag 二进制输出后缀仍是旧的 `.Trinity.*`） |
| `v0.6.0` | 2026-09-06 | 多 k `auto` + 可信片段注入成为默认链，reads 归属多值 k-mer 索引默认开启；k-mer 键位宽扩到 256 bit（显式 k 支持到 127，`auto` 顶 k 钳制在 63 保护低表达召回）；分阶段大提速与峰值内存大幅下降、组件结果打包存储降低 NFS 碎文件压力。 |
| `v0.5.0` | 2026-09-01 | **多 k 迭代组装默认开启**（小 k 片段注入后续 k 轮次）；图构建、reads 归属、归一化并行化与免拷贝，组装全长召回较单 k 基线显著提升。 |
| `v0.4.0` | 2026-08-27 | I/O 专项：组件小文件打包、`--scratch` 参数与磁盘空间预检/自动回落机制引入、FASTQ 归一化直出 FASTA、全局 mimalloc；单 k 流程端到端大幅提速。 |
| `v0.3.0` | 2026-08-26 | 首轮端到端提速（计数到组装改二进制内存直传、reads 归属提速）；引入 `--recursive` 分区递归组装与配套基准工具。 |
| `v0.2.0` | 2026-08-22 | 早期 POG/流分解实验路径与 `--recursive` 初版探索。（注：`pogflow`/`flow` 后来已退役，当前 `--path-engine` 只接受 `classic`、`rnaspades`、`gtasm`） |
| `v0.0.1` | 2026-08-20 | 首个全流程跑通的单 Rust 二进制版本：自研 Inchworm、Chrysalis、Butterfly 三阶段与归一化/k-mer 计数一体化，摆脱 Perl/Java/外部计数器运行时依赖（当时单 k 默认 k=25）。 |

---

## 五、排障速查与开发文档

- **被 OOM killer 杀掉**：① 查 `--scratch` 是不是落在 tmpfs（`df -T /tmp`），是就换物理硬盘 `--scratch`；② 把 `--CPU` 减半；③ `--max_memory` 填真实可用预算（如分到 64G 填 `--max_memory 60G`），别关归一化。
- **结果能不能跨两次运行逐字节比？** 不能。并行 contig 同分种子顺序与输出遍历顺序不固定，个别转录本末端截断或顺序会有微差，按序列集合/BUSCO/定量指标比较即可。
- **支持范围边界**：面向短读长 RNA-seq；不支持长读长、DNA 基因组组装、Trinity 式 bowtie `--genome_guided`（用 `--ref` 代替）。
- **分阶段排查工具**：另有 4 个 `ohoutrans-kmer` / `ohoutrans-inchworm` / `ohoutrans-chrysalis` / `ohoutrans-butterfly` 阶段二进制（`cargo build --release` 全部编译），均支持 `--help` 与 `--version`（其中 `ohoutrans-butterfly` 看版本用 `--version`，`-V` 是其日志详细度参数）。
- **开发者**：测试运行 `cargo test --workspace`（改核心代码建议同时跑 `cargo test -p ohoutrans --release`）。详细设计与原始基准见 [`docs/guided-benchmark.md`](docs/guided-benchmark.md)（有参与跨物种）、[`docs/benchmarks.md`](docs/benchmarks.md)（性能基准）、[`docs/opt-log.md`](docs/opt-log.md)（优化实验日志）、[`docs/implementation-map.md`](docs/implementation-map.md)（实现对照）与 [`docs/setup.md`](docs/setup.md)（开发交叉验证环境，日常编译运行不需要）。
