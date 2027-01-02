# ohoutrans

**[English](README_English.md)** | 中文

ohoutrans 是一个用 Rust 独立实现的短读长 RNA-seq **转录组组装器**，支持两种模式（**有参考时推荐优先用 `--ref` 有参模式**）：
- **参考引导有参（`--ref`，推荐模式）**：只要你有本种或同属近缘参考（参考基因组+GFF3/GTF，或近缘转录本/CDS FASTA），优先选它。不用 bowtie 比对基因组，而是用「锚点定位 + reads 招募 + 局部位点组装 + 未招募救援」产出**带参考基因归属**的多异构体转录本；本种/近缘参考下表达蛋白精确复现和 BUSCO 保守基因完整度都优于纯无参。唯一可选外部工具是 `miniprot`（Conda 环境已自带）；ORF/蛋白/CDS/GFF 预测已内置，无需安装 Perl TransDecoder、ANNEVO 等外置预测器。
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

> **为什么推荐**：有本种或同属近缘参考时，`--ref` 用默认参数就能拿到比纯无参更高的表达蛋白精确复现和更低的 BUSCO 缺失（完整 BUSCO 92.7%–94.0% vs 无参 86.1%），并直接给出参考 `gene_id` 归属、两列 `gene_trans_map` 和每基因 `full`/`partial`/`missing` 清单。推荐优先使用 `--no-regroup` 保留每个参考基因下的全部样本 isoform（下面命令已带，想去掉家族去冗余以外的差异可自行去掉）。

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
- **前端计数与 IRKE 内存优化**：`33 ≤ k ≤ 64` 时 k-mer 计数采用分片窄表直通（计数后不做全量大表合并，trusted 注入、剪枝与 IRKE 并发目录直接复用分片表，`TRM3` 断点格式不变），IRKE 线程（`--inchworm_cpu`）默认跟随 `--CPU`。全量实测样本默认多 k（`49,63`）、`--CPU 24` 下，计数 + 两轮 IRKE 的内核峰值 RSS（`VmHWM`）由 **37.40 GiB 降至 23.40 GiB（−37.4%）**，`TRM3` 计数多重集与旧版 100% 一致，详见 [`docs/benchmarks.md`](docs/benchmarks.md)。

### 3. 输出文件（位于 `--output` 的同级目录）

假设 `--output /data/sample`，结果写在 `/data/` 下、以 `sample.` 开头（`/data/sample/` 目录本身放运行侧文件，主要结果不在里面）：

| 文件 | 内容与用途 |
|---|---|
| `sample.ohoutrans.principal.fa` | **去冗余代表集（regroup 默认开启）**：每个家族挑一条代表（原始 reads 投票），默认只保留长度 **≥500 bp** 且票数 **≥10** 的代表。适合 BUSCO、基因集统计、功能注释 |
| `sample.ohoutrans.fasta` | **全量转录本集（不去冗余）**：保留所有 isoform 与候选。适合建库定量、可变剪接分析；有参模式下记录名为 `<gene_id>_i1`、`<gene_id>_i2`…… |
| `sample.ohoutrans.family_map` | 两列 TSV：`家族ID<TAB>转录本名`，`principal.fa` 序列名前缀即家族 ID |
| `sample.ohoutrans.fasta.gene_trans_map` | 两列 TSV：`基因ID<TAB>转录本名`，可直接供下游 `regroup` 等流程使用 |
| `sample.ohoutrans.longest.fa` | **每基因最长转录本**（内置 ORF 阶段默认产出；按 `gene_trans_map` 的 gene_id 分组、等长按 transcript 名升序） |
| `sample.ohoutrans.orf.transcripts.fa` | 每基因选中的**编码代表转录本**（默认从全部 isoform 中选最长 ORF 的转录本；无 ORF 时回退最长；`--ref` 下默认再做参考蛋白 miniprot polish；`--orf-longest-transcript` 回退严格最长） |
| `sample.ohoutrans.orf.pep.fa` | 编码代表转录本最长 ORF 的翻译蛋白（默认 `--orf` 开启；不含末端 `*`） |
| `sample.ohoutrans.orf.cds.fa` | 对应 CDS 核酸（与蛋白同向；complete ORF 含末端 stop 密码子） |
| `sample.ohoutrans.orf.gff3` | 转录本坐标上的 `gene`/`mRNA`/`exon`/`CDS`（partial CDS 标 `5_prime_partial`/`3_prime_partial`） |
| `sample.ohoutrans.orf.tsv` | 每基因一行 ORF 审计表（长度/isoform 数/是否最长/polished/polish_edits/类型/链/坐标/protein_len/start&stop） |

- 加 `--no-regroup`：只产出 `.ohoutrans.fasta` 与 `.ohoutrans.fasta.gene_trans_map` 两个文件。
- **有参模式额外侧车文件**（都以 `sample.ohoutrans.` 为前缀）：
  - `gene_manifest.tsv`：每个参考基因的覆盖清单（10 列 TSV）。关键看 `status`：**`full`** = 位点外显子覆盖 ≥90%；**`partial`** = 有覆盖但未达 `full`；**`missing`** = 无归属转录本且参考覆盖为 0。其余列给出转录本数、参考外显子长度、覆盖比例、一致度、定位来源和招募/片段支持数。
  - `placements.tsv`：contig 片段定位到哪个基因、链向、坐标区间与定位通道来源。
  - `novel.fa`：未定位到参考基因且长度 ≥ `--min_contig_length` 的 de novo contig（`novg000001`……），**侧车始终全量保留**。并入主 fasta 由 `--contig-novel`（默认 `on`）控制：默认把长度 ≥ `--novel-min-len`（600 bp）且与已归属参考转录本的 21-mer 重叠 < `--novel-max-main-overlap`（默认 0.3）的 novel 以同号 `novg*` 并入主 fasta 和 `gene_trans_map`（序列 100% 样本原文）；`off`/`--no-contig-novel` 只写侧车，`auto` 为旧的 >4% 分歧自适应规则。

### 4. BUSCO 完整性对比（每基因最长转录本）

全部按同一规则取每个基因最长的一条转录本（`ohoutrans` 按 `gene_trans_map` 的 `gene_id` 分组；StringTie 按其 GTF `gene_id` 分组），用 **BUSCO 6.1.0 `-m transcriptome`**（默认 Metaeuk + HMMER）、离线 **`embryophyta_odb10`**（`n=1,614`）评估。有参各臂均为默认 `--guided-engine bin`、默认 `auto` 招募、默认开启救援、默认 `--contig-bridge auto` 与默认 `--contig-novel on`（四档最长集均包含各自过滤后并入的 novel 基因）：

| 组装来源（同一目标样本） | 最长转录本数 | N50 (bp) | C（完整） | S（单拷贝） | D（重复） | F（片段） | M（缺失） |
|---|---:|---:|---:|---:|---:|---:|---:|
| 无参 de novo（经典默认多 k） | 62,394 | 1,580 | 86.1% | 84.1% | 2.0% | 7.6% | 6.3% |
| **有参·本种参考（`--ref`）** | 25,498 | 1,887 | **93.2%** | 91.3% | 1.9% | 3.7% | 3.1% |
| **有参·近缘种参考 A（`--ref`）** | 24,710 | 1,876 | **94.0%** | 91.8% | 2.2% | 3.5% | 2.5% |
| **有参·近缘种参考 B（`--ref`）** | 23,706 | 1,877 | **92.7%** | 90.6% | 2.0% | 4.2% | 3.2% |
| 有参·跨属外类群参考 C（`--ref`） | 23,382 | 1,989 | **89.5%** | 86.1% | 3.4% | 3.9% | 6.6% |
| HISAT2+StringTie（本种基因组比对组装，对照） | 22,792 | 2,103 | 95.4% | 93.1% | 2.3% | 3.2% | 1.4% |
| 本种 EviAnn 官方注释（参照上界） | 35,658 | 1,914 | 95.5% | 93.1% | 2.4% | 1.9% | 2.6% |

读表要点：
- **四档 `--ref` BUSCO `C` 全部高于无参（86.1%）**：本种与同属近缘 `C` 达 **92.7%–94.0%**，缺失 `M` 从无参 101 个降到 **41–51 个**（少漏 50–60 个核心保守基因），`D` 保持 1.9%–2.2% 低位；跨属 `C` 达 **89.5%**，`M` 106 个。本种/近缘提升主要来自 `--contig-novel on` 默认开启的干净 novel 并入：参考 GFF 自身漏注释了一部分保守基因的基因模型（CDS/蛋白缺失），这些基因完整的样本转录本在未定位 contig 里，默认并入「长度 ≥600 bp 且与已归属参考转录本 k-mer 重叠 <0.3」的 novel 后，本种/近缘 `C` 分别多拿 **+17 / +20 / +32** 个完整基因（`D` 仅各 +1 个，`iprec` 仅微降 0.34–0.37pp），蛋白与 BAM `id95` 还微升 0.01–0.61pp。
- **跨属远缘参考 `--ref` 与无参互有胜负、互补更强**：跨属在 Stage 3c 宽松定位与 novel 并入下 `C` 为 **89.5%**（`S` 86.1% 与无参持平、`F` 3.9% 远低于无参 7.6%；`D` 3.4% 与 `M` 6.6% 略高于无参的 2.0% / 6.3%），蛋白 `id95` 达 **77.14%**、BAM 支撑 **89.45%**（本轮重叠过滤下跨属 `C/D/F/M` 整数与上版逐字不变）。
- **互补性与结构口径**：无参与本种有参完整 BUSCO 互补进一步增强（无参独有 50 个、本种有参独有 164 个，**并集 1,554 / 96.3%**）；跨属有参与无参同样互补（跨属独有完整 **154 个**、无参独有 **99 个**，**并集 1,544 / 95.7%**）。本种精确内含子链占比 **31.19%**（仍高于 StringTie 30.41%）。最长集因默认纳入过滤后的 novel 基因，条数增至 23.4k–25.5k、N50 为 1,876–1,989 bp（原始 contig 长度分布所致，属真实样本序列）。四档经 BUSCO JSON 与 `full_table.tsv` 双重核对，机制与消融取舍见 [`docs/guided-benchmark.md`](docs/guided-benchmark.md) 第十节。

### 5. 内置纯 Rust ORF 预测（默认开启）

外置 Perl TransDecoder LongOrfs/ANNEVO 等预测器已不再需要：ohoutrans 原生内置完整纯 Rust ORF 预测阶段（6 框 ORF 枚举 + 跨 isoform 选优 + `--ref` 参考蛋白 polish），默认每次运行都会写出 `<stem>.longest.fa`、`.orf.transcripts.fa`、`.orf.pep.fa`、`.orf.cds.fa`、`.orf.gff3`、`.orf.tsv`（无需 Perl/ANNEVO/外部依赖）：

- ORF 枚举口径与 TransDecoder LongOrfs 兼容（便于与既有流程对照）：正反链 6 框、默认允许 partial/internal stop-to-stop ORF、默认 `--orf-min-aa 100`（与 `-m` 同口径）；实际能力还包含跨 isoform 选优与 `--ref` 参考蛋白 polish；
- **默认跨 isoform 选优**：每基因对全部 isoform 求最长 ORF，选蛋白最长的转录本作为编码代表（`orf.transcripts.fa`）；`longest.fa` 仍单独保留真正最长转录本。`--orf-longest-transcript` 可回退严格“最长转录本→最长 ORF”；
- **`--ref` 参考蛋白 polish（默认开）**：用参考 `RefCatalog` 的 `ref_protein` 运行 `miniprot --trans`，Pure Rust 解析 `cs:Z` 修复 1–2bp 移码（F 删除 / G 补密码子）并剪除 ≥20bp 滞留短内含子，然后在修复后的转录本上重新求最长 ORF；`--no-orf-polish` 可关闭。Rust 输出与 Python polish 校验逐条一致；全 13 物种蛋白 BUSCO 达 **own-ref 均值 93.88%（中位 94.0%）/ Atha-ref 均值 92.04%（中位 92.6%）**（较未 polish 的 93.22%/90.62% 再升，优于 RefAnno 3-way 合并的 90.32%/89.72%、ANNEVO 的 89.16%/87.93% 与 Perl TD 的 77.22%/75.76%，own-ref 已接近 transcript BUSCO 93.95%；brap 92.4%、chir 90.5%）；
- 参数：`--no-orf` 关闭、`--orf-min-aa <N>` 调阈值、`--orf-complete-only` 只保留完整 ATG..stop ORF、`--orf-longest-transcript` 回退严格最长模式、`--orf-polish` / `--no-orf-polish`（默认开）；
- 实测（embryophyta_odb10 蛋白 BUSCO）：默认跨 isoform 选优在未 polish 基础为 **13 物种 own-ref 平均 93.22% / Atha-ref 90.62%**；叠加 `--ref` 内置参考蛋白 polish 后达 **own-ref 93.88%（中位 94.0%，范围 89.8–97.1%）/ Atha-ref 92.04%（中位 92.6%，范围 86.3–97.1%）**，两套参考均超过 raw RefAnno 3-way 合并（90.32%/89.72%）、ANNEVO（89.16%/87.93%）和 Perl TransDecoder（77.22%/75.76%），own-ref 接近 transcript BUSCO 93.95%；其中 brap **92.4%**、chir **90.5%**；规则等价性上，与 Perl TD per-gene 最长 ORF 蛋白序列 99.96%+ 一致（`--orf-longest-transcript`；仅等长 tie 差异），BUSCO 在 raw longest 80.2/60.0、polish 后 91.8/88.8 与 Perl TD 完全一致；
- 注意：这是 LongOrfs 等价的最长 ORF 预测（不做 Pfam 域筛选）；GFF/TSV 会标注 partial。详细规则、验证与产物见 [`docs/orf-prediction.md`](docs/orf-prediction.md)。

### 6. 可选进阶：外部 ANNEVO/RefAnno 集成与独立复核（默认不需要）

默认运行已由第 5 节内置 ORF 阶段直接产出每基因最长转录本、编码代表转录本及其蛋白/CDS/GFF（含 `--ref` 参考蛋白 polish），**无需外置 TransDecoder/ANNEVO/RefAnno 等预测器**。本节脚本仅用于可选场景：

- `scripts/polish_transcripts.py`：独立复核/重跑内置 `--ref` polish 的同一套规则（参考蛋白 miniprot `cs` 修复 1–2bp 移码 + 默认剪除 ≥20bp 滞留短内含子；`--no-remove-introns` 关闭）；
- `scripts/rescue_cds.py`：若你已有外部 ANNEVO GFF，可对其做 CDS 边界救援（默认允许 partial ORF，GFF 标 `5_prime_partial` / `3_prime_partial`；`--no-allow-partial` 只保留完整 ATG..stop ORF），并输出 per-mRNA 审计表；
- 对应可选外部流程验证（仅作参考）：brap 蛋白 BUSCO 由 ANNEVO 原始 88.0% →（外置 polish + rescue）**92.6%**；chir 83.6% → **89.6%**；内置默认流程已达 92.4%/90.5%。命令、参数与产物见 [`docs/transcript-polish.md`](docs/transcript-polish.md)。

```bash
# 可选：仅外部 ANNEVO 流程需要时
python3 scripts/polish_transcripts.py --transcripts longest.fa --ref-proteins ref.faa \
  --miniprot miniprot --out-fasta polished.fa
# 在 polished.fa 上跑外部 ANNEVO 得到 predictions.gff / proteins.faa
python3 scripts/rescue_cds.py --fasta polished.fa --gff predictions.gff \
  --proteins proteins.faa --out-gff rescued.gff3 --out-proteins rescued.faa
```

注意：常规使用只需 `ohoutrans` 内置 `.orf.*` 产物；`miniprot`（0.18）是 `--ref` 内置 polish 与外部脚本的可选外部工具（PATH 找不到时内置 polish 自动回退跳过，不影响纯 ORF 输出）。G token 插入按参考蛋白 AA 选密码子补齐，远缘参考/正式发表前建议用 reads 复核编辑，并区分 partial CDS。

### 7. 断点续跑与必避的坑

- **断点续跑**：用**同一个 `--output`**（若指定过 `--scratch` 也用同一个）重跑同一命令，已完成的 `.ok` 阶段直接跳过。`.ok` **不核对参数是否改变**——换了输入或上游参数要换 `--output` 或先删掉旧断点/中间目录（有参切换 `--ref`/`--gff` 有防串保护；有参重算救援或局部组装会自动复用前置定位与 `bins/`）。
- **`--scratch` 尽量显式给大硬盘目录**：默认在 `${TMPDIR:-/tmp}` 下按输出路径哈希建目录。如果 `/tmp` 是 tmpfs（内存盘），几十 GB 中间文件直接吃内存导致 OOM；显式指定 `--scratch` 后程序不再做空间预检也不自动换目录。
- **`--max_memory` 不是硬内存上限**：只接受正整数加 `G`（如 `32G`，不支持 `1.5G`/`16000M`）。它只在归一化和 k-mer 计数前做预算下限检查并指导哈希表预分配，**不会阻止操作系统 OOM**。被 OOM 杀掉：先确认 scratch 不在 tmpfs，再降低 `--CPU`、保留默认归一化后重跑续跑。
- **不要传 Trinity / bowtie 专有参数**：`--no_bowtie`、`--no_salmon`、`--genome_guided`、`--JM` 等一律不认识并报错退出（退出码 1）。有参需求用 `--ref`。
- **改 k 值注意拼写**：单 k 用 `--KMER_SIZE`（不是 `-K`），单独给会自动切单 k 模式；它与 `--multi-k`、`--no-multi-k`、`--recursive` 互斥。
- **不要让两个任务并发用同一个 `--output`**：共用中间目录和 `.ok` 会互相踩踏。另外并行组装同分种子顺序不固定，两次运行结果不能用 `diff`/`cmp` 逐字节比，应按序列集合或指标比较。

---

## 三、若干推荐参数

**模式选择建议**：有参考（含跨属远缘参考）时 `--ref` 默认模式的 BUSCO 完整度四档均已高于纯无参（89.5%–94.0% vs 86.1%）且与无参高度互补（本种/跨属并集分别达 96.3% / 95.7%），本种/近缘优先 `--ref`；跨属远缘可将 `--ref` 与无参并用互补，追求更低重复 `D` 时无参仍是好对照。

原则：**默认值就是调好后的推荐起点**，下面的表只在你有特定需求时才需要改。全部参数（含高级调优项）以 `ohoutrans --help` 为准。

### 1. 通用与资源

| 场景 | 推荐写法 | 说明（默认值） |
|---|---|---|
| 多核加速 | `--CPU 16` | 默认 `2`；IRKE 线程默认跟随它（`--inchworm_cpu` 可单独调小）；分片直通计数已削弱计数阶段的线程-内存耦合，其他并行阶段内存仍可能随线程增加 |
| 内存预算 | `--max_memory 32G` | **必填**；按作业分到的真实内存留点余量填写，不建议虚高（上述全量实测样本 `--CPU 24` 计数+IRKE 峰值约 23.4 GiB，供估算参考） |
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
| 默认可直接拿蛋白/CDS/GFF | 无需额外参数（自动输出 `.orf.*`） | 内置纯 Rust ORF 预测：每基因最长转录本 + 编码代表转录本 + 最长 ORF 的 `.orf.pep.fa`/`.orf.cds.fa`/`.orf.gff3`/`.orf.tsv`；`--no-orf` 关闭；`--orf-min-aa`/`--orf-complete-only`/`--orf-longest-transcript`/`--no-orf-polish` 可调 |
| 跨物种 / 远缘参考 | 直接用默认 `auto`；特别远缘可试 `--contig-recruit on` | `auto` 在「非 DNA 通道单独定位 contig 占比 >4%」时自动开启样本 contig 中介投票招募（跨属分歧约 10% 会自动开，本种/近缘约 2% 自动关）。`--no-contig-recruit` 强制关（不能与 `--contig-recruit` 同传） |
| 远缘/跨物种参考下切片断缝桥接 | 保持默认 `--contig-bridge auto` | 默认 `auto`：与 `--contig-recruit auto` 同一个分歧判据（非 DNA 单独定位 contig 占比 >4% 自动开启，实测本种 ~1.9%、近缘 ~2.0–2.4%、跨属 ~9.6%）。开启后把定位完整样本 contig 追加进局部位点图（`--guided-engine bin`），修复切片切碎长 contig 丢内部 k-mer 的问题；关闭零额外开销，本种/近缘自动关闭保持原输出。可手动 `on`/`off` 或用 `--no-contig-bridge` 强制关 |
| 未招募救援 | 保持默认开启；想省约半分钟可关 `--no-unrec-rescue` | 未招募 reads 自 de novo + 严格/宽松双轨 miniprot 拆解与块回喂局部图。`--unrec-min-contig`（默认 `120`，≥60）控制进 miniprot 的 unitig 最短长度 |
| novel 并入主结果 | 保持默认 `--contig-novel on` | 默认 `on`：把长度 ≥ `--novel-min-len`（默认 `600`）且与已归属参考转录本 21-mer 重叠 < `--novel-max-main-overlap`（默认 `0.3`，设 `1` 关闭过滤）的 novel 以同号 `novg*` 并入主 fasta 与 `gene_trans_map`（侧车始终全量保留）；`off`/`--no-contig-novel` 只写侧车，`auto` 为旧 >4% 分歧规则。旧 `--guided-include-novel` 保持旧行为（未显式给过滤参数时长度 0、重叠 1 全量并入） |
| 限制每基因 isoform 数 | `--guided-max-isoforms 5` | 默认 `10`（≥1），按净外显子有效分排序优先保留干净 isoform |
| 局部组装灵敏度/内存 | `--guided-local-k 31`、`--guided-min-cov 2` | 局部位点 de Bruijn k（默认 `31`，15..=31）与最低 k-mer 计数（默认 `2`，≥1）；另有 `--guided-max-reads-per-locus`（默认 `2000000`）防爆 |
| 实验引擎 A/B：`graph` | 同 `--output`/`--scratch` 加 `--guided-engine graph` | 参考骨架进图 + 双证据解图 + 样本见证门控（默认仍是 `bin`）。`--guided-ref-weight`（默认 `1.0`，设 `0` 为纯样本对照）、`--guided-witness-cov`（默认 `2`）。两引擎前置 contig/定位/分箱共用，局组装缓存与 `.ok` 分开互不覆盖，切换引擎不用重跑前置 |
| miniprot 路径或关闭 | `--miniprot-bin /path/to/miniprot` 或 `--no-miniprot` | 默认 PATH 中的 `miniprot`；`--no-miniprot` 跳过 miniprot 定位通道与未招募救援。还有 `--miniprot-max-intron`（200000）、`--miniprot-min-contig`（300）、`--miniprot-keep-frac`（0.5） |
| 参考 DNA/蛋白锚点微调 | 一般用默认即可 | `--guided-seed-k`（21）、`--guided-min-anchors`（2）、`--guided-min-margin`（2.0）、`--guided-protein-k`（5，设 `0` 关蛋白锚点）等完整见 `--help` |

**有参模式兼容性约束**：不能与 `--recursive` 或非 `classic` 的 `--path-engine`（`rnaspades`/`gtasm`）同用（直接报错）；`--gap-close-spades`/`--graph-clean-rnaspades`/`--stitch` 在有参下忽略并警告。反过来，不带 `--ref` 时传 `--guided-*` 等参数只会警告并忽略，不影响经典 de novo。

---

## 四、能力的变化（版本迭代）

### 当前主线（main 分支，v0.9.0）

- **内置纯 Rust ORF 预测（默认开启）**：每次运行自动产出每基因最长转录本、编码代表转录本及最长 ORF 的蛋白/CDS/GFF/审计表（`.longest.fa` / `.orf.transcripts.fa` / `.orf.pep.fa` / `.orf.cds.fa` / `.orf.gff3` / `.orf.tsv`）；默认跨全部 isoform 选最长 ORF 编码代表（`--orf-longest-transcript` 回退严格最长），未 polish 基础 13 物种 own-ref **93.22%** / Atha **90.62%**，叠加 `--ref` 参考蛋白 polish 默认后 **own-ref 93.88%（中位 94.0%）/ Atha-ref 92.04%（中位 92.6%）**（均超过 raw RefAnno 3-way 合并 90.32%/89.72%、ANNEVO 89.16%/87.93%、Perl TransDecoder 77.22%/75.76%，own-ref 接近 transcript BUSCO 93.95%）；brap 92.4% / chir 90.5%，brap 235k isoform ~2.4s；`--ref` 模式默认再跑纯 Rust 参考蛋白 miniprot polish（F/G 移码修复 + ≥20bp 滞留内含子剪除，`--no-orf-polish` 关闭），brap 升至 92.4% / chir 90.5%（与 Python polish 验证逐条一致）；规则对齐 TransDecoder LongOrfs（`--orf-longest-transcript` 下蛋白序列 99.96%+ 一致、BUSCO 与 Perl TD 相同），详见 [`docs/orf-prediction.md`](docs/orf-prediction.md)。
- **可选进阶脚本：外部 ANNEVO/RefAnno 集成与独立复核（内置默认无需外置预测器）**：`scripts/polish_transcripts.py`（独立复核内置 polish 同规则）与 `scripts/rescue_cds.py`（外部 ANNEVO GFF 的 CDS 边界救援，默认允许并标注 partial ORF）；对应外部流程 brap 88.0% → **92.6%**、chir 83.6% → **89.6%**（vs 原始 ANNEVO），但常规使用直接用内置 `.orf.*` 产物即可（见 [`docs/transcript-polish.md`](docs/transcript-polish.md)）。
- **项目与产物更名**：二进制、crate 与默认产物后缀统一为 `ohoutrans`（如 `*.ohoutrans.fasta` / `*.ohoutrans.principal.fa`，旧版 `.Trinity.*` 后缀已替换）。**老脚本若写死 `.Trinity.*` 路径需同步改**（v0.7.0 及更早 tag 编译出的二进制仍是旧后缀）。
- **一键部署与 CLI 自检**：新增 `environment.yml` 与 `scripts/install_conda.sh`（含 `--cn-mirror`），所有发布二进制补齐 `--help` / `--version` 与参数报错校验。
- **新增非 Trinity 路线的参考引导有参模式（`--ref`）**：支持基因组+GFF3/GTF 与参考转录本/CDS FASTA；三通道 contig 定位（DNA 唯一锚点、纯 Rust 6 帧蛋白锚点、miniprot `cs` 块）、IRKE + unitig 局部多异构体组装，序列 100% 样本碱基；兼容两列 `gene_trans_map` 与默认 `regroup`，附 `gene_manifest.tsv`（`full`/`partial`/`missing`）等侧车，支持断点续跑与换参考防串。
- **位点解图双引擎与跨物种能力持续增强**：`--guided-engine bin` 持续优化，另提供参考骨架进图的 `graph` 引擎供 A/B（样本见证门控保证不输出纯参考未见证碱基）。随后加入净外显子有效分候选选优、样本 contig 中介投票招募 `auto`（跨属蛋白净提升）、未招募 reads 自 de novo + miniprot 救援，以及本轮的**局部图参考投影首尾外推 + 双轨未招募救援**（严格长路径 + 宽松 `cs` 外显子块回喂局部图，并修复跨物种未锚定头尾导致的相邻 unitig 误断边）。
  - 当前默认（已合并下条微泡清理）全新 `auto` 端到端实测：表达蛋白 `id95_cov90` 本种参考 **83.99%**、近缘种参考 A **81.42%**、跨属外类群参考 C **73.50%**；BAM 支撑蛋白 `id95` 分别达 **96.53% / 93.72% / 85.33%**；另对局部位点输出合并 **1–2 bp 移码微泡**并保留簇内连续阅读框最长者当代表，使四档参考最长集 BUSCO 完整度提升 **+2.7～+3.6pp**（novel 与峰值内存不变；精确参考内含子链占比小幅回落 1.3–1.8pp）；另新增 `--contig-bridge auto`（跨属分歧参考自动开启完整 contig 桥接进局部图，本种/近缘自动关闭零改动），跨属蛋白 `id95` 再升 6.15pp、BUSCO `C` 再升 2.6pp；随后再引入 **miniprot 3c 定位宽松次级输出**与**干净 novel 默认并入主结果（`--contig-novel on` 默认，`--novel-min-len` 默认 600、`--novel-max-main-overlap` 默认 0.3）**：四档默认表达蛋白 `id95` 达 **84.06% / 81.74% / 81.01% / 77.11%**（本种/近缘 A/近缘 B/跨属 C），BAM `id95` 达 **96.58% / 94.04% / 93.17% / 89.45%**，四档 BUSCO `C` 达 **93.2% / 94.0% / 92.7% / 89.5%**（全部高于无参 86.1%，`D` 较未开 novel 基线最多 +1 个）。详见 [`docs/guided-benchmark.md`](docs/guided-benchmark.md)。
- **Inchworm 默认满线程与前端计数/IRKE 峰值内存再降 37.4%**：`--inchworm_cpu` 默认从固定 6 线程改为跟随 `--CPU`（24 线程下 IRKE 实测提速约 2.14×，显式指定仍生效并封顶到 `--CPU`）；`33 ≤ k ≤ 64` 计数与 IRKE 改为分片窄表直通——512 个分片哈希表统计完不做全量合并、IRKE 并发目录以 `RwLock` 零拷贝包装同一组分片表（不再复制成 `DashMap`），并行组装循环只收集非空产物并在循环结束后立即释放约 4.1 GiB 种子键数组（非空产物顺序与旧实现逐条一致）。`k` 不在 `33..=64` 时仍走原宽表路径。全量实测样本默认多 k、`--CPU 24` 下计数+两轮 IRKE 的 `VmHWM` 峰值从 **37.40 GiB 降到 23.40 GiB**，`TRM3` 计数多重集 100% 相同，下游有参蛋白 `id95`、BAM `id95`、`R90`、BUSCO 均在并行 IRKE 正常波动内不变（详见 [`docs/benchmarks.md`](docs/benchmarks.md)）。
- **大规模数据稳定性与内存优化**：修复千万级 reads 归一化时逐条小分配导致的 VMA 耗尽（`vm.max_map_count`）崩溃——平铺缓冲后峰值 VMA 约 800–900（上限 65,530），**不需要 root 改内核参数**；reads/contig 存储、计数表与图缓冲全面改为连续内存布局，峰值 RSS 与耗时显著下降（早期同规模测试峰值 RSS 从 ~83 GB 降至 ~21 GB 量级，具体取决于数据与线程数）。

### 已发布 tag 一览（时间倒序）

| 版本 | 日期 | 核心能力变化 |
|---|---|---|
| `v0.9.0` | 2027-01-02 | **内置纯 Rust ORF 预测 + 参考蛋白 polish + 可选下游修复脚本**：每次运行默认产出每基因最长转录本、编码代表转录本及最长 ORF 的蛋白/CDS/GFF/审计表（`.longest.fa` / `.orf.transcripts.fa` / `.orf.pep.fa` / `.orf.cds.fa` / `.orf.gff3` / `.orf.tsv`）；默认跨全部 isoform 选最长 ORF 编码代表（`--orf-longest-transcript` 回退严格最长）；`--ref` 模式默认附加纯 Rust 参考蛋白 miniprot polish（F/G 移码修复 + ≥20bp 滞留内含子剪除，`--no-orf-polish` 关闭）。13 物种蛋白 BUSCO（embryophyta_odb10）：own-ref 均值 **93.88%**（中位 94.0）、Atha-ref 均值 **92.04%**（中位 92.6），超过 raw RefAnno 3-way 合并（90.32%/89.72%）、ANNEVO（89.16%/87.93%）和 Perl TransDecoder（77.22%/75.76%），own-ref 接近 transcript BUSCO 93.95%；brap 92.4% / chir 90.5%；brap 235k isoform 纯 ORF ~2.4s、含 polish ~14s。默认已无需外置 TransDecoder/ANNEVO；另附可选进阶 `scripts/polish_transcripts.py`/`scripts/rescue_cds.py` 供外部 ANNEVO/RefAnno 流程集成与复核，详见 `docs/orf-prediction.md` 与 `docs/transcript-polish.md`。 |
| `v0.8.1` | 2026-12-31 | **线程上限修复**：`--ref` 有参模式的参考锚点索引（`LocusIndex`）与蛋白锚点索引（`ProteinIndex`）构建纳入 `--CPU` 局部 rayon 池（`pool.install`），避免触发 rayon 默认全局池按物理核数（如 128）初始化 worker 并常驻到进程退出、导致进程线程数远超 `--CPU`；默认输出序列与结果保持不变。 |
| `v0.8.0` | 2026-12-29 | **更名 `ohoutrans` 并新增参考引导有参模式 `--ref`（推荐）**：三通道定位 + reads 招募 + 局部位点组装 + 未招募救援 + 干净 novel 默认并入，四档参考 BUSCO `C` 达 **89.5%–94.0%**（本种/近缘 92.7%–94.0%，跨属 89.5%），全部高于纯无参 86.1%，附 `gene_manifest.tsv` / `gene_trans_map` 与可选 `graph` 引擎；产物后缀改为 `.ohoutrans.*`，提供 Conda 一键部署。**性能与内存**：`--inchworm_cpu` 默认跟随 `--CPU`（24 线程 IRKE 提速约 2.14×），`33..=64` 分片窄表直通计数与零拷贝 IRKE 目录使前端计数+两轮 IRKE 峰值 RSS 从 **37.40 GiB 降至 23.40 GiB（−37.4%）**。 |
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
