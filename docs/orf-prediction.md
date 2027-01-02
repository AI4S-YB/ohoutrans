# 内置纯 Rust ORF 预测（默认跨 isoform 选最优编码转录本 + 参考蛋白 polish）

ohoutrans 原生内置完整纯 Rust 转录本 ORF 预测阶段（`--orf` 默认开启），不依赖 Perl / TransDecoder / 外部预测器；完整实现 6 框 ORF 枚举、跨 isoform 编码代表选优与 `--ref` 参考蛋白 polish。每次主流程完成并写出 `<out>.ohoutrans.fasta` 与 `<out>.ohoutrans.fasta.gene_trans_map` 后，自动生成以下文件（同目录同前缀 `<stem>`，其中 `<stem>` 为 `<out>.ohoutrans`）：

| 文件 | 内容 |
|---|---|
| `<stem>.longest.fa` | 每基因**最长转录本**（按 `gene_trans_map` 的 `gene_id` 分组；等长按 transcript 名升序） |
| `<stem>.orf.transcripts.fa` | 每基因选中的**编码代表转录本**（默认从全部 isoform 中选最长 ORF 的转录本；无满足阈值 ORF 时回退最长转录本；`--ref` 模式下若启用参考蛋白 polish 则为 polish 后序列） |
| `<stem>.orf.pep.fa` | 编码代表转录本的最长 ORF 翻译蛋白（不含末端 `*`；header 为 transcript 名） |
| `<stem>.orf.cds.fa` | 对应 CDS 核酸（与蛋白同阅读方向；complete ORF 含末端 stop 密码子） |
| `<stem>.orf.gff3` | 在转录本序列坐标系上的 `gene`/`mRNA`/`exon`/`CDS`（`seqid = 编码代表 transcript 名`，1-based；partial CDS 标 `5_prime_partial=true` / `3_prime_partial=true`） |
| `<stem>.orf.tsv` | 每基因一行审计表：`gene_id, transcript_id, transcript_len, n_isoforms, selected_is_longest, polished, polish_edits, orf_status, orf_type, strand, orf_start, orf_end, protein_len, start_codon, stop_codon` |

## 参数

- `--no-orf`：关闭内置 ORF 预测（不写上述文件；其余输出不变）
- `--orf-min-aa <N>`：最短 ORF 长度阈值（默认 `100`，`>=1`；**与 TransDecoder `LongOrfs -m` 同口径**：按 ORF 坐标长度/3 计，complete ORF 的末端 stop 密码子计入 1 个密码子，因此 99 aa 的 complete 蛋白可通过 `-m 100`）
- `--orf-complete-only`：只保留完整 `ATG..stop` ORF；默认允许 partial/internal stop-to-stop ORF（与 `TransDecoder.LongOrfs` 默认行为一致）
- `--orf-longest-transcript`：回退为严格“每基因最长转录本 → 其最长 ORF”（不跨 isoform 选优）
- `--orf-polish` / `--no-orf-polish`：`--ref` 模式下是否对编码代表转录本做参考蛋白 miniprot polish（默认开；需参考蛋白且 PATH/`--miniprot-bin` 可用 miniprot）；de novo 无参考蛋白自动跳过

## 默认选择规则

1. 按 `gene_trans_map` 分基因（缺失时按 transcript 自身为基因）；
2. 对每个基因的**全部转录本 isoform**运行同一 TransDecoder LongOrfs 规则求最长 ORF；
3. 选择**蛋白最长**的 ORF 所在转录本作为该基因编码代表（并列依次按 `complete > start_ok > has_stop > 正链 > transcript 名` 确定性排序）；若该基因所有 isoform 均无达到 `--orf-min-aa` 的 ORF，则回退取最长转录本并在 TSV 标 `no_orf`；
4. `*.longest.fa` 仍独立输出真正的每基因最长转录本；`*.orf.transcripts.fa` 输出被选中的编码代表转录本，GFF/TSV 与其编号一致。

ORF 枚举本身对齐 TransDecoder `Longest_orf.pm`：正反两条链 6 个阅读框；`starts` = 所有 `ATG`（默认加转录本 5' 端 3 个框位）；`stops` = 全部同框 stop（默认加 3' 端 partial 哨兵）；按 TD `last_delete_pos` 逻辑为每个 start 配对下一个同框 stop，按 `int((abs(start-stop)+1)/3)` 与 `--orf-min-aa` 过滤；每个转录本取蛋白最长 ORF。

### `--ref` 参考蛋白 polish（默认开）

当 `--ref` 模式运行且 miniprot 可用时，默认对选出的编码代表转录本再做一轮纯 Rust 实现的参考蛋白 polish（与 `scripts/polish_transcripts.py` 同一规则）：

- 以参考 `RefCatalog` 的 `ref_protein` 为 query 运行 `miniprot --trans`；解析 PAF `cs:Z`；
- `F` 移码（`-` 1/2 nt）删除、`G` 移码（`*` 1/2 nt + AA）按 AA 补密码子、`~` 滞留内含子（≥20 bp）剪除；3nt 错配/框内差异不改；无法补成密码子的 G token 保守跳过；
- 对修复后的序列重新运行 ORF 查找；`orf.transcripts.fa`/`orf.pep.fa`/`orf.cds.fa`/`orf.gff3` 坐标与序列均对应该修复后序列；`longest.fa` 仍保留未 polish 的最长转录本；`orf.tsv` 记录 `polished` / `polish_edits`；
- 若 miniprot 运行失败则打印 WARNING 并回退到未 polish 的 ORF 输出，不中断主流程。

注意：该阶段只做 **LongOrfs 等价的最长 ORF 预测**，不做 TransDecoder.Predict 的 Pfam 域筛选/保留规则；GFF/TSV 的 partial 标记与 `--orf-complete-only` 可用于按需过滤。

## 验证（own-ref + ohoutrans，`embryophyta_odb10` 蛋白 BUSCO）

### 1) ORF 规则与 Perl TransDecoder 等价性（`--orf-longest-transcript`）

与 Perl TransDecoder 5.7.1 `LongOrfs -m 100` + 每基因取最长 ORF 对比：

| 输入 | 物种 | Rust ORF 蛋白数 | Perl TD per-gene 蛋白数 | 序列一致数 | Rust 耗时 | BUSCO (Rust) | BUSCO (Perl TD) |
|---|---|---:|---:|---:|---:|---|---|
| 原始最长转录本 | brap | 30,860 | 30,860 | 30,848 / 30,860（99.96%） | 0.55 s | 80.2% | 80.2% |
| 原始最长转录本 | chir | 18,468 | 18,468 | 18,463 / 18,468（99.97%） | 0.41 s | 60.0% | 60.0% |
| polish 后转录本 | brap | 31,053 | 31,053 | 31,041 / 31,053（99.96%） | 0.58 s | 91.8% | 91.8% |
| polish 后转录本 | chir | 18,788 | 18,788 | 18,784 / 18,788（99.98%） | 0.38 s | 88.8% | 88.8% |

- 不一致序列均为**等长 ORF 并列 tie** 的确定性选择差异。
- 性能：brap 46MB/34,671 转录本 Rust 约 **0.5s、峰值 RSS ~93MB**；Perl `TransDecoder.LongOrfs` 同输入约 **55s**（~100×），且无需 Perl 环境。

### 2) 默认跨 isoform 选优（运行在完整 ohoutrans fasta 上）

默认不再只看最长转录本，而是对每基因全部 isoform 选最长 ORF 的编码代表（raw、未 polish）：

| 物种 | Perl TD / 最长转录本 | **内置 ORF 默认（跨 isoform）** | Raw RefAnno 3-way 合并 | polish + ANNEVO + rescue 最佳 |
|---|---:|---:|---:|---:|
| brap | 80.2% | **91.9%** | 89.0% | 92.6% |
| chir | 60.0% | **89.6%** | 85.1% | 89.6% |

`--ref` 内置参考蛋白 polish 后（brap/chir own-ref；Rust 输出与 `scripts/polish_transcripts.py` Python 结果逐条序列/MD5 完全一致）：

| 物种 | 内置 ORF 默认（无 polish） | **内置 ORF 默认 + `--ref` polish** | 最佳外部流程（polish + ANNEVO + rescue） |
|---|---:|---:|---:|
| brap | 91.9% | **92.4%** | 92.6% |
| chir | 89.6% | **90.5%** | 89.6% |

polish 统计（brap/chir）：brap 修复 1,177 条编码代表转录本 / 1,298 edits（splice 446、F 463、G 389），chir 1,197 tx / 1,343 edits（splice 706、F 214、G 423）；brap 全流程（含 miniprot）约 14.3s、chir 约 8.6s（不含 polish 的纯 Rust ORF 约 2.4s/1.2s）。

### 3) `--ref` polish 后全 13 物种默认结果（当前内置默认）**

| 方法（ohoutrans） | own-ref mean C% | own-ref median | Atha-ref mean C% | Atha-ref median |
|---|---:|---:|---:|---:|
| **内置 ORF 默认（跨 isoform 选优 + `--ref` 参考蛋白 polish）** | **93.88**（89.8–97.1） | **94.0** | **92.04**（86.3–97.1） | **92.6** |
| 内置 ORF（未 polish，纯 Rust de novo 等价路径） | 93.22（88.8–96.0） | 93.7 | 90.62（84.9–96.0） | 90.9 |
| transcript BUSCO（每基因最长转录本基线） | 93.95 | 94.5 | 93.86 | 94.5 |
| RefAnno 3-way 合并（raw longest） | 90.32 | 91.1 | 89.72 | 90.0 |
| ANNEVO（raw longest） | 89.16 | 90.0 | 87.93 | 88.2 |
| Perl TransDecoder（raw longest） | 77.22 | 77.6 | 75.76 | 77.1 |

逐物种 polished C%（own-ref / Atha-ref）：aalp 94.8/92.8、aara 94.7/91.2、ahal 96.2/95.0、alyr 94.0/92.6、atha 97.1/97.1、boler 93.7/93.1、brap 92.4/90.5、bstr 96.0/93.5、chir 90.5/86.3、crub 95.0/92.6、esal 93.1/90.4、rsat 89.8/90.6、thass 93.2/90.8。

- brap 全 fasta 235,069 条 isoform / 34,671 基因约 **2.4s**（节点多线程运行）；chir 121,389 条 isoform / 21,167 基因约 **1.2s**。
- 候选筛选字段与 partial 标记均在 `orf.tsv` / GFF 中可审计；`selected_non-longest isoform` 数量在 stderr 汇总行输出。

**13 物种 own-ref（ohoutrans）平均蛋白 BUSCO = 93.22%（中位 93.7%，范围 88.8–96.0%）**，明显超过 raw RefAnno 3-way 合并（90.32%）、ANNEVO（89.16%）和 Perl TransDecoder（77.22%），接近 transcript BUSCO（93.95%）：

| 方法（own-ref ohoutrans） | mean C% | median C% |
|---|---:|---:|
| **内置 ORF 默认（跨 isoform 选优，raw full fasta）** | **93.22** | **93.7** |
| transcript BUSCO（每基因最长转录本基线） | 93.95 | 94.5 |
| RefAnno 3-way 合并（raw longest） | 90.32 | 91.1 |
| ANNEVO（raw longest） | 89.16 | 90.0 |
| Perl TransDecoder（raw longest，per-gene 最长 ORF） | 77.22 | 77.6 |

逐物种 C%：aalp 94.5 / aara 94.7 / ahal 94.7 / alyr 93.7 / atha 96.0 / boler 93.2 / brap 91.9 / bstr 95.4 / chir 89.6 / crub 94.5 / esal 92.2 / rsat 88.8 / thass 92.6。

**13 物种 Atha-ref（跨种参考）平均蛋白 BUSCO = 90.62%（中位 90.9%，范围 84.9–96.0%）**，同样超过 raw RefAnno 3-way 合并的 89.72%（ANNEVO 87.93%、Perl TD 75.76%、transcript BUSCO 93.86%）。

## 与外部预测器的关系

默认已经**不需要外置 Perl TransDecoder / ANNEVO / RefAnno 等预测器**：内置 ORF 阶段（含 `--ref` 参考蛋白 polish）直接产出每基因编码代表与蛋白/CDS/GFF。`scripts/polish_transcripts.py` / `scripts/rescue_cds.py` 仅作为可选进阶保留：用于已有外部 ANNEVO/RefAnno 流程的衔接或独立复核（`docs/transcript-polish.md`；对应外部流程 brap 92.6% / chir 89.6%，内置默认 brap 92.4% / chir 90.5%）。
