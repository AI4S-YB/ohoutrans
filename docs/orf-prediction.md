# 内置 ORF 预测（TransDecoder_rs 轻量版）

ohoutrans 默认内置一个纯 Rust 的转录本 ORF 预测阶段（`--orf` 默认开启），不依赖 Perl / TransDecoder / 外部工具。每次主流程完成并写出 `<out>.ohoutrans.fasta` 与 `<out>.ohoutrans.fasta.gene_trans_map` 后，自动生成以下文件（同目录同前缀 `<stem>`，其中 `<stem>` 为 `<out>.ohoutrans`）：

| 文件 | 内容 |
|---|---|
| `<stem>.longest.fa` | 每基因最长转录本（按 `gene_trans_map` 的 `gene_id` 分组；等长按 transcript 名升序） |
| `<stem>.orf.pep.fa` | 最长转录本的最长 ORF 翻译蛋白（不含末端 `*`；header 为 transcript 名） |
| `<stem>.orf.cds.fa` | 对应 CDS 核酸（与蛋白同阅读方向；complete ORF 含末端 stop 密码子） |
| `<stem>.orf.gff3` | 在转录本序列坐标系上的 `gene`/`mRNA`/`exon`/`CDS`（`seqid = transcript 名`，1-based；partial CDS 标 `5_prime_partial=true` / `3_prime_partial=true`） |
| `<stem>.orf.tsv` | 每基因一行审计表：`gene_id, transcript_id, transcript_len, orf_status, orf_type, strand, orf_start, orf_end, protein_len, start_codon, stop_codon` |

## 参数

- `--no-orf`：关闭内置 ORF 预测（不写上述文件；其余输出不变）
- `--orf-min-aa <N>`：最短 ORF 长度阈值（默认 `100`，`>=1`；**与 TransDecoder `LongOrfs -m` 同口径**：按 ORF 坐标长度/3 计，complete ORF 的末端 stop 密码子计入 1 个密码子，因此 99 aa 的 complete 蛋白可通过 `-m 100`）
- `--orf-complete-only`：只保留完整 `ATG..stop` ORF；默认允许 partial/internal stop-to-stop ORF（与 `TransDecoder.LongOrfs` 默认行为一致）

## ORF 规则（对齐 TransDecoder LongOrfs）

- 正反两条链 6 个阅读框；
- `starts`：所有 `ATG`，默认还包含转录本 5' 端 3 个框位（未被起始 stop 占用时）；
- `stops`：所有同框 stop，默认还包含 3' 端 partial 哨兵（序列末端 3 个框位）；
- 按 TD `Longest_orf.pm` 的 `last_delete_pos` 逻辑为每个 start 配对下一个同框 stop，按 `int((abs(start-stop)+1)/3)` 与 `--orf-min-aa` 过滤；
- 每个转录本选蛋白最长 ORF；并列按 `complete > start_ok > stop_ok > 正链 > 起点小` 确定性排序；
- ORF 类型：`complete`（ATG..stop）、`5prime_partial`（缺起始）、`3prime_partial`（缺终止）、`internal`（两端都缺）。

注意：该阶段只做 **LongOrfs 等价的最长 ORF 预测**，不做 TransDecoder.Predict 的 Pfam 域筛选/保留规则；因此 GFF/TSV 的 partial 标记与 `--orf-complete-only` 可用于按需过滤。

## 验证（own-ref + ohoutrans，brap / chir）

与 Perl TransDecoder 5.7.1 `LongOrfs -m 100` + 每基因取最长 ORF 对比：

| 输入 | 物种 | Rust ORF 蛋白数 | Perl TD per-gene 蛋白数 | 序列一致数 | Rust 耗时 | BUSCO (Rust) | BUSCO (Perl TD) |
|---|---|---:|---:|---:|---:|---|---|
| 原始最长转录本 | brap | 30,860 | 30,860 | 30,848 / 30,860（99.96%） | 0.55 s | 80.2% | 80.2% |
| 原始最长转录本 | chir | 18,468 | 18,468 | 18,463 / 18,468（99.97%） | 0.41 s | 60.0% | 60.0% |
| polish 后转录本 | brap | 31,053 | 31,053 | 31,041 / 31,053（99.96%） | 0.58 s | 91.8% | 91.8% |
| polish 后转录本 | chir | 18,788 | 18,788 | 18,784 / 18,788（99.98%） | 0.38 s | 88.8% | 88.8% |

- 不一致序列均为**等长 ORF 并列 tie** 的确定性选择差异（不同阅读框/起点），非翻译表或长度规则错误。
- 性能：brap 46MB/34,671 转录本 Rust 约 **0.5s、峰值 RSS ~93MB**；Perl `TransDecoder.LongOrfs` 同输入约 **55s**（~100×），且无需 Perl 环境。
- `embryophyta_odb10` 蛋白 BUSCO；polish 后结果与 `docs/transcript-polish.md` 中的 TD 结果完全对齐。

## 与最佳蛋白注释流程的关系

内置 ORF 直接在 ohoutrans 输出上运行，因此 raw 转录本水平是 brap 80.2% / chir 60.0%（与 Perl TD 原始基线一致）。如果要做**高质量蛋白编码注释**，仍建议使用下游 polish + 注释流程（`scripts/polish_transcripts.py` → ANNEVO → `scripts/rescue_cds.py`；brap 92.6% / chir 89.6%，见 `docs/transcript-polish.md`）；内置 ORF 提供了零额外依赖的快速默认结果，可直接用于快速查看每基因最长转录本及其最长 ORF/蛋白/CDS/GFF。
