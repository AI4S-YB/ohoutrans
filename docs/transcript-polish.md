# 下游注释后处理：转录本 polish + CDS 边界救援（推荐默认）

**默认不需要**：`ohoutrans` 已内置纯 Rust ORF 预测（含 `--ref` 参考蛋白 miniprot polish），默认直接输出每基因最长转录本、编码代表转录本及最长 ORF 的蛋白/CDS/GFF/审计表。本页脚本仅用于**可选进阶场景**（已有外部 ANNEVO/RefAnno 流程要衔接，或单独复核内置 polish 逻辑；脚本位于 `scripts/`）：

> 内置 ORF 默认已覆盖最长转录本/编码代表转录本 + 最长 ORF 的蛋白/CDS/GFF，且 `--ref` 默认包含参考蛋白 miniprot polish，无需外置 TransDecoder/ANNEVO；详见 [`docs/orf-prediction.md`](orf-prediction.md)。

- `scripts/polish_transcripts.py`：基于参考蛋白 `miniprot --trans` 比对，在**转录本核苷酸序列层**修复 1–2 bp 移码，并默认剪除短滞留内含子；
- `scripts/rescue_cds.py`：对 ANNEVO 在（polish 后）转录本上输出的 GFF 做 CDS/ORF 边界救援，默认允许 partial ORF 并显式标注。

> 这是可审计的后处理流程：不改动 `ohoutrans` 原始输出；所有编辑写入 edits TSV，救援写入 per-mRNA table TSV，原始 ANNEVO 预测另行保留。

## 推荐流程

前提：Python ≥3.9、`miniprot`（建议 0.18），以及参考蛋白（本种或近缘种的蛋白 FASTA）。流程先按 `gene_trans_map` 取每基因最长转录本（与 BUSCO/注释评测一致），也可直接对整个 fasta 运行 polish。

```bash
# 0) 假设已经把 ohoutrans 输出按 gene_trans_map 取每基因最长转录本为 longest.fa

# 1) 转录本核苷酸修复（默认：1–2bp 移码修复 + 剪除滞留短内含子 ≥20bp）
python3 scripts/polish_transcripts.py \
  --transcripts longest.fa \
  --ref-proteins ref_proteins.faa \
  --miniprot /path/to/miniprot --threads 8 \
  --out-fasta polished.fa
# 产物：polished.fa、polished.fa.edits.tsv、polished.fa.stats.json
# 关闭内含子剪除：--no-remove-introns（仅修 F/G 移码，保守但收益小很多）
# 调整滞留内含子最短长度：--min-intron-len 20（默认 20 bp）

# 2) 在 polished.fa 上运行 ANNEVO（本仓库不捆绑 ANNEVO；按你现有环境执行）
#    产出 predictions.gff / proteins.faa（示例文件名）

# 3) ANNEVO 预测的 CDS/ORF 边界救援（默认允许 partial ORF，并标记 partial）
python3 scripts/rescue_cds.py \
  --fasta polished.fa \
  --gff predictions.gff \
  --proteins proteins.faa \
  --out-gff rescued.gff3 \
  --out-proteins rescued.faa
# 产物：rescued.gff3、rescued.faa、rescued.faa.table.tsv、rescued.faa.stats.json
# 只要完整 ATG..stop ORF：--no-allow-partial（收益较小，约 +0.2~0.3pp）
# 审阅位点：rescued.faa.table.tsv 记录每条 mRNA 的 status/old_len/new_len/overlap_frac/start_ok/has_stop

# 4) 下游用 rescued.faa 做蛋白 BUSCO / 功能注释 / 比对
```

## 脚本默认行为（定义清楚）

`polish_transcripts.py` 默认：

- 运行 `miniprot --trans <transcripts> <ref_proteins>`，每个转录本取最高 `AS` 比对（含正负链）；
- `F` 移码（cs 中 `-` 长度 1/2）：删除转录本多出的 1–2 bp；
- `G` 移码（cs 中 `*<1-2 nt><AA>`）：按对齐氨基酸补 1–2 bp 成有效密码子；
- `~` 滞留短内含子（长度 ≥ `--min-intron-len`，默认 20bp）：删除该内含子区间；`--no-remove-introns` 可关闭；
- cs 中 3nt 错配 `*<3nt><AA>`、`+<AA>`、`-<3n nt>` 框内删除**不改**（避免把真实 SNP/框内差异改回参考）；
- 无法可靠补成对应 AA 密码子的 G token、含 `--no-remove-introns` 时含 `~` 的比对：整条保守跳过。

`rescue_cds.py` 默认（`--allow-partial` 开启）：

- 在每条 ANNEVO mRNA 的同一转录本、同一链上寻找 stop-to-stop maximal ORF，允许 5'/3' 端不完整（partial）；
- 候选必须覆盖当前 CDS 碱基 ≥ `--min-overlap-frac`（默认 0.8）且蛋白更长才替换；
- 被救援 CDS 写成连续单外显子；若候选缺起始密码子加 `5_prime_partial=true`，缺终止密码子加 `3_prime_partial=true`；
- `--no-allow-partial`：只接受完整 ATG..stop ORF；`--min-partial-aa 20` 控制 partial 候选最短长度；
- 原始未救援 mRNA 保持原 exon/CDS/phase。

## 验证记录（own-ref + ohoutrans，brap / chir，`embryophyta_odb10` 蛋白 BUSCO）

| 步骤 | brap C% | chir C% |
|---|---:|---:|
| ohoutrans 默认转录本（transcript BUSCO） | 92.0 | 90.3 |
| ANNEVO 原始转录本 | 88.0 | 83.6 |
| ANNEVO + 仅移码修复 | 90.2 | 84.6 |
| ANNEVO + 移码&滞留内含子修复 | 90.9 | 87.5 |
| ANNEVO + 严格完整 ORF 救援 | 91.2 | 87.7 |
| **ANNEVO + partial ORF 救援（默认）** | **92.6** | **89.6** |
| TransDecoder LongOrfs（修复后转录本，per-gene） | 91.8 | 88.8 |
| RefAnno 2-way（救援 GFF + TD） | 92.4 | 89.6 |
| RefAnno 3-way（救援 GFF + Tiberius + TD） | 91.9 | 89.5 |
| miniprot 翻译上界（参考蛋白翻译，非可比默认输出） | 92.1 | 90.6 |
| 内置 ORF 默认（跨 isoform 选优，未 polish；详见 `orf-prediction.md`） | 91.9 | 89.6 |
| 内置 ORF 默认 + `--ref` 参考蛋白 polish | 92.4 | 90.5 |

要点：

- 只在转录本上修 1–2bp 移码收益有限（+1.0~2.2pp）；**滞留短内含子剪除 + partial ORF 边界救援**是主要收益来源；
- RefAnno 合并没有超过直接救援后的 ANNEVO（本设置下）；建议默认使用 `polished.fa → ANNEVO → rescue_cds.py` 的结果；
- `--allow-partial` 会显著增加 5'-partial 蛋白（brap 38,336 条救援 mRNA 中约 37,431 条带 `5_prime_partial`，对应转录本本身 5' 截短/起始位点不确定）；这些蛋白用于 BUSCO/同源搜索可提升召回，但**正式发布完整 CDS 注释时应按 GFF 的 partial 标记区分处理**；
- G 插入碱基是按参考蛋白 AA 选择密码子补齐的（非 reads 直接证明），内含子剪除也是参考引导；正式交付前建议对关键编辑用 reads 复核，跨种远缘参考（如 Atha-ref）需单独评估阈值。

## 参考与依据

- `miniprot` cs 语义与实现见 miniprot 0.18：`=`, `*`, `+`, `-`, `~`；
- 本流程在 brap/chir own-ref + ohoutrans 上验证；完整对比与剩余问题见 `README` 及内部报告（brap 剩余主要受 ANNEVO 自身截断/形态限制，chir 距离 transcript 上限约 0.7pp）。
