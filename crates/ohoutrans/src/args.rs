//! 原版 `Trinity` 主程序参数面移植（GetOptions L660-760 主线子集 +
//! 校验 L1088-1130 / L969-985 镜像）。参数名与原版逐一同名;
//! 未知参数经 [`Cli::finish`] 报 "do not understand option"。

use std::path::PathBuf;

use ohoutrans_common::cli::{Cli, CliError};

/// `--seqType fq|fa`（原版还有 cfa/cfq——主线不支持，prep_seqs 直接 confess）。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeqType {
    Fq,
    Fa,
}

/// `--path-engine classic|gtasm|rnaspades`（**Rust 版扩展**, 原版无）。
///
/// - `classic`（默认）: butterfly allProbPaths 全链, 行为与现状逐字节一致;
/// - `gtasm`: GT 边打分（GTW1 权重, `--gt-weights`）× GTasm 式解码 × 原始
///   reads 边支持（python 原型 gt_decode2.py C 变体的产品化, 详见
///   ohoutrans-butterfly `gtmodel`/`gtdecode` 模块）; 只在 k=25 图上验证过——
///   未显式 `--multi-k` 时强制单 k（[`resolve_multi_k`] 特例）;
/// - `rnaspades`: rnaSPAdes PathExtend MultiExtender 核心规则复刻（覆盖
///   一致性贪心延伸 + 简单 bulge 双 isoform 分叉 + 其余歧义停止 +
///   path_cleaning 110bp/cov≥2, 详见 ohoutrans-butterfly `rnaspades` 模块）。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PathEngine {
    Classic,
    Gtasm,
    RnaSpades,
}

/// 有参位点内解图引擎（`--guided-engine bin|graph`，仅 `--ref` 下生效）。
///
/// - `Bin`（当前默认）：原始 reads 分箱 → 位点内 IRKE contigs → 干净 unitig 流分解（参考主要做前置分箱）；
/// - `Graph`：参考外显子/junction 骨架 k-mer 直接进局部位点图（作 `hint` 骨架节点并给注释外显子邻接加分），
///   双证据加权 best-first 解图 + 样本见证切分（只输出样本见证碱基）。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GuidedEngine {
    Bin,
    Graph,
}

/// contig 中介投票招募开关（`--contig-recruit auto|on|off`，默认 `auto`）。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ContigRecruitMode {
    /// 非 DNA 通道单独定位 contig 占比超过阈值（4%）时自动开启，否则关闭（跨物种分歧自适应）。
    Auto,
    /// 强制开启。
    On,
    /// 强制关闭（纯参考 DNA 锚点招募）。
    Off,
}

/// `--multi-k`（**Rust 版扩展**, rnaSPAdes 式多 k 迭代 + trusted contig 注入）。
/// **缺省（无任何相关 flag）= Auto**（2026-08-30 转正为默认: 三数据集交叉验证
/// 为净增益, 见 docs/opt-log.md「multi-k 转正为默认」）; `--no-multi-k` /
/// 单独 `--KMER_SIZE` / gtasm·recursive 特例回退为 None（单 k, 见
/// [`resolve_multi_k`]）。
///
/// - `Auto`: 按 reads 读长（前 1000 条抽样）走 rnaSPAdes `rna_k_values` 公式
///   （multik::rna_k_values）, 再钳入支持域 [15, 63]（KmerId=u128 扩容后,
///   RL=76 的公式原值 [29,37] 直接落地）;
/// - `List`: 显式递升 k 列表（逗号分隔, 每个 k ∈ [15, 63]）。
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MultiK {
    Auto,
    List(Vec<usize>),
}

/// 主线参数集（原版 17 个同名 flag + Rust 版扩展 `--bfly_stack_mb`）。
///
/// 继续性: workdir 既有 outdir 恢复（`.ok` 断点）天然支持，无 `--resume`
/// 专门旗标（原版即如此）。
#[derive(Debug, Clone)]
pub struct OhoutransArgs {
    pub seq_type: SeqType,
    /// 逗号列表（原版 `left=s{,}` 逗号展开，L1127）。
    pub left: Vec<PathBuf>,
    pub right: Vec<PathBuf>,
    pub single: Vec<PathBuf>,
    /// F/R/FR/RF（PE 只 FR|RF; SE 只 F|R; 与 PE/SE 混用报错——原版 L1098-1117）。
    pub ss_lib_type: Option<String>,
    /// 原版默认 2。
    pub cpu: usize,
    /// `--max_memory xG` 字节数（必填，原版 L975-984 die）。
    pub max_memory: u64,
    pub output: PathBuf,
    /// 原版 `__KMER_SIZE` 默认 25（本实现暴露为 `--KMER_SIZE`）; 1..=63
    /// （KmerId=u128 扩容, 上限与 multik::MULTI_K_MAX 同一支持域）。
    pub kmer_size: usize,
    /// 默认 200; >= ABSOLUTE_MIN_CONTIG_LENGTH（=100，原版 L29/L969-970）。
    pub min_contig_length: usize,
    /// 原版 `min_kmer_cov` 默认 1。
    pub min_kmer_count: u32,
    /// 默认 500（原版 L96）。
    pub group_pairs_distance: usize,
    pub no_normalize_reads: bool,
    /// 默认 200（原版 L214）。
    pub normalize_max_read_cov: u32,
    /// 原版默认 6（L119; 后续 min(CPU,6) 收敛——原版 L1036/L1233 语义）。
    pub inchworm_cpu: usize,
    /// **Rust 版扩展**（原版 java -Xmx 侧; 这里是 butterfly 线程栈 MB）: 默认 256。
    pub bfly_stack_mb: usize,
    /// 默认 200000（原版 L144）。
    pub max_reads_per_graph: u64,
    /// 收尾不删中间文件。
    pub no_cleanup: bool,
    /// 内置 ORF 预测（TransDecoder_rs 轻量版）默认开；`--no-orf` 关闭。
    pub orf: bool,
    /// `--orf-min-aa <N>` 最短 ORF 蛋白长度（默认 100；TransDecoder LongOrfs -m 口径）。
    pub orf_min_aa: usize,
    /// `--orf-complete-only` 只保留完整 ATG..stop ORF（默认允许 partial/internal）。
    pub orf_complete_only: bool,
    /// `--orf-longest-transcript` 回退严格“每基因最长转录本->最长 ORF”（默认跨 isoform 选最长 ORF）。
    pub orf_longest_transcript: bool,
    /// `--orf-polish` / `--no-orf-polish`：`--ref` 模式下是否对编码代表转录本做参考蛋白 miniprot polish（默认开）。
    pub orf_polish: bool,
    /// **Rust 版扩展**: 中间产物（归一化目录、both.fa、mer_counts、inchworm、
    /// chrysalis 整个目录、butterfly 中间物）全部写到 `<scratch>/<output 目录名>/`
    /// 而非 --output 下; 最终 `<output>.ohoutrans.fasta` 与 gene_trans_map 仍落在
    /// --output 旁。checkpoint（.ok）随产物放在 scratch 内——scratch 是易失的,
    /// 换 scratch 目录 = 全部重算。默认 None = 原行为（全落 --output）。
    pub scratch: Option<PathBuf>,
    /// `--recursive`（M1）: 递归分区模式——phase-1 chrysalis 止于分区
    /// （skip_quantify）, 逐分区进程内迷你 Trinity, 产物落
    /// `read_partitions/c<id>.mini.fa`（存在即跳过 = 断点）。
    pub recursive: bool,
    /// **Rust 版扩展**: butterfly 组件的路径引擎（默认 classic）。
    pub path_engine: PathEngine,
    /// **Rust 版扩展**: GTasm 引擎的 GTW1 权重路径（gtasm 必填）。
    pub gt_weights: Option<PathBuf>,
    /// **Rust 版扩展**: gtasm 解码的 visited 穿越（walk 可穿越已 visited 节点,
    /// 两级候选过滤 + 完全重复产出丢弃, 机制见 ohoutrans-butterfly `gtdecode`
    /// 模块文档）。**默认开**（实验默认, 修复共享外显子被强势 isoform 先占
    /// 导致弱势 isoform 截断的缺口）; `--no-gtasm-visited-walk` 回退原型语义
    /// （沿 --no-multi-k 命名先例）。仅 gtasm 引擎生效。
    pub gtasm_visited_walk: bool,
    /// **Rust 版扩展**: gtasm 解码的简单 bulge 双臂产出（前向延伸遇简单 bulge
    /// 分叉点双臂各走一条、胜出起点的全部 fork 参与产出, 机制见 gtdecode
    /// 模块文档）。**默认关**; `--gtasm-bulge-dual` 开启。仅 gtasm 引擎生效。
    pub gtasm_bulge_dual: bool,
    /// **Rust 版扩展**: gtasm 分支决策的 read pair 证据（乘性: gsc ×
    /// (1+log1p(pair)); 支持 pass 产物 gtasm_pair_support.bin, 机制见
    /// gt_support/gtdecode 模块文档）。**默认关**; `--gtasm-pair-support`
    /// 开启。仅 gtasm 引擎、双端 reads（--left/--right）生效。
    pub gtasm_pair_support: bool,
    /// **Rust 版扩展**: butterfly classic 引擎的 cd-hit 式去冗余开关
    /// （**默认关** = 原版语义; `--bfly-no-path-merging` 开启则跳过两处
    /// twoPathsAreTooSimilar 去冗余——同基因高相似 isoform 不再被删）。
    pub bfly_no_path_merging: bool,
    /// **Rust 版扩展**: butterfly 搜索 0 产出分量的 R=1 定向豁免
    /// （**默认关**; `--bfly-empty-retry` 开启——381 档定向修复）。
    pub bfly_empty_retry: bool,
    /// **Rust 版扩展**: gtasm 组件产出的碎片 pair-guided 合并（组件产出
    /// contigs 后、入 harvest 前, 同组件内 contig 末端 × 末端的 mate 链接
    /// ≥2 对 → OLC/N 保守拼接, 机制见 frag_merge 模块文档）。**默认关**;
    /// `--gtasm-frag-merge` 开启。仅 gtasm 引擎、双端 reads（--left/--right）
    /// 生效。
    pub gtasm_frag_merge: bool,
    /// **Rust 版扩展**: 输出层 split-read 缝合（harvest 之后、Trinity.fasta
    /// 落盘前: contig 末端锚 × 首端锚在同一条 read 内共现 ≥2 → 链式缝合,
    /// 锚唯一性 + 端唯一化 + 并查集禁环防误连, 机制见 stitch 模块文档）。
    /// **默认关**; `--stitch` 开启。
    pub stitch: bool,
    /// **Rust 版扩展**: 输出层严格家族拆分（Trinity.fasta/gene_trans_map 落盘
    /// 后: 基因内纯序列证据区分旁系同源与 isoform——锚门控 + 多对角带状比对,
    /// iso 边贪心合并 + para cannot-link, 每家族最长代表; 机制见 regroup 模块
    /// 文档）。**2026-10-29 转正默认开**（组装+去冗余一条链交付; QM4 BUSCO
    /// 对照 D 41→9.5, 转正档 44,522 principal C 81.3 近乎无损）;
    /// `--no-regroup` 回退（零副作用, 不落侧车）。主产物不动, 另落同名侧车
    /// `<name>.principal.fa` + `<name>.family_map`。
    pub regroup: bool,
    /// **Rust 版扩展**: `--regroup-cov`（iso 边双侧覆盖下限, 默认 0.7 = 原型
    /// sp_d 档; 调低合并更激进、家族更少）。仅在 --regroup 下生效。
    pub regroup_cov: f32,
    /// **Rust 版扩展**: regroup 的 reads 支持度通道（分组规则不变, 代表改为
    /// argmax(支持度[<3 视为无证据], 长度, id)——用原始 reads 的 k-mer 投票
    /// 压"长但无人读"的脏延伸, 机制见 regroup 模块文档）。**2026-10-29 起
    /// 随 regroup 默认链隐含开启**（--principal-min-supp 默认 10>0）;
    /// `--regroup-reads` 幂等, 显式 `--principal-min-supp 0` 关回。
    /// reads 取管线输入（--left/--right/--single 原始文件, fq/fa/gz 均可）。
    pub regroup_reads: bool,
    /// **Rust 版扩展**: `--principal-min-len N`（转正默认 500; 0 = 关）——
    /// principal 输出截断, 代表长度 < N 的家族不落 principal.fa（family_map
    /// 照旧全量, 分组与代表选择不变）。仅在 --regroup 下生效。
    pub regroup_principal_min_len: usize,
    /// **Rust 版扩展**: `--principal-min-supp M`（转正默认 10; 0 = 关）——
    /// principal 输出截断, 代表 read 票数 < M 的家族不落 principal.fa。票数
    /// 与代表选择同源（一 read 一票, 无 mapq 语义）; >0 隐含 --regroup-reads。
    pub regroup_principal_min_supp: u64,
    /// **Rust 版扩展**: rnaSPAdes 式多 k 迭代的生效值（`--multi-k auto|k1,...` /
    /// `--no-multi-k` 经 [`resolve_multi_k`] 解析后的结果）。None = 单 k classic
    /// （k = --KMER_SIZE）; 缺省（无任何相关 flag）= Some(Auto)（2026-08-30 转正）。
    /// 显式 --multi-k 与 --KMER_SIZE / --no-multi-k / --recursive 互斥（防歧义,
    /// 沿 gtasm×recursive 先例）。
    pub multi_k: Option<MultiK>,
    /// **Rust 版扩展**: rnaSPAdes 式相对覆盖图清理（chrysalis QuantifyGraph
    /// 后对 c*.graph.out 做 tip/EC/rcc 删除, 见 ohoutrans-chrysalis::graph_clean）。
    /// 默认关 = 现有行为逐字节不变。--recursive 下暂不生效（迷你管线未接线）。
    pub graph_clean_rnaspades: bool,
    /// **Rust 版扩展**: ReadsToTranscripts 的 25-mer 索引多值化（共享 kmer
    /// 记全部组件, 原版为后写者赢单值语义）。救跨 weld 口 read 被其他组件
    /// 抢占 → 组件图断口无桥（QM4 缺失解剖 2026-09-03）。**2026-09-04 转正
    /// 默认开**（dev1/dev3 零回退 + QM4 R+0.3/召回+99/230 组件进图）;
    /// `--no-rtt-multi-kmer` 回退原版单值语义。
    pub rtt_multi_kmer: bool,
    /// **Rust 版扩展**: GraphFromFasta weld 证据因子（--weld-glue-factor,
    /// 默认 0.05 = 原版）。聚类割裂档放宽方向（min_glue 随 cov 比例下调）。
    pub weld_glue_factor: f64,
    /// **Rust 版扩展**: weld 最小 read 支持（--weld-min-glue）。**2026-09-04
    /// 默认 auto（哨兵 0, orchestrate 处 resolve: 读长 ≥150 → 1/mg1, 短读 →
    /// 2/原版——dev1 76bp 上单 read 证据 P−1.7 系噪声）**; 显式值覆盖。
    pub weld_min_glue: u32,
    /// **Rust 版扩展**: BubbleUpClustering 最大簇大小（--cluster-max-size,
    /// 默认 25 = 原版 -max_cluster_size）。
    pub cluster_max_size: usize,
    /// **Rust 版扩展**: SPAdes 式 gap closer（chrysalis QuantifyGraph/清理后
    /// 对 c*.graph.out 做 tip 对 tip overlap 缝合, PE 证据排序候选, 见
    /// ohoutrans-chrysalis::gap_close）。默认关 = 现有行为逐字节不变。
    /// 仅 PE 数据生效（单端 = SPAdes "no paired-end libraries" 跳过语义）;
    /// --recursive 下暂不生效（迷你管线未接线）。
    pub gap_close_spades: bool,
    /// `--ref FASTA`：开启有参（参考引导）组装模式；None = 经典 de novo。
    pub ref_path: Option<PathBuf>,
    /// `--gff FILE`：参考基因组 GFF3/GTF 注释（仅 `--ref` 下有效；无 `--gff` 时 `--ref` 视为参考转录本/CDS FASTA）。
    pub gff: Option<PathBuf>,
    /// `--ref-gene-map TSV`：参考序列 ID → 基因 ID 两列映射（仅参考序列 FASTA 模式可选）。
    pub ref_gene_map: Option<PathBuf>,
    /// `--no-miniprot` 关闭 miniprot 第三通道（默认开启）。
    pub miniprot: bool,
    /// `--miniprot-bin`（默认 `"miniprot"` 查 PATH）。
    pub miniprot_bin: String,
    /// 用户是否显式传了 `--miniprot-bin`（显式给错路径需报错，PATH 找不到默认命令则 WARNING 跳过）。
    pub miniprot_bin_explicit: bool,
    pub miniprot_max_intron: i64,
    pub miniprot_min_contig: usize,
    pub miniprot_keep_frac: f64,
    /// 未招募到任何位点的原始 reads 自行 de novo 并用 miniprot 拆解参考路径救援（默认开启，`--no-unrec-rescue` 关闭）。
    pub unrec_rescue: bool,
    /// 未招募 de novo unitig 进 miniprot 的最短长度（`--unrec-min-contig`，默认 120）。
    pub unrec_min_contig: usize,
    pub guided_seed_k: usize,
    pub guided_min_anchors: usize,
    /// contig 中介投票招募模式（默认 `auto`：非 DNA 定位 contig 占比 >4% 时开启，`--no-contig-recruit` 强制关）。
    pub guided_contig_recruit: ContigRecruitMode,
    /// 局部位点完整 contig 桥接模式（`--contig-bridge auto|on|off`，默认 `auto`，bin 引擎下生效）：
    /// 开启时把定位到该位点的完整样本 contig 也加入局部图，避免切片间隙切断内部 k-mer；
    /// `auto` 复用非 DNA 单独定位 contig 占比 >4% 的跨物种分歧判据，本种/近缘自动关闭保持切片精确性。
    pub guided_contig_bridge: ContigRecruitMode,
    /// contig 中介投票的最低命中 k-mer 票数（`--contig-recruit-min-anchors`，默认 8）。
    pub guided_contig_min_anchors: usize,
    pub guided_read_min_anchors: usize,
    pub guided_min_margin: f64,
    pub guided_cluster_tol: i64,
    pub guided_protein_k: usize,
    pub guided_local_k: usize,
    pub guided_min_cov: u32,
    pub guided_max_isoforms: usize,
    pub guided_max_reads_per_locus: usize,
    pub guided_contigs: Option<PathBuf>,
    /// 未定位 novel 并入主 fasta 的模式（`--contig-novel on|auto|off`，默认 `on`）：
    /// 并入序列 100% 来自样本未定位 contig 并以 `novg*` 命名，长度与参考主序列重叠分别受 `--novel-min-len` / `--novel-max-main-overlap` 限制；
    /// `auto` 为旧的非 DNA 单独定位占比 >4% 分歧判据（仅跨属开启）。
    pub guided_novel_in_main: ContigRecruitMode,
    /// 并入主 fasta 的 novel contig 最短长度（`--novel-min-len`，默认 600；0 = 不额外过滤）。
    pub novel_min_len: usize,
    /// 并入 novel 与参考已归属转录本的 21-mer 重叠比例上限（`--novel-max-main-overlap`，默认 0.3；1.0 = 关闭重叠过滤）。
    pub novel_max_main_overlap: f64,
    /// `--guided-engine bin|graph`（默认 `bin`）。
    pub guided_engine: GuidedEngine,
    /// `--guided-ref-weight`（graph 引擎参考先验权重 β，默认 1.0）。
    pub guided_ref_weight: f64,
    /// `--guided-witness-cov`（graph 引擎样本见证最低 read 计数，默认 2）。
    pub guided_witness_cov: u32,
}

/// `--help` / `-h` 输出文本（与 README 同步维护; 覆盖主流程真实参数与默认值）。
pub fn help_text() -> String {
    format!(
        "ohoutrans {} — de novo RNA-seq transcriptome assembler\n\
         \n\
         Usage:\n\
         \x20 ohoutrans --seqType <fq|fa> (--left R1 --right R2 | --single SE) --max_memory <NG> --output <path> [options]\n\
         \n\
         All value flags also accept --name=value syntax. Gzip input is auto-detected.\n\
         \n\
         Required:\n\
         \x20 --seqType <fq|fa>          Input format: FASTQ (fq) or FASTA (fa)\n\
         \x20 --left / --right <files>   Paired-end R1/R2 files (comma-separated for multiple files)\n\
         \x20 --single <files>           Single-end reads (comma-separated; cannot mix with PE)\n\
         \x20 --max_memory <NG>          Memory budget guardrail: positive integer + G (e.g. 32G).\n\
         \x20                            Checked before normalization and k-mer counting.\n\
         \x20 --output <path>            Output prefix (see Outputs below for exact locations)\n\
         \n\
         Library and runtime:\n\
         \x20 --SS_lib_type <type>       Strand-specific library: FR|RF (PE only) or F|R (SE only).\n\
         \x20                            Default: unset (unstranded)\n\
         \x20 --CPU <N>                  Worker threads (default: 2). More threads also use more RAM.\n\
         \x20 --scratch <dir>            Intermediates and .ok checkpoint directory.\n\
         \x20                            Default: ${{TMPDIR:-/tmp}}/ohoutrans-<output hash>/\n\
         \x20                            (falls back to --output if TMPDIR is unwritable or too small)\n\
         \x20 --no_cleanup               Keep large temp files (both.fa, left/right.fa, count caches,\n\
         \x20                            and normalized .fq for FASTQ input)\n\
         \x20 --inchworm_cpu <N>         Inchworm stage threads (default: CPU, capped by CPU)\n\
         \x20 --bfly_stack_mb <MB>       Path-search worker stack size (default: 256)\n\
         \n\
         k-mer size (multi-k is on by default):\n\
         \x20 --multi-k auto|<k1,k2,...> Default: auto. Samples read length and picks odd k values\n\
         \x20                            (top k capped at 63: e.g. 76bp -> [29,37], 150bp -> [49,63]).\n\
         \x20                            Explicit list: strictly increasing integers in 15..=127.\n\
         \x20                            Conflicts with --KMER_SIZE, --no-multi-k, --recursive.\n\
         \x20 --no-multi-k               Single-k mode using --KMER_SIZE (default 25)\n\
         \x20 --KMER_SIZE <k>            k in 1..=127 (alias: __KMER_SIZE). Given alone, implies\n\
         \x20                            single-k mode and prints a warning\n\
         \n\
         Assembly and normalization:\n\
         \x20 --min_contig_length <bp>   Minimum output transcript length (default: 200, min: 100)\n\
         \x20 --min_kmer_count <N>       Minimum k-mer count (alias: --min_kmer_cov; default: 1)\n\
         \x20 --no_normalize_reads       Skip read normalization (default: on)\n\
         \x20 --normalize_max_read_cov   Max k-mer coverage kept by normalization (default: 200)\n\
         \x20 --group_pairs_distance     Read-pair grouping distance (default: 500)\n\
         \x20 --max_reads_per_graph      Max reads per graph component (default: 200000)\n\
         \n\
         De-redundancy (regroup — ON by default):\n\
         \x20 --no-regroup               Turn off de-redundancy (only full fasta + gene_trans_map)\n\
         \x20 --principal-min-len <bp>   Minimum representative length in principal.fa\n\
         \x20                            (default: 500; 0 = no length gate)\n\
         \x20 --principal-min-supp <N>   Minimum read votes in principal.fa (default: 10; 0 = off).\n\
         \x20                            0 also disables raw-read voting (picks longest sequence)\n\
         \x20 --regroup-cov <0..1>       Family merge coverage threshold (default: 0.7;\n\
         \x20                            lower = more merging, fewer families)\n\
         \n\
         Reference-guided assembly (--ref, RECOMMENDED when a reference is available; NOT bowtie genome-guided):\n\
         \x20 --ref <FASTA>              Enable reference-guided mode (with --gff = genome; without = ref transcript/CDS FASTA)\n\
         \x20 --gff <GFF3|GTF>           Reference annotation for genome mode (gz supported)\n\
         \x20 --ref-gene-map <TSV>       Optional ref_seq_id<TAB>gene_id map (transcript FASTA mode only)\n\
         \x20 --no-miniprot              Disable miniprot spliced/protein-block rescue (default ON; sole external tool)\n\
         \x20 --miniprot-bin <PATH>      miniprot executable (default: miniprot in PATH; pin miniprot 0.18)\n\
         \x20 --miniprot-max-intron <bp> miniprot -G max intron (default: 200000)\n\
         \x20 --miniprot-min-contig <bp> Min unplaced contig length sent to miniprot (default: 300)\n\
         \x20 --miniprot-keep-frac <F>    AS competition retention fraction 0..1 (default: 0.5)\n\
         \x20 --guided-seed-k <k>       DNA anchor k-mer 15..=31 (default: 21)\n\
         \x20 --guided-min-anchors <N>  Min contig DNA anchors to place (default: 2, >=1)\n\
         \x20 --guided-read-min-anchors <N>  Min read DNA votes to recruit (default: 3, >=1)\n\
         \x20 --guided-min-margin <F>   Locus vote margin over runner-up (default: 2.0, >0)\n\
         \x20 --guided-cluster-tol <bp> Diagonal cluster tolerance (default: 200, >=0)\n\
         \x20 --guided-protein-k <k>    AA anchor k-mer 2..=12, 0=off (default: 5; pure Rust)\n\
         \x20 --guided-local-k <k>      Per-locus local dBG k 15..=31 (default: 31)\n\
         \x20 --guided-min-cov <N>      Per-locus local k-mer min count (default: 2, >=1)\n\
         \x20 --guided-max-isoforms <N> Max isoforms emitted per locus (default: 10, >=1)\n\
         \x20 --guided-max-reads-per-locus <N>  Per-locus recruited seq cap (default: 2000000)\n\
         \x20 --guided-contigs <FASTA>  Skip de novo contig front-end, load given contigs\n\
         \x20 --contig-novel <MODE>      Unplaced novel into main FASTA: on (default) | auto | off\n\
         \x20                          auto keeps legacy divergence rule (non-DNA-only contigs >4%)\n\
         \x20 --no-contig-novel        Shortcut for --contig-novel off (conflicts with --contig-novel)\n\
         \x20 --novel-min-len <bp>     Min len of novel contigs merged into main FASTA (default: 600; 0 = off)\n\
         \x20 --novel-max-main-overlap <F> Max 21-mer overlap of novel to ref-assigned tx (default: 0.3; 1 = off)\n\
         \x20 --guided-include-novel    Legacy alias: --contig-novel on (min-len 0, overlap 1 unless set)\n\
         \x20 --guided-engine <bin|graph>  Per-locus engine: bin (default) | graph (ref scaffold)\n\
         \x20 --guided-ref-weight <F>   graph engine ref prior weight beta >=0 (default: 1.0; 0 = sample-only)\n\
         \x20 --guided-witness-cov <N>  graph engine sample witness min read count (default: 2)\n\
         \x20 --no-unrec-rescue         Disable unrecruited-read de novo + miniprot rescue (default ON)\n\
         \x20 --unrec-min-contig <bp>   Min unitig from unrecruited reads to miniprot (default: 120, >=60)\n\
         \x20 --contig-recruit <MODE>   Sample-contig-mediated recruitment: auto (default) | on | off\n\
         \x20 --no-contig-recruit       Shortcut for --contig-recruit off (conflicts with --contig-recruit)\n\
         \x20 --contig-recruit-min-anchors <N>  Min contig k-mer votes to recruit (default: 8, >=2)\n\
         \x20 --contig-bridge <MODE>   bin local full-contig bridge: auto (default) | on | off\n\
         \x20                         auto turns on when non-DNA-only placed contigs >4%\n\
         \x20 --no-contig-bridge      Shortcut for --contig-bridge off (conflicts with --contig-bridge)\n\
         \x20 (tx names <gene_id>_i1..; gene_id from GFF gene ID, or ref acc / --ref-gene-map)\n\
         \n\
         Advanced (defaults recommended):\n\
         \x20 --path-engine <engine>     classic (default) | rnaspades | gtasm (requires --gt-weights;\n\
         \x20                            validated on single k=25; not for --recursive)\n\
         \x20 --gt-weights <FILE>        GTW1 weights file for --path-engine gtasm\n\
         \x20 --recursive                Partitioned re-assembly (single-k only; cannot combine\n\
         \x20                            with --multi-k or non-classic --path-engine)\n\
         \x20 --gap-close-spades         PE-only gap closing pass (default: off)\n\
         \x20 --graph-clean-rnaspades    Extra graph cleanup pass (default: off)\n\
         \x20 --stitch                   Post-harvest split-read stitching (default: off)\n\
         \n\
         Outputs (for --output /dir/sample, files land in /dir next to sample/, not inside it):\n\
         \x20 sample.ohoutrans.principal.fa           De-redundant representatives (gene sets, BUSCO)\n\
         \x20 sample.ohoutrans.fasta                   Full transcript set, all isoforms (quantification)\n\
         \x20 sample.ohoutrans.family_map              TSV: family_id <TAB> transcript_name\n\
         \x20 sample.ohoutrans.fasta.gene_trans_map    TSV: gene_id <TAB> transcript_name\n\
         \x20 sample.ohoutrans.longest.fa              Longest transcript per gene (built-in ORF stage, ON by default)\n\
         \x20 sample.ohoutrans.orf.transcripts.fa      Selected coding representative transcript per gene (longest-ORF isoform)\n\
         \x20 sample.ohoutrans.orf.pep.fa              Longest ORF protein on the selected coding transcript (terminal stop removed)\n\
         \x20 sample.ohoutrans.orf.cds.fa              Corresponding ORF CDS nucleotide\n\
         \x20 sample.ohoutrans.orf.gff3                Gene/mRNA/exon/CDS GFF3 on transcript sequences\n\
         \x20 sample.ohoutrans.orf.tsv                 Per-gene ORF audit table (lengths/n_isoforms/is_longest/type/coords/partial)\n\
         \x20 (with --ref also writes sample.ohoutrans.gene_manifest.tsv [status: full >=90% exonic\n\
         \x20  coverage / partial / missing], sample.ohoutrans.placements.tsv, sample.ohoutrans.novel.fa)\n\
\n\
         Built-in ORF prediction (TransDecoder_rs lightweight, ON by default):\n\
         \x20 --no-orf                    Disable longest-transcript + selected coding transcript + ORF outputs\n\
         \x20 --orf-min-aa <N>            Minimum ORF protein length (default: 100; TransDecoder LongOrfs -m convention)\n\
         \x20 --orf-complete-only         Keep only complete ATG..stop ORFs (default: allow partial/internal ORFs)\n\
         \x20 --orf-longest-transcript    Restrict ORF search to the longest transcript per gene\n\
         \x20                            (default: evaluate all isoforms and pick the longest-ORF one)\n\
         \x20 --orf-polish / --no-orf-polish  Reference-protein miniprot polish of selected coding transcripts\n\
         \x20                            in --ref mode (default ON when miniprot + reference proteins are available)\n\
         \n\
         Notes:\n\
         \x20 - Resume: rerun with the same --output (and same --scratch, if given); stages with .ok\n\
         \x20   markers are skipped. Use a fresh --output if inputs or upstream settings change.\n\
         \x20 - Not supported: long reads, DNA assembly, Trinity-style bowtie --genome_guided\n\
         \x20   (use ohoutrans's own anchor-guided --ref mode instead), bowtie/salmon flags\n\
         \x20   (do NOT pass --no_bowtie or --no_salmon — unknown flags are errors).\n\
         \n\
         Miscellaneous:\n\
         \x20 -h, --help      Print this help message and exit\n\
         \x20 -V, --version   Print version and exit\n\
         \n\
         Repository: https://github.com/shengxinzhuan/ohoutrans\n",
        env!("CARGO_PKG_VERSION")
    )
}

/// `--max_memory 10G` → 字节。只接受正整数加 `G`/`g`（按 1024³ 计），拒绝 0、
/// 小数、非 G 单位和 u64 溢出；报错直接说明合法格式并回显错误输入。
fn parse_max_memory(v: &str) -> Result<u64, CliError> {
    let body = v.strip_suffix(['G', 'g']).filter(|s| !s.is_empty());
    match body
        .and_then(|s| s.parse::<u64>().ok())
        .filter(|g| *g > 0)
        .and_then(|g| g.checked_mul(1024 * 1024 * 1024))
    {
        Some(bytes) => Ok(bytes),
        None => Err(CliError::usage(format!(
            "Error, --max_memory must be a positive integer followed by G (e.g. --max_memory 32G); got '{v}'"
        ))),
    }
}

/// 逗号列表 → PathBuf（原版 split(",", ...)）。
fn path_list(v: &str) -> Vec<PathBuf> {
    v.split(',').map(PathBuf::from).collect()
}

/// `--multi-k k1,k2,...` 显式列表解析: 逗号分隔整数, 每个 k ∈
/// [multik::MULTI_K_MIN, multik::MULTI_K_MAX]（15..=63, KmerId=u128 支持域）,
/// 严格递升。空段/非数字/越界/乱序/重复一律 usage 报错。
fn parse_multi_k_list(v: &str) -> Result<Vec<usize>, CliError> {
    use crate::multik::{MULTI_K_MAX, MULTI_K_MIN};
    let mut ks = Vec::new();
    for tok in v.split(',') {
        let k: usize = tok
            .parse()
            .map_err(|_| CliError::usage(format!("invalid --multi-k value: {v}")))?;
        if !(MULTI_K_MIN..=MULTI_K_MAX).contains(&k) {
            return Err(CliError::usage(format!(
                "invalid --multi-k value: {k} (must be {MULTI_K_MIN}..={MULTI_K_MAX})"
            )));
        }
        ks.push(k);
    }
    if ks.is_empty() {
        return Err(CliError::usage("invalid --multi-k value: empty list"));
    }
    if !ks.windows(2).all(|w| w[0] < w[1]) {
        return Err(CliError::usage(format!(
            "invalid --multi-k value: {v} (k 列表须严格递升)"
        )));
    }
    Ok(ks)
}

/// 双名旗标（主名/别名）取整数值; 均未给出 → default。重复名后取先生效者。
fn aliased_uint<T: std::str::FromStr>(
    cli: &mut Cli,
    primary: &str,
    alias: &str,
    default: T,
) -> Result<T, CliError> {
    match cli.value_flag(primary)?.or(cli.value_flag(alias)?) {
        None => Ok(default),
        Some(v) => v
            .parse::<T>()
            .map_err(|_| CliError::usage(format!("invalid {primary} value: {v}"))),
    }
}

/// multi-k 生效值解析（2026-08-30 转正为默认, 三数据集净增益见
/// docs/opt-log.md「多 k 增益三数据集交叉验证」）。返回（生效值, 警告列表）——
/// 纯函数不打印, 警告由 parse_args 统一 eprintln（便于测试断言文案）。
///
/// 优先级（explicit = 显式 --multi-k 值, 已解析）:
/// 1. 显式 `--multi-k auto|list` → 照用; gtasm 引擎下附「组合未验证」警告
///    （显式指定 = 用户强制, 放行）。
/// 2. `--no-multi-k` → 单 k（与显式 --multi-k 同给 = 矛盾, usage 报错）。
/// 3. 单独 `--KMER_SIZE`（无 --multi-k/--no-multi-k）→ 隐式单 k + 提示警告。
/// 4. 缺省: gtasm 引擎 → 强制单 k + 回退警告（多 k 组合仅在 k=25 图上验证过）;
///    --recursive → 回退单 k + 警告（迷你管线未接线; 显式组合仍是报错）;
///    其余 → Some(Auto)。
fn resolve_multi_k(
    explicit: Option<MultiK>,
    no_multi_k: bool,
    kmer_given: bool,
    kmer_size: usize,
    engine: PathEngine,
    recursive: bool,
) -> Result<(Option<MultiK>, Vec<String>), CliError> {
    if no_multi_k && explicit.is_some() {
        return Err(CliError::usage(
            "Error, --no-multi-k 与 --multi-k 互斥: 前者关闭多 k 迭代, 后者显式开启, 语义矛盾",
        ));
    }
    match explicit {
        Some(mk) => {
            let warns = if engine == PathEngine::Gtasm {
                vec![
                    "WARNING: gtasm 引擎的多 k 组合未验证（gtasm 只在 k=25 图上验证过）——按显式 --multi-k 强制执行".to_string(),
                ]
            } else {
                Vec::new()
            };
            Ok((Some(mk), warns))
        }
        None => {
            if no_multi_k {
                return Ok((None, Vec::new()));
            }
            if kmer_given {
                return Ok((
                    None,
                    vec![format!(
                        "WARNING: 已给出 --KMER_SIZE {kmer_size} 但未给 --multi-k——按隐式单 k 模式运行（多 k 已是默认行为）; 如需多 k 请显式 --multi-k auto|k1,k2,..."
                    )],
                ));
            }
            if engine == PathEngine::Gtasm {
                return Ok((
                    None,
                    vec![
                        "WARNING: gtasm 引擎的多 k 组合未验证, 已回退单 k; 显式 --multi-k 可强制组合".to_string(),
                    ],
                ));
            }
            if recursive {
                return Ok((
                    None,
                    vec![
                        "WARNING: --multi-k 与 --recursive 暂不支持组合（迷你管线未接线）, 已回退单 k（--KMER_SIZE 可选定 k 值）".to_string(),
                    ],
                ));
            }
            Ok((Some(MultiK::Auto), Vec::new()))
        }
    }
}

pub fn parse_args(argv: &[String]) -> Result<OhoutransArgs, CliError> {
    let mut cli = Cli::new(argv);

    let seq_type = match cli.req_flag("--seqType")?.as_str() {
        "fq" => SeqType::Fq,
        "fa" => SeqType::Fa,
        other => {
            return Err(CliError::usage(format!(
                "Error, unrecognized seqType value of {other}. Should be: fq or fa"
            )))
        }
    };
    let left = cli
        .value_flag("--left")?
        .map(|v| path_list(&v))
        .unwrap_or_default();
    let right = cli
        .value_flag("--right")?
        .map(|v| path_list(&v))
        .unwrap_or_default();
    let single = cli
        .value_flag("--single")?
        .map(|v| path_list(&v))
        .unwrap_or_default();
    let ss_lib_type = cli.value_flag("--SS_lib_type")?;
    let cpu: usize = cli.uint_flag("--CPU", 2)?;
    let max_memory = parse_max_memory(&cli.req_flag("--max_memory")?)?;
    let output = PathBuf::from(cli.req_flag("--output")?);
    // T3 别名: `__KMER_SIZE`（原版主程序名）与 `--min_kmer_cov`（原版名）。
    let kmer_size: usize = aliased_uint(&mut cli, "--KMER_SIZE", "__KMER_SIZE", 25)?;
    let min_contig_length: usize = cli.uint_flag("--min_contig_length", 200)?;
    let min_kmer_count: u32 = aliased_uint(&mut cli, "--min_kmer_count", "--min_kmer_cov", 1)?;
    let group_pairs_distance: usize = cli.uint_flag("--group_pairs_distance", 500)?;
    let no_normalize_reads = cli.bool_flag("--no_normalize_reads");
    let normalize_max_read_cov: u32 = cli.uint_flag("--normalize_max_read_cov", 200)?;
    let inchworm_cpu_in: Option<usize> = match cli.value_flag("--inchworm_cpu")? {
        None => None,
        Some(v) => Some(
            v.parse::<usize>()
                .map_err(|_| CliError::usage(format!("invalid --inchworm_cpu value: {v}")))?,
        ),
    };
    let bfly_stack_mb: usize = cli.uint_flag("--bfly_stack_mb", 256)?;
    let max_reads_per_graph: u64 = cli.uint_flag("--max_reads_per_graph", 200000)?;
    let no_cleanup = cli.bool_flag("--no_cleanup");
    // 内置 ORF 预测（默认开，--no-orf 关闭；--orf 幂等兼容）
    let no_orf = cli.bool_flag("--no-orf");
    let orf_flag = cli.bool_flag("--orf");
    if no_orf && orf_flag {
        return Err(CliError::usage(
            "Error, --no-orf 与 --orf 不能同时给定".to_string(),
        ));
    }
    let orf = !no_orf;
    let orf_min_aa = cli.uint_flag("--orf-min-aa", 100usize)?;
    if orf_min_aa == 0 {
        return Err(CliError::usage(
            "Error, --orf-min-aa must be >= 1".to_string(),
        ));
    }
    let orf_complete_only = cli.bool_flag("--orf-complete-only");
    let orf_longest_transcript = cli.bool_flag("--orf-longest-transcript");
    let no_orf_polish = cli.bool_flag("--no-orf-polish");
    let orf_polish_flag = cli.bool_flag("--orf-polish");
    if no_orf_polish && orf_polish_flag {
        return Err(CliError::usage(
            "Error, --no-orf-polish 与 --orf-polish 不能同时给定".to_string(),
        ));
    }
    let orf_polish = !no_orf_polish;
    let recursive = cli.bool_flag("--recursive");
    let scratch = cli.value_flag("--scratch")?.map(PathBuf::from);
    let path_engine = match cli.value_flag("--path-engine")?.as_deref() {
        None | Some("classic") => PathEngine::Classic,
        Some("gtasm") => PathEngine::Gtasm,
        Some("rnaspades") => PathEngine::RnaSpades,
        Some(other) => {
            return Err(CliError::usage(format!(
                "invalid --path-engine value: {other} (must be classic|gtasm|rnaspades)"
            )))
        }
    };
    let gt_weights = cli.value_flag("--gt-weights")?.map(PathBuf::from);
    // --no-gtasm-visited-walk（沿 --no-multi-k 命名先例）: 回退原型 visited 硬排除
    let no_gtasm_visited_walk = cli.bool_flag("--no-gtasm-visited-walk");
    // --gtasm-bulge-dual（Rust 版扩展, 默认关）: 简单 bulge 分叉点双臂各走一条
    let gtasm_bulge_dual = cli.bool_flag("--gtasm-bulge-dual");
    // --gtasm-pair-support（Rust 版扩展, 默认关）: read pair 分支证据乘性消费
    let gtasm_pair_support = cli.bool_flag("--gtasm-pair-support");
    // --bfly-no-path-merging（Rust 版扩展, 默认关）: 跳过 butterfly 两处
    // cd-hit 式去冗余（twoPathsAreTooSimilar）
    let bfly_no_path_merging = cli.bool_flag("--bfly-no-path-merging");
    // --bfly-empty-retry（Rust 版扩展, 默认关）: 0 产出分量 R=1 定向豁免
    let bfly_empty_retry = cli.bool_flag("--bfly-empty-retry");
    // --gtasm-frag-merge（Rust 版扩展, 默认关）: 组件产出碎片 pair-guided 合并
    let gtasm_frag_merge = cli.bool_flag("--gtasm-frag-merge");
    // --stitch（Rust 版扩展, 默认关）: 输出层 split-read 缝合
    let stitch = cli.bool_flag("--stitch");
    // --regroup（Rust 版扩展, 2026-10-29 转正默认开）: 输出层严格家族拆分。
    // 旧旗标保留为幂等兼容（默认开后无操作）; --no-regroup 回退为零副作用
    // （沿 --no-rtt-multi-kmer 命名先例）。默认链 = 拆分 + reads 支持度代表 +
    // len500/supp10 截断（--principal-min-supp 默认 10>0 隐含 reads 通道）——
    // QM4 BUSCO 对照: D 41→9.5, 转正档 44,522 principal C 81.3 近乎无损。
    let regroup_flag = cli.bool_flag("--regroup");
    let no_regroup = cli.bool_flag("--no-regroup");
    // --regroup-cov（iso 边双侧覆盖下限; 默认 0.7）
    let regroup_cov = cli.float_flag("--regroup-cov", 0.7f32)?;
    // --regroup-reads（Rust 版扩展）: regroup 的 reads 支持度通道。默认链
    // 已隐含（supp 10>0）; 显式旗标幂等; --principal-min-supp 0 显式关回。
    let mut regroup_reads = cli.bool_flag("--regroup-reads");
    // --principal-min-len / --principal-min-supp（Rust 版扩展; 转正默认 500/10）:
    // principal 输出层截断（见 regroup 模块文档）。min-supp 需要票数, regroup
    // 开启时 supp>0 隐含 --regroup-reads——无 reads 时 supp=0 会剔空。
    // 显式传 0/0 关回旧行为（裸分组 + 最长代表, 不扫 reads）。
    let regroup_principal_min_len = cli.uint_flag("--principal-min-len", 500usize)?;
    let regroup_principal_min_supp = cli.uint_flag("--principal-min-supp", 10u64)?;
    // 互斥（防歧义, 沿 --no-multi-k × --multi-k 先例）: --no-regroup 与任何
    // 显式开启去冗余的旗标同给 = 语义矛盾 → usage 报错。显式 0 截断门不算开启。
    let supp_affirms = cli.was_given("--principal-min-supp") && regroup_principal_min_supp > 0;
    if no_regroup && (regroup_flag || regroup_reads || supp_affirms) {
        return Err(CliError::usage(
            "Error, --no-regroup 与 --regroup/--regroup-reads/--principal-min-supp>0 互斥: 前者关闭去冗余交付链, 后者显式开启, 语义矛盾",
        ));
    }
    let regroup = !no_regroup;
    if regroup && regroup_principal_min_supp > 0 && !regroup_reads {
        if cli.was_given("--principal-min-supp") {
            eprintln!("NOTE: --principal-min-supp 隐含开启 --regroup-reads（票数来自 reads 通道）");
        }
        regroup_reads = true;
    }
    // --multi-k auto | k1,k2,...（Rust 版扩展, rnaSPAdes 式多 k 迭代; 显式值）
    let multi_k_explicit = match cli.value_flag("--multi-k")?.as_deref() {
        None => None,
        Some("auto") => Some(MultiK::Auto),
        Some(v) => Some(MultiK::List(parse_multi_k_list(v)?)),
    };
    // --no-multi-k（沿 --no_normalize_reads 命名先例）: 回退 classic 单 k
    let no_multi_k = cli.bool_flag("--no-multi-k");
    let kmer_given = cli.was_given("--KMER_SIZE") || cli.was_given("__KMER_SIZE");
    // --graph-clean-rnaspades（Rust 版扩展, 默认关）
    let graph_clean_rnaspades = cli.bool_flag("--graph-clean-rnaspades");
    // --rtt-multi-kmer（Rust 版扩展, 2026-09-04 转正默认开）: RTT 25-mer 索引
    // 多值化; 旧旗标保留为幂等兼容, --no-rtt-multi-kmer 回退原版单值语义
    let _rtt_multi_kmer_on = cli.bool_flag("--rtt-multi-kmer");
    let rtt_multi_kmer = !cli.bool_flag("--no-rtt-multi-kmer");
    // 聚类参数（Rust 版扩展; weld-min-glue 默认 auto 哨兵 0, orchestrate 按
    // 读长 resolve: RL≥150 → 1/mg1, 短读 → 2/原版; 显式值覆盖）
    let weld_glue_factor = cli.float_flag("--weld-glue-factor", 0.05f64)?;
    let weld_min_glue = cli.uint_flag("--weld-min-glue", 0u32)?;
    let cluster_max_size = cli.uint_flag("--cluster-max-size", 25usize)?;
    // --gap-close-spades（Rust 版扩展, 默认关）
    let gap_close_spades = cli.bool_flag("--gap-close-spades");

    // ---- 有参（参考引导）组装参数 ----
    let ref_path = cli.value_flag("--ref")?.map(PathBuf::from);
    let gff = cli.value_flag("--gff")?.map(PathBuf::from);
    let ref_gene_map = cli.value_flag("--ref-gene-map")?.map(PathBuf::from);
    let mp_bin_opt = cli.value_flag("--miniprot-bin")?;
    let miniprot_bin_explicit = mp_bin_opt.is_some();
    let miniprot_bin = mp_bin_opt.unwrap_or_else(|| "miniprot".to_string());
    let no_miniprot = cli.bool_flag("--no-miniprot");
    let miniprot = !no_miniprot;
    let miniprot_max_intron = cli.int_flag("--miniprot-max-intron", 200_000i64)?;
    let miniprot_min_contig = cli.uint_flag("--miniprot-min-contig", 300usize)?;
    let miniprot_keep_frac = cli.float_flag("--miniprot-keep-frac", 0.5f64)?;
    let no_unrec_rescue = cli.bool_flag("--no-unrec-rescue");
    let unrec_rescue = !no_unrec_rescue;
    let unrec_min_contig = cli.uint_flag("--unrec-min-contig", 120usize)?;
    let guided_seed_k = cli.uint_flag("--guided-seed-k", 21usize)?;
    let guided_min_anchors = cli.uint_flag("--guided-min-anchors", 2usize)?;
    let no_contig_recruit = cli.bool_flag("--no-contig-recruit");
    let cr_val_opt = cli.value_flag("--contig-recruit")?;
    let contig_recruit_explicit = cr_val_opt.is_some();
    if contig_recruit_explicit && no_contig_recruit {
        return Err(CliError::usage(
            "Error, --contig-recruit 与 --no-contig-recruit 不能同时给定".to_string(),
        ));
    }
    let guided_contig_recruit = match cr_val_opt.as_deref() {
        None => {
            if no_contig_recruit {
                ContigRecruitMode::Off
            } else {
                ContigRecruitMode::Auto
            }
        }
        Some("auto") => ContigRecruitMode::Auto,
        Some("on") => ContigRecruitMode::On,
        Some("off") => ContigRecruitMode::Off,
        Some(other) => {
            return Err(CliError::usage(format!(
                "Error, invalid --contig-recruit value: {other} (must be auto, on, or off)"
            )));
        }
    };
    let no_contig_bridge = cli.bool_flag("--no-contig-bridge");
    let cb_val_opt = cli.value_flag("--contig-bridge")?;
    let contig_bridge_explicit = cb_val_opt.is_some();
    if contig_bridge_explicit && no_contig_bridge {
        return Err(CliError::usage(
            "Error, --contig-bridge 与 --no-contig-bridge 不能同时给定".to_string(),
        ));
    }
    let guided_contig_bridge = match cb_val_opt.as_deref() {
        None => {
            if no_contig_bridge {
                ContigRecruitMode::Off
            } else {
                ContigRecruitMode::Auto
            }
        }
        Some("auto") => ContigRecruitMode::Auto,
        Some("on") => ContigRecruitMode::On,
        Some("off") => ContigRecruitMode::Off,
        Some(other) => {
            return Err(CliError::usage(format!(
                "Error, invalid --contig-bridge value: {other} (must be auto, on, or off)"
            )));
        }
    };
    let guided_contig_min_anchors = cli.uint_flag("--contig-recruit-min-anchors", 8usize)?;
    let guided_read_min_anchors = cli.uint_flag("--guided-read-min-anchors", 3usize)?;
    let guided_min_margin = cli.float_flag("--guided-min-margin", 2.0f64)?;
    let guided_cluster_tol = cli.int_flag("--guided-cluster-tol", 200i64)?;
    let guided_protein_k = cli.uint_flag("--guided-protein-k", 5usize)?;
    let guided_local_k = cli.uint_flag("--guided-local-k", 31usize)?;
    let guided_min_cov = cli.uint_flag("--guided-min-cov", 2u32)?;
    let guided_max_isoforms = cli.uint_flag("--guided-max-isoforms", 10usize)?;
    let guided_max_reads_per_locus =
        cli.uint_flag("--guided-max-reads-per-locus", 2_000_000usize)?;
    let guided_contigs = cli.value_flag("--guided-contigs")?.map(PathBuf::from);
    let legacy_inc_novel = cli.bool_flag("--guided-include-novel");
    let no_contig_novel = cli.bool_flag("--no-contig-novel");
    let cn_val_opt = cli.value_flag("--contig-novel")?;
    let contig_novel_explicit = cn_val_opt.is_some();
    if contig_novel_explicit && no_contig_novel {
        return Err(CliError::usage(
            "Error, --contig-novel 与 --no-contig-novel 不能同时给定".to_string(),
        ));
    }
    if legacy_inc_novel && no_contig_novel {
        return Err(CliError::usage(
            "Error, --guided-include-novel 与 --no-contig-novel 不能同时给定".to_string(),
        ));
    }
    let guided_novel_in_main = match cn_val_opt.as_deref() {
        Some("auto") => {
            if legacy_inc_novel {
                return Err(CliError::usage(
                    "Error, --guided-include-novel 与 --contig-novel auto 不能同时给定".to_string(),
                ));
            }
            ContigRecruitMode::Auto
        }
        Some("on") => ContigRecruitMode::On,
        Some("off") => {
            if legacy_inc_novel {
                return Err(CliError::usage(
                    "Error, --guided-include-novel 与 --contig-novel off 不能同时给定".to_string(),
                ));
            }
            ContigRecruitMode::Off
        }
        Some(other) => {
            return Err(CliError::usage(format!(
                "Error, invalid --contig-novel value: {other} (must be auto, on, or off)"
            )));
        }
        None => {
            if legacy_inc_novel || !no_contig_novel {
                ContigRecruitMode::On
            } else {
                ContigRecruitMode::Off
            }
        }
    };
    let mut novel_min_len = cli.uint_flag("--novel-min-len", 600usize)?;
    let novel_min_len_explicit = cli.was_given("--novel-min-len");
    let mut novel_max_main_overlap = cli.float_flag("--novel-max-main-overlap", 0.3f64)?;
    let novel_max_overlap_explicit = cli.was_given("--novel-max-main-overlap");
    if !novel_max_main_overlap.is_finite() || !(0.0..=1.0).contains(&novel_max_main_overlap) {
        return Err(CliError::usage(format!(
            "Error, invalid --novel-max-main-overlap value: {novel_max_main_overlap} (must be finite in 0..=1)"
        )));
    }
    // 向后兼容：单独使用旧旗标 --guided-include-novel 时未显式给出的过滤项保持历史「无额外门槛」
    if legacy_inc_novel && !novel_min_len_explicit {
        novel_min_len = 0;
    }
    if legacy_inc_novel && !novel_max_overlap_explicit {
        novel_max_main_overlap = 1.0;
    }
    let ge_str = cli.value_flag("--guided-engine")?;
    let guided_engine_explicit = ge_str.is_some();
    let guided_engine = match ge_str.as_deref() {
        None | Some("bin") => GuidedEngine::Bin,
        Some("graph") => GuidedEngine::Graph,
        Some(other) => {
            return Err(CliError::usage(format!(
                "Error, invalid --guided-engine value: {other} (must be bin or graph)"
            )));
        }
    };
    let guided_ref_weight = cli.float_flag("--guided-ref-weight", 1.0f64)?;
    let guided_witness_cov = cli.uint_flag("--guided-witness-cov", 2u32)?;

    cli.finish()?;

    // ---- 校验（镜像原版 L1088-1130 / L969-985）----
    if !left.is_empty() && !single.is_empty() {
        return Err(CliError::usage(
            "Error, cannot mix PE and SE reads by using --left, --right, and --single.  See ohoutrans documentation for how to combine SE and PE data",
        ));
    }
    if let Some(ss) = &ss_lib_type {
        if !matches!(ss.as_str(), "R" | "F" | "RF" | "FR") {
            return Err(CliError::usage(format!(
                "Error, unrecognized SS_lib_type value of {ss}. Should be: F, R, RF, or FR"
            )));
        }
        if !single.is_empty() && ss.len() != 1 {
            return Err(CliError::usage(
                "Error, with --single reads, the --SS_lib_type can be 'F' or 'R' only.",
            ));
        }
        if !left.is_empty() && ss.len() != 2 {
            return Err(CliError::usage(
                "Error, with paired end reads, the --SS_lib_type can be 'RF' or 'FR' only.",
            ));
        }
    }
    if left.is_empty() != right.is_empty() {
        return Err(CliError::usage(
            "Error, need either options 'left' and 'right' or option 'single'",
        ));
    }
    if left.is_empty() && single.is_empty() {
        return Err(CliError::usage(
            "Error, need either options 'left' and 'right' or option 'single'",
        ));
    }
    // U256 扩容: 支持域上限与 multik::MULTI_K_MAX 一致（127 = MAX_KMER_LENGTH-1,
    // 见 multik.rs 注记; 原版 u64 时代为 1..=32）
    if !(1..=crate::multik::MULTI_K_MAX).contains(&kmer_size) {
        return Err(CliError::usage(format!(
            "invalid --KMER_SIZE value: {kmer_size} (must be 1..={})",
            crate::multik::MULTI_K_MAX
        )));
    }
    // ABSOLUTE_MIN_CONTIG_LENGTH = 100（原版 L29）。
    if min_contig_length < 100 {
        return Err(CliError::usage(format!(
            "sorry, min contig length set at {min_contig_length} is below our imposed threshold of 100 and might lead to undesirably long runtimes and numbers of transcript clusters to pursue (and number of intermediate files generated)."
        )));
    }
    // 效率优化：原版默认 6 在大机器上闲置大量核（实测全量 QM4 K=63 同表隔离计时：6 线程 795s → 24 线程 371s → 48 线程 263s，
    // 峰值 RSS 不变 33.57GB、contig 池蛋白恢复持平）；默认跟随 --CPU（共享 DashMap 内存不随线程数放大），显式给定仍受 CPU 上限收敛。
    let inchworm_cpu = inchworm_cpu_in.unwrap_or(cpu).min(cpu.max(1));

    // gtasm 必须给权重; 非 gtasm 给了权重也只警告（不误判为 gtasm）。
    if path_engine == PathEngine::Gtasm && gt_weights.is_none() {
        return Err(CliError::usage(
            "Error, --path-engine gtasm requires --gt-weights <GTW1 权重文件路径>",
        ));
    }
    if path_engine != PathEngine::Gtasm && gt_weights.is_some() {
        eprintln!("WARNING: --gt-weights 仅在 --path-engine gtasm 下生效, 忽略");
    }
    // visited 穿越默认开（实验默认）; 显式 --no-gtasm-visited-walk 回退原型语义。
    // 非 gtasm 引擎给了关闭旗标也只警告（沿 --gt-weights 先例）。
    if path_engine != PathEngine::Gtasm && no_gtasm_visited_walk {
        eprintln!("WARNING: --no-gtasm-visited-walk 仅在 --path-engine gtasm 下生效, 忽略");
    }
    let gtasm_visited_walk = !no_gtasm_visited_walk;
    // bulge 双臂默认关; 非 gtasm 引擎给了旗标也只警告（沿 --gt-weights 先例）。
    if path_engine != PathEngine::Gtasm && gtasm_bulge_dual {
        eprintln!("WARNING: --gtasm-bulge-dual 仅在 --path-engine gtasm 下生效, 忽略");
    }
    // pair 支持同理（单端 reads 的运行期跳过警告在 orchestrate 发出）。
    if path_engine != PathEngine::Gtasm && gtasm_pair_support {
        eprintln!("WARNING: --gtasm-pair-support 仅在 --path-engine gtasm 下生效, 忽略");
    }
    // 碎片合并同理（单端 reads 的运行期跳过警告在 orchestrate 发出）。
    if path_engine != PathEngine::Gtasm && gtasm_frag_merge {
        eprintln!("WARNING: --gtasm-frag-merge 仅在 --path-engine gtasm 下生效, 忽略");
    }
    // gtasm/rnaspades × recursive 未实现（递归模式的分区池不走 butterfly 组件池）
    if path_engine != PathEngine::Classic && recursive {
        return Err(CliError::usage(format!(
            "Error, --path-engine {} 与 --recursive 暂不支持同时使用",
            match path_engine {
                PathEngine::Gtasm => "gtasm",
                PathEngine::RnaSpades => "rnaspades",
                PathEngine::Classic => unreachable!(),
            }
        )));
    }
    // multi-k 生效值解析（默认化, 2026-08-30 转正）: 缺省 = auto; --no-multi-k /
    // 单独 --KMER_SIZE / gtasm·recursive 特例 → 单 k（回退均带 WARNING,
    // 让用户对生效模式无歧义）。警告文案由 resolve_multi_k 以返回值给出,
    // 此处统一打印（纯函数便于测试断言文案）。
    let (multi_k, mk_warns) = resolve_multi_k(
        multi_k_explicit,
        no_multi_k,
        kmer_given,
        kmer_size,
        path_engine,
        recursive,
    )?;
    for w in &mk_warns {
        eprintln!("{w}");
    }
    // multi-k 互斥校验（防歧义）: 多 k 轮次自带 k 序列, 与 --KMER_SIZE 同给
    // 语义冲突（哪个生效?）; 与 --recursive 的组合未实现（沿 gtasm 先例）。
    // 解析后 multi_k 仍 Some ⇒ 用户显式给了 --multi-k（缺省 auto 在 recursive
    // 下已被 resolve 回退为单 k, 不误伤纯 --recursive 用法）。
    if multi_k.is_some() {
        if kmer_given {
            return Err(CliError::usage(
                "Error, --multi-k 与 --KMER_SIZE 互斥: 多 k 迭代的 k 序列由 --multi-k 给定, 请勿再指定 --KMER_SIZE",
            ));
        }
        if recursive {
            return Err(CliError::usage(
                "Error, --multi-k 与 --recursive 暂不支持同时使用",
            ));
        }
    }
    // --graph-clean-rnaspades 在 --recursive 下未接线（迷你管线走默认参数）→ 明告
    if graph_clean_rnaspades && recursive {
        eprintln!("WARNING: --graph-clean-rnaspades 在 --recursive 下暂不生效, 忽略");
    }
    // --gap-close-spades: 同清理的 recursive 处置; 单端数据无 PE 证据,
    // 对应 SPAdes "No paired-end libraries exist, skipping gap closer"
    // （gap_closer.cpp execute 开头）→ 明告并置关。
    if gap_close_spades && recursive {
        eprintln!("WARNING: --gap-close-spades 在 --recursive 下暂不生效, 忽略");
    }
    let gap_close_spades = if gap_close_spades && left.is_empty() {
        eprintln!(
            "WARNING: --gap-close-spades 需要 paired-end reads（--left/--right）, 单端数据下忽略"
        );
        false
    } else {
        gap_close_spades
    };
    // regroup 的 cov 旋钮仅在 --regroup 下生效（沿 --gt-weights 先例只警告）;
    // 开启时值域钳制 0..=1（覆盖比例）。
    if !regroup && cli.was_given("--regroup-cov") {
        eprintln!("WARNING: --regroup-cov 仅在 --regroup 下生效, 忽略");
    }
    // principal 截断门同理: 仅在 --regroup 下生效（2026-10-29 起 regroup 默认开,
    // 真正能走到这里的只剩 --no-regroup 回退 + 显式 min-len 的情形）
    if !regroup && cli.was_given("--principal-min-len") {
        eprintln!("WARNING: --principal-min-len 仅在 --regroup 下生效, 忽略");
    }
    if regroup && !(0.0..=1.0).contains(&regroup_cov) {
        return Err(CliError::usage(format!(
            "invalid --regroup-cov value: {regroup_cov} (must be 0..=1)"
        )));
    }

    // ---- 有参参数校验 ----
    if ref_path.is_none() {
        if gff.is_some() {
            return Err(CliError::usage(
                "Error, --gff 需与 --ref 一起使用（参考基因组模式）".to_string(),
            ));
        }
        if ref_gene_map.is_some() {
            return Err(CliError::usage(
                "Error, --ref-gene-map 需与 --ref 一起使用".to_string(),
            ));
        }
        let guided_flags = [
            ("--miniprot-bin", miniprot_bin_explicit),
            ("--no-miniprot", no_miniprot),
            (
                "--miniprot-max-intron",
                cli.was_given("--miniprot-max-intron"),
            ),
            (
                "--miniprot-min-contig",
                cli.was_given("--miniprot-min-contig"),
            ),
            (
                "--miniprot-keep-frac",
                cli.was_given("--miniprot-keep-frac"),
            ),
            ("--guided-seed-k", cli.was_given("--guided-seed-k")),
            (
                "--guided-min-anchors",
                cli.was_given("--guided-min-anchors"),
            ),
            ("--contig-recruit", contig_recruit_explicit),
            ("--no-contig-recruit", no_contig_recruit),
            ("--contig-bridge", contig_bridge_explicit),
            ("--no-contig-bridge", no_contig_bridge),
            (
                "--contig-recruit-min-anchors",
                cli.was_given("--contig-recruit-min-anchors"),
            ),
            (
                "--guided-read-min-anchors",
                cli.was_given("--guided-read-min-anchors"),
            ),
            ("--guided-min-margin", cli.was_given("--guided-min-margin")),
            (
                "--guided-cluster-tol",
                cli.was_given("--guided-cluster-tol"),
            ),
            ("--guided-protein-k", cli.was_given("--guided-protein-k")),
            ("--guided-local-k", cli.was_given("--guided-local-k")),
            ("--guided-min-cov", cli.was_given("--guided-min-cov")),
            (
                "--guided-max-isoforms",
                cli.was_given("--guided-max-isoforms"),
            ),
            (
                "--guided-max-reads-per-locus",
                cli.was_given("--guided-max-reads-per-locus"),
            ),
            ("--guided-contigs", cli.was_given("--guided-contigs")),
            (
                "--guided-include-novel",
                cli.was_given("--guided-include-novel"),
            ),
            ("--contig-novel", contig_novel_explicit),
            ("--no-contig-novel", no_contig_novel),
            ("--novel-min-len", novel_min_len_explicit),
            ("--novel-max-main-overlap", novel_max_overlap_explicit),
            ("--guided-engine", guided_engine_explicit),
            ("--guided-ref-weight", cli.was_given("--guided-ref-weight")),
            (
                "--guided-witness-cov",
                cli.was_given("--guided-witness-cov"),
            ),
            ("--no-unrec-rescue", no_unrec_rescue),
            ("--unrec-min-contig", cli.was_given("--unrec-min-contig")),
        ];
        let given_names: Vec<&str> = guided_flags
            .iter()
            .filter(|(_, given)| *given)
            .map(|(name, _)| *name)
            .collect();
        if !given_names.is_empty() {
            eprintln!(
                "WARNING: 以下参数仅在 --ref 有参模式下生效，本次经典 de novo 忽略: {}",
                given_names.join(", ")
            );
        }
    } else {
        if ref_gene_map.is_some() && gff.is_some() {
            return Err(CliError::usage(
                "Error, --ref-gene-map 仅用于参考转录本/CDS FASTA 模式（--ref 不带 --gff）"
                    .to_string(),
            ));
        }
        if recursive {
            return Err(CliError::usage(
                "Error, --ref 有参模式与 --recursive 互斥（有参模式本身已按参考位点分箱）"
                    .to_string(),
            ));
        }
        if path_engine != PathEngine::Classic {
            return Err(CliError::usage(
                "Error, --ref 有参模式与 --path-engine gtasm/rnaspades 暂不支持组合".to_string(),
            ));
        }
        if cli.was_given("--gap-close-spades")
            || cli.was_given("--graph-clean-rnaspades")
            || cli.was_given("--stitch")
        {
            eprintln!("WARNING: --gap-close-spades / --graph-clean-rnaspades / --stitch 在 --ref 有参模式下不生效，忽略");
        }
        if !(15..=31).contains(&guided_seed_k) {
            return Err(CliError::usage(format!(
                "Error, invalid --guided-seed-k {guided_seed_k} (must be 15..=31)"
            )));
        }
        if guided_min_anchors < 1 || guided_read_min_anchors < 1 {
            return Err(CliError::usage(
                "Error, --guided-min-anchors and --guided-read-min-anchors must be >= 1"
                    .to_string(),
            ));
        }
        if !guided_min_margin.is_finite() || guided_min_margin <= 0.0 {
            return Err(CliError::usage(
                "Error, --guided-min-margin must be > 0".to_string(),
            ));
        }
        if guided_cluster_tol < 0 {
            return Err(CliError::usage(
                "Error, --guided-cluster-tol must be >= 0".to_string(),
            ));
        }
        if guided_protein_k != 0 && !(2..=12).contains(&guided_protein_k) {
            return Err(CliError::usage(
                "Error, --guided-protein-k must be 0 (off) or 2..=12".to_string(),
            ));
        }
        if !(15..=31).contains(&guided_local_k) {
            return Err(CliError::usage(format!(
                "Error, invalid --guided-local-k {guided_local_k} (must be 15..=31)"
            )));
        }
        if guided_contig_min_anchors < 2 {
            return Err(CliError::usage(
                "Error, --contig-recruit-min-anchors must be >= 2".to_string(),
            ));
        }
        if guided_min_cov < 1 || guided_max_isoforms < 1 || guided_max_reads_per_locus < 1 {
            return Err(CliError::usage(
                "Error, --guided-min-cov / --guided-max-isoforms / --guided-max-reads-per-locus must be >= 1".to_string(),
            ));
        }
        if miniprot_max_intron < 1_000 {
            return Err(CliError::usage(
                "Error, --miniprot-max-intron must be >= 1000".to_string(),
            ));
        }
        if unrec_min_contig < 60 {
            return Err(CliError::usage(
                "Error, --unrec-min-contig must be >= 60".to_string(),
            ));
        }
        if miniprot_min_contig < 30 {
            return Err(CliError::usage(
                "Error, --miniprot-min-contig must be >= 30".to_string(),
            ));
        }
        if !guided_ref_weight.is_finite() || guided_ref_weight < 0.0 {
            return Err(CliError::usage(
                "Error, --guided-ref-weight must be >= 0".to_string(),
            ));
        }
        if guided_witness_cov < 1 {
            return Err(CliError::usage(
                "Error, --guided-witness-cov must be >= 1".to_string(),
            ));
        }
        if !miniprot_keep_frac.is_finite() || !(0.0..=1.0).contains(&miniprot_keep_frac) {
            return Err(CliError::usage(
                "Error, --miniprot-keep-frac must be in 0..=1".to_string(),
            ));
        }
    }
    let gap_close_spades = if ref_path.is_some() {
        false
    } else {
        gap_close_spades
    };
    let graph_clean_rnaspades = if ref_path.is_some() {
        false
    } else {
        graph_clean_rnaspades
    };
    let stitch = if ref_path.is_some() { false } else { stitch };

    Ok(OhoutransArgs {
        ref_path,
        gff,
        ref_gene_map,
        miniprot,
        miniprot_bin,
        miniprot_bin_explicit,
        miniprot_max_intron,
        miniprot_min_contig,
        miniprot_keep_frac,
        unrec_rescue,
        unrec_min_contig,
        guided_seed_k,
        guided_min_anchors,
        guided_contig_recruit,
        guided_contig_bridge,
        guided_contig_min_anchors,
        guided_read_min_anchors,
        guided_min_margin,
        guided_cluster_tol,
        guided_protein_k,
        guided_local_k,
        guided_min_cov,
        guided_max_isoforms,
        guided_max_reads_per_locus,
        guided_contigs,
        guided_novel_in_main,
        novel_min_len,
        novel_max_main_overlap,
        guided_engine,
        guided_ref_weight,
        guided_witness_cov,
        seq_type,
        left,
        right,
        single,
        ss_lib_type,
        cpu,
        max_memory,
        output,
        kmer_size,
        min_contig_length,
        min_kmer_count,
        group_pairs_distance,
        no_normalize_reads,
        normalize_max_read_cov,
        inchworm_cpu,
        bfly_stack_mb,
        max_reads_per_graph,
        no_cleanup,
        orf,
        orf_min_aa,
        orf_complete_only,
        orf_longest_transcript,
        orf_polish,
        scratch,
        recursive,
        path_engine,
        gt_weights,
        gtasm_visited_walk,
        gtasm_bulge_dual,
        gtasm_pair_support,
        bfly_no_path_merging,
        bfly_empty_retry,
        gtasm_frag_merge,
        stitch,
        regroup,
        regroup_cov,
        regroup_reads,
        regroup_principal_min_len,
        regroup_principal_min_supp,
        multi_k,
        graph_clean_rnaspades,
        rtt_multi_kmer,
        weld_glue_factor,
        weld_min_glue,
        cluster_max_size,
        gap_close_spades,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn argv(extra: &[&str]) -> Vec<String> {
        let mut v: Vec<String> = [
            "--seqType",
            "fq",
            "--left",
            "l.fq",
            "--right",
            "r.fq",
            "--max_memory",
            "2G",
            "--output",
            "out",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        v.extend(extra.iter().map(|s| s.to_string()));
        v
    }

    #[test]
    fn scratch_defaults_to_none() {
        let a = parse_args(&argv(&[])).unwrap();
        assert_eq!(a.scratch, None);
    }

    /// 2026-09-04 转正: rtt-multi-kmer 默认开 + weld-min-glue 默认 auto（哨兵 0）。
    #[test]
    fn rtt_multi_kmer_and_weld_min_glue_promoted_defaults() {
        // 默认: rtt-multi-kmer 开, weld-min-glue = 0（auto, orchestrate 按读长 resolve）
        let a = parse_args(&argv(&[])).unwrap();
        assert!(a.rtt_multi_kmer);
        assert_eq!(a.weld_min_glue, 0);
        // 旧旗标保留为幂等兼容（不报 "do not understand option"）
        let a = parse_args(&argv(&["--rtt-multi-kmer"])).unwrap();
        assert!(a.rtt_multi_kmer);
        // --no-rtt-multi-kmer 回退原版单值语义
        let a = parse_args(&argv(&["--no-rtt-multi-kmer"])).unwrap();
        assert!(!a.rtt_multi_kmer);
        // 显式 weld-min-glue 覆盖 auto（含显式 2 = 原版）
        let a = parse_args(&argv(&["--weld-min-glue", "1"])).unwrap();
        assert_eq!(a.weld_min_glue, 1);
        let a = parse_args(&argv(&["--weld-min-glue", "2"])).unwrap();
        assert_eq!(a.weld_min_glue, 2);
    }

    #[test]
    fn regroup_flags_default_on_and_parse() {
        // 2026-10-29 转正: 默认开（组装+去冗余一条链）, cov 0.7, 截断门
        // 500/10; 默认 supp 10>0 → reads 通道随默认链隐含开启
        let a = parse_args(&argv(&[])).unwrap();
        assert!(a.regroup);
        assert!(a.regroup_reads);
        assert!((a.regroup_cov - 0.7).abs() < 1e-6);
        assert_eq!(a.regroup_principal_min_len, 500);
        assert_eq!(a.regroup_principal_min_supp, 10);
        // --no-regroup 回退: 整链关闭（零副作用, reads 通道不隐含）
        let a = parse_args(&argv(&["--no-regroup"])).unwrap();
        assert!(!a.regroup);
        assert!(!a.regroup_reads);
        // 旧旗标幂等兼容（默认开后无操作）+ 显式 cov
        let a = parse_args(&argv(&["--regroup", "--regroup-cov", "0.5"])).unwrap();
        assert!(a.regroup);
        assert!((a.regroup_cov - 0.5).abs() < 1e-6);
        // --regroup-reads 幂等（默认链已含 reads 通道）
        let a = parse_args(&argv(&["--regroup-reads"])).unwrap();
        assert!(a.regroup);
        assert!(a.regroup_reads);
        // 值域外 → usage 报错（默认开链下裸 cov 旗标也按生效校验）
        assert!(parse_args(&argv(&["--regroup", "--regroup-cov", "1.5"])).is_err());
        // --no-regroup 与任何显式开启旗标互斥（防歧义）
        assert!(parse_args(&argv(&["--no-regroup", "--regroup"])).is_err());
        assert!(parse_args(&argv(&["--no-regroup", "--regroup-reads"])).is_err());
        assert!(parse_args(&argv(&["--no-regroup", "--principal-min-supp", "5"])).is_err());
        // 显式 0 截断门不算开启 → 与 --no-regroup 不冲突
        let a = parse_args(&argv(&["--no-regroup", "--principal-min-supp", "0"])).unwrap();
        assert!(!a.regroup);
        assert!(!a.regroup_reads);
    }

    #[test]
    fn principal_gates_parse_and_implications() {
        // --regroup 下显式解析（旗标幂等）
        let a = parse_args(&argv(&[
            "--regroup",
            "--principal-min-len",
            "300",
            "--principal-min-supp",
            "5",
        ]))
        .unwrap();
        assert_eq!(a.regroup_principal_min_len, 300);
        assert_eq!(a.regroup_principal_min_supp, 5);
        assert!(
            a.regroup_reads,
            "min-supp>0 一律隐含 reads 通道（票数来源）"
        );
        // 转正默认链: 裸 argv = regroup + reads + 500/10
        let a = parse_args(&argv(&[])).unwrap();
        assert!(a.regroup);
        assert!(a.regroup_reads, "默认 supp=10 隐含 --regroup-reads");
        assert_eq!(a.regroup_principal_min_len, 500);
        assert_eq!(a.regroup_principal_min_supp, 10);
        // --principal-min-supp 单独给出 → 隐含 --regroup-reads（regroup 默认已开）
        let a = parse_args(&argv(&["--principal-min-supp", "3"])).unwrap();
        assert!(a.regroup);
        assert!(a.regroup_reads);
        assert_eq!(a.regroup_principal_min_supp, 3);
        // opt-out 截断门: 显式 0/0 关回（分组照旧, 支持度代表关, 不扫 reads）
        let a = parse_args(&argv(&[
            "--principal-min-len",
            "0",
            "--principal-min-supp",
            "0",
        ]))
        .unwrap();
        assert!(a.regroup);
        assert!(!a.regroup_reads, "supp=0 不隐含 reads");
        assert_eq!(a.regroup_principal_min_len, 0);
        assert_eq!(a.regroup_principal_min_supp, 0);
        // --no-regroup 时 min-len 只警告不报错（沿 --regroup-cov 先例）
        let a = parse_args(&argv(&["--no-regroup", "--principal-min-len", "300"])).unwrap();
        assert!(!a.regroup);
        assert_eq!(a.regroup_principal_min_len, 300);
        // 非法值 → usage 报错
        assert!(parse_args(&argv(&["--regroup", "--principal-min-len", "abc"])).is_err());
        assert!(parse_args(&argv(&["--regroup", "--principal-min-supp", "-1"])).is_err());
    }

    #[test]
    fn gap_close_spades_flag_and_se_downgrade() {
        // 默认关
        let a = parse_args(&argv(&[])).unwrap();
        assert!(!a.gap_close_spades);
        // PE + flag → 开
        let a = parse_args(&argv(&["--gap-close-spades"])).unwrap();
        assert!(a.gap_close_spades);
        // 单端 + flag → 警告并置关（SPAdes "no paired-end libraries" 语义）
        let se: Vec<String> = [
            "--seqType",
            "fq",
            "--single",
            "s.fq",
            "--max_memory",
            "2G",
            "--output",
            "out",
            "--gap-close-spades",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        let a = parse_args(&se).unwrap();
        assert!(!a.gap_close_spades);
    }

    #[test]
    fn scratch_parses_dir() {
        let a = parse_args(&argv(&["--scratch", "/tmp/scratch"])).unwrap();
        assert_eq!(a.scratch, Some(PathBuf::from("/tmp/scratch")));
    }

    #[test]
    fn path_engine_defaults_classic() {
        let a = parse_args(&argv(&[])).unwrap();
        assert_eq!(a.path_engine, PathEngine::Classic);
        assert_eq!(a.gt_weights, None);
    }

    #[test]
    fn path_engine_gtasm_requires_weights() {
        // gtasm 无 --gt-weights → 报错
        assert!(parse_args(&argv(&["--path-engine", "gtasm"])).is_err());
        // 带上权重 → 通过
        let a = parse_args(&argv(&[
            "--path-engine",
            "gtasm",
            "--gt-weights",
            "/tmp/m.gtw",
        ]))
        .unwrap();
        assert_eq!(a.path_engine, PathEngine::Gtasm);
        assert_eq!(a.gt_weights, Some(PathBuf::from("/tmp/m.gtw")));
        // 非法值 → 报错
        assert!(parse_args(&argv(&["--path-engine", "xgb"])).is_err());
        // classic + 权重 → 通过（忽略并警告）
        let a = parse_args(&argv(&["--gt-weights", "/tmp/m.gtw"])).unwrap();
        assert_eq!(a.path_engine, PathEngine::Classic);
    }

    #[test]
    fn gtasm_visited_walk_defaults_on() {
        // 默认开（gtasm 与 classic 皆然——字段恒有值, 仅 gtasm 引擎消费）
        let a = parse_args(&argv(&[
            "--path-engine",
            "gtasm",
            "--gt-weights",
            "/tmp/m.gtw",
        ]))
        .unwrap();
        assert!(a.gtasm_visited_walk);
        // --no-gtasm-visited-walk → 回退原型语义
        let a = parse_args(&argv(&[
            "--path-engine",
            "gtasm",
            "--gt-weights",
            "/tmp/m.gtw",
            "--no-gtasm-visited-walk",
        ]))
        .unwrap();
        assert!(!a.gtasm_visited_walk);
        // classic + 关闭旗标 → 通过（忽略并警告, 沿 --gt-weights 先例）
        let a = parse_args(&argv(&["--no-gtasm-visited-walk"])).unwrap();
        assert!(!a.gtasm_visited_walk);
    }

    #[test]
    fn gtasm_bulge_dual_flag() {
        // 默认关; --gtasm-bulge-dual 开; 非 gtasm 引擎给旗标 → 通过（忽略并警告）
        let a = parse_args(&argv(&[
            "--path-engine",
            "gtasm",
            "--gt-weights",
            "/tmp/m.gtw",
        ]))
        .unwrap();
        assert!(!a.gtasm_bulge_dual);
        let a = parse_args(&argv(&[
            "--path-engine",
            "gtasm",
            "--gt-weights",
            "/tmp/m.gtw",
            "--gtasm-bulge-dual",
        ]))
        .unwrap();
        assert!(a.gtasm_bulge_dual);
        let a = parse_args(&argv(&["--gtasm-bulge-dual"])).unwrap();
        assert!(a.gtasm_bulge_dual); // 字段恒有值, 仅 gtasm 引擎消费
    }

    #[test]
    fn gtasm_pair_support_flag() {
        // 默认关; --gtasm-pair-support 开; 非 gtasm 引擎给旗标 → 通过（忽略并警告）
        let a = parse_args(&argv(&[
            "--path-engine",
            "gtasm",
            "--gt-weights",
            "/tmp/m.gtw",
        ]))
        .unwrap();
        assert!(!a.gtasm_pair_support);
        let a = parse_args(&argv(&[
            "--path-engine",
            "gtasm",
            "--gt-weights",
            "/tmp/m.gtw",
            "--gtasm-pair-support",
        ]))
        .unwrap();
        assert!(a.gtasm_pair_support);
        let a = parse_args(&argv(&["--gtasm-pair-support"])).unwrap();
        assert!(a.gtasm_pair_support);
    }

    #[test]
    fn gtasm_frag_merge_flag() {
        // 默认关; --gtasm-frag-merge 开; 非 gtasm 引擎给旗标 → 通过（忽略并警告）
        let a = parse_args(&argv(&[
            "--path-engine",
            "gtasm",
            "--gt-weights",
            "/tmp/m.gtw",
        ]))
        .unwrap();
        assert!(!a.gtasm_frag_merge);
        let a = parse_args(&argv(&[
            "--path-engine",
            "gtasm",
            "--gt-weights",
            "/tmp/m.gtw",
            "--gtasm-frag-merge",
        ]))
        .unwrap();
        assert!(a.gtasm_frag_merge);
        let a = parse_args(&argv(&["--gtasm-frag-merge"])).unwrap();
        assert!(a.gtasm_frag_merge); // 字段恒有值, 仅 gtasm 引擎消费
    }

    #[test]
    fn path_engine_rnaspades_parse() {
        // rnaspades 无需额外 flag
        let a = parse_args(&argv(&["--path-engine", "rnaspades"])).unwrap();
        assert_eq!(a.path_engine, PathEngine::RnaSpades);
        // 与 --recursive 互斥（沿 gtasm 先例）
        assert!(parse_args(&argv(&["--path-engine", "rnaspades", "--recursive"])).is_err());
        // rnaspades + 权重 → 通过（忽略并警告）
        let a = parse_args(&argv(&[
            "--path-engine",
            "rnaspades",
            "--gt-weights",
            "/tmp/m.gtw",
        ]))
        .unwrap();
        assert_eq!(a.path_engine, PathEngine::RnaSpades);
    }

    #[test]
    fn multi_k_defaults_to_auto() {
        // 缺省（无任何相关 flag）= --multi-k auto（2026-08-30 转正）
        let a = parse_args(&argv(&[])).unwrap();
        assert_eq!(a.multi_k, Some(MultiK::Auto));
    }

    #[test]
    fn no_multi_k_forces_single_k() {
        // --no-multi-k → 单 k classic（k = --KMER_SIZE 值, 默认 25）
        let a = parse_args(&argv(&["--no-multi-k"])).unwrap();
        assert_eq!(a.multi_k, None);
        assert_eq!(a.kmer_size, 25);
        // --no-multi-k + --KMER_SIZE → 单 k 取给定值, 无警告
        let a = parse_args(&argv(&["--no-multi-k", "--KMER_SIZE", "31"])).unwrap();
        assert_eq!(a.multi_k, None);
        assert_eq!(a.kmer_size, 31);
        // 与显式 --multi-k 同给 = 矛盾 → usage 报错
        assert!(parse_args(&argv(&["--no-multi-k", "--multi-k", "auto"])).is_err());
        assert!(parse_args(&argv(&["--no-multi-k", "--multi-k", "21,25"])).is_err());
    }

    #[test]
    fn kmer_size_alone_implicit_single_k_with_warning() {
        // 单独 --KMER_SIZE → 隐式单 k（既有互斥只挡显式 --multi-k 组合）
        let a = parse_args(&argv(&["--KMER_SIZE", "31"])).unwrap();
        assert_eq!(a.multi_k, None);
        assert_eq!(a.kmer_size, 31);
        assert!(parse_args(&argv(&["__KMER_SIZE", "31"]))
            .unwrap()
            .multi_k
            .is_none());
        // 警告文案（resolve_multi_k 纯函数断言）: 提示可用 --multi-k
        let (mk, warns) =
            resolve_multi_k(None, false, true, 31, PathEngine::Classic, false).unwrap();
        assert_eq!(mk, None);
        assert_eq!(warns.len(), 1);
        assert!(
            warns[0].starts_with("WARNING") && warns[0].contains("--multi-k"),
            "{}",
            warns[0]
        );
    }

    #[test]
    fn gtasm_engine_special_case() {
        // gtasm + 未显式 --multi-k → 强制单 k + 回退警告
        let a = parse_args(&argv(&[
            "--path-engine",
            "gtasm",
            "--gt-weights",
            "/tmp/m.gtw",
        ]))
        .unwrap();
        assert_eq!(a.multi_k, None);
        let (mk, warns) =
            resolve_multi_k(None, false, false, 25, PathEngine::Gtasm, false).unwrap();
        assert_eq!(mk, None);
        assert!(
            warns
                .iter()
                .any(|w| w.contains("gtasm") && w.contains("回退")),
            "{warns:?}"
        );
        // 显式 --multi-k + gtasm → 允许 + 未验证警告
        let a = parse_args(&argv(&[
            "--path-engine",
            "gtasm",
            "--gt-weights",
            "/tmp/m.gtw",
            "--multi-k",
            "29,37",
        ]))
        .unwrap();
        assert_eq!(a.multi_k, Some(MultiK::List(vec![29, 37])));
        let (mk, warns) = resolve_multi_k(
            Some(MultiK::Auto),
            false,
            false,
            25,
            PathEngine::Gtasm,
            false,
        )
        .unwrap();
        assert_eq!(mk, Some(MultiK::Auto));
        assert!(
            warns
                .iter()
                .any(|w| w.contains("gtasm") && w.contains("未验证")),
            "{warns:?}"
        );
        // classic / rnaspades 引擎不受此限: 缺省仍 auto
        let a = parse_args(&argv(&["--path-engine", "rnaspades"])).unwrap();
        assert_eq!(a.multi_k, Some(MultiK::Auto));
        // gtasm + --no-multi-k → 单 k 无警告（用户显式选择, 非回退）
        let (mk, warns) = resolve_multi_k(None, true, false, 25, PathEngine::Gtasm, false).unwrap();
        assert_eq!(mk, None);
        assert!(warns.is_empty());
    }

    #[test]
    fn recursive_default_downgrades_to_single_k() {
        // --recursive 未显式 --multi-k → 回退单 k（不报错, 保既有用法）;
        // 显式组合仍是报错（见 multi_k_mutex_with_kmer_size_and_recursive）
        let a = parse_args(&argv(&["--recursive"])).unwrap();
        assert_eq!(a.multi_k, None);
        let (_, warns) =
            resolve_multi_k(None, false, false, 25, PathEngine::Classic, true).unwrap();
        assert_eq!(warns.len(), 1);
        assert!(warns[0].contains("--recursive"), "{}", warns[0]);
    }

    #[test]
    fn multi_k_auto_and_list_parse() {
        let a = parse_args(&argv(&["--multi-k", "auto"])).unwrap();
        assert_eq!(a.multi_k, Some(MultiK::Auto));
        let a = parse_args(&argv(&["--multi-k", "21,25,29"])).unwrap();
        assert_eq!(a.multi_k, Some(MultiK::List(vec![21, 25, 29])));
        // 单元素列表合法（退化为该 k 的单轮）
        let a = parse_args(&argv(&["--multi-k", "29"])).unwrap();
        assert_eq!(a.multi_k, Some(MultiK::List(vec![29])));
    }

    #[test]
    fn multi_k_list_validation() {
        // 越界: <15 或 >63 报错（u128 支持域 [15,63]; 33 扩容后合法）
        assert!(parse_args(&argv(&["--multi-k", "14,25"])).is_err());
        assert!(parse_args(&argv(&["--multi-k", "25,128"])).is_err());
        assert!(parse_args(&argv(&["--multi-k", "15,32"])).is_ok());
        assert!(parse_args(&argv(&["--multi-k", "15,127"])).is_ok());
        // RL=76 公式原值 [29,37] 作为显式列表合法（扩容动机）
        assert!(parse_args(&argv(&["--multi-k", "29,37"])).is_ok());
        // 非数字 / 空段
        assert!(parse_args(&argv(&["--multi-k", "x"])).is_err());
        assert!(parse_args(&argv(&["--multi-k", "21,,25"])).is_err());
        // 非递升 / 重复
        assert!(parse_args(&argv(&["--multi-k", "25,21"])).is_err());
        assert!(parse_args(&argv(&["--multi-k", "25,25"])).is_err());
    }

    #[test]
    fn multi_k_mutex_with_kmer_size_and_recursive() {
        // 与 --KMER_SIZE（含原版别名 __KMER_SIZE）同给 → 报错
        assert!(parse_args(&argv(&["--multi-k", "auto", "--KMER_SIZE", "25"])).is_err());
        assert!(parse_args(&argv(&["--multi-k", "21,25", "__KMER_SIZE", "25"])).is_err());
        // 与 --recursive 同给 → 报错（auto / list 同规则）
        assert!(parse_args(&argv(&["--multi-k", "auto", "--recursive"])).is_err());
        assert!(parse_args(&argv(&["--multi-k", "21,25", "--recursive"])).is_err());
        // 单独 --recursive / 单独 --multi-k 均不受影响
        assert!(parse_args(&argv(&["--recursive"])).is_ok());
        assert!(parse_args(&argv(&["--multi-k", "21,25"])).is_ok());
    }

    #[test]
    fn max_memory_error_message_clean_and_strict() {
        let a = parse_args(&argv(&[])).unwrap();
        assert_eq!(a.max_memory, 2 * 1024 * 1024 * 1024);
        for bad in [
            "0G",
            "0g",
            "1.5G",
            "10M",
            "G",
            "-4G",
            "18446744073709551615G",
        ] {
            let mut v = argv(&[]);
            let pos = v.iter().position(|x| x == "--max_memory").unwrap();
            v[pos + 1] = bad.to_string();
            let e = parse_args(&v).unwrap_err();
            assert!(e.usage, "max_memory {bad} must be rejected");
            assert!(
                !e.msg.to_lowercase().contains("jellyfish"),
                "no legacy tool name in error: {}",
                e.msg
            );
            assert!(e.msg.contains(bad), "error echoes bad value: {}", e.msg);
            assert!(
                e.msg.contains("32G"),
                "error gives valid example: {}",
                e.msg
            );
        }
        assert_eq!(parse_max_memory("32g").unwrap(), 32 * 1024 * 1024 * 1024);
    }

    #[test]
    fn help_text_covers_defaults_and_no_jellyfish() {
        let h = help_text();
        for needle in [
            env!("CARGO_PKG_VERSION"),
            "--seqType",
            "--max_memory",
            "--scratch",
            "--multi-k",
            "15..=127",
            "--no-multi-k",
            "--KMER_SIZE",
            "--no-regroup",
            "--principal-min-len",
            "--principal-min-supp",
            "sample.ohoutrans.principal.fa",
            "sample.ohoutrans.fasta",
            "--version",
        ] {
            assert!(h.contains(needle), "help missing {needle}");
        }
        assert!(!h.to_lowercase().contains("jellyfish"));
    }
}

#[cfg(test)]
mod contig_bridge_tests {
    use super::*;

    fn parse_with(extra: &[&str]) -> Result<OhoutransArgs, CliError> {
        let base = [
            "--seqType",
            "fq",
            "--left",
            "r1.fq",
            "--right",
            "r2.fq",
            "--max_memory",
            "16G",
            "--output",
            "out",
            "--ref",
            "ref.fa",
        ];
        let argv: Vec<String> = base
            .iter()
            .chain(extra.iter())
            .map(|s| s.to_string())
            .collect();
        parse_args(&argv)
    }

    #[test]
    fn contig_bridge_parse_modes_and_conflicts() {
        assert_eq!(
            parse_with(&[]).unwrap().guided_contig_bridge,
            ContigRecruitMode::Auto
        );
        assert_eq!(
            parse_with(&["--contig-bridge", "on"])
                .unwrap()
                .guided_contig_bridge,
            ContigRecruitMode::On
        );
        assert_eq!(
            parse_with(&["--contig-bridge", "off"])
                .unwrap()
                .guided_contig_bridge,
            ContigRecruitMode::Off
        );
        assert_eq!(
            parse_with(&["--no-contig-bridge"])
                .unwrap()
                .guided_contig_bridge,
            ContigRecruitMode::Off
        );
        assert!(parse_with(&["--contig-bridge", "bad"]).is_err());
        assert!(parse_with(&["--contig-bridge", "on", "--no-contig-bridge"]).is_err());
    }

    #[test]
    fn contig_bridge_help_documents_auto() {
        let h = help_text();
        assert!(h.contains("--contig-bridge"));
        assert!(h.contains("--no-contig-bridge"));
    }
}

#[cfg(test)]
mod contig_novel_tests {
    use super::*;

    fn parse_with(extra: &[&str]) -> Result<OhoutransArgs, CliError> {
        let base = [
            "--seqType",
            "fq",
            "--left",
            "r1.fq",
            "--right",
            "r2.fq",
            "--max_memory",
            "16G",
            "--output",
            "out",
            "--ref",
            "ref.fa",
        ];
        let argv: Vec<String> = base
            .iter()
            .chain(extra.iter())
            .map(|s| s.to_string())
            .collect();
        parse_args(&argv)
    }

    #[test]
    fn contig_novel_modes_and_default_length() {
        let d = parse_with(&[]).unwrap();
        assert_eq!(d.guided_novel_in_main, ContigRecruitMode::On);
        assert_eq!(d.novel_min_len, 600);
        assert!((d.novel_max_main_overlap - 0.3).abs() < 1e-12);

        let auto_m = parse_with(&["--contig-novel", "auto"]).unwrap();
        assert_eq!(auto_m.guided_novel_in_main, ContigRecruitMode::Auto);
        assert!(auto_m.novel_min_len == 600 && (auto_m.novel_max_main_overlap - 0.3).abs() < 1e-12);

        let on = parse_with(&["--contig-novel", "on"]).unwrap();
        assert_eq!(on.guided_novel_in_main, ContigRecruitMode::On);
        assert_eq!(on.novel_min_len, 600);

        let off = parse_with(&["--contig-novel", "off"]).unwrap();
        assert_eq!(off.guided_novel_in_main, ContigRecruitMode::Off);
        assert_eq!(
            parse_with(&["--no-contig-novel"])
                .unwrap()
                .guided_novel_in_main,
            ContigRecruitMode::Off
        );

        let custom = parse_with(&["--contig-novel", "auto", "--novel-min-len", "750"]).unwrap();
        assert_eq!(custom.novel_min_len, 750);
        let zero = parse_with(&["--contig-novel", "on", "--novel-min-len", "0"]).unwrap();
        assert_eq!(zero.novel_min_len, 0);
    }

    #[test]
    fn legacy_include_novel_backwards_compatible() {
        let legacy = parse_with(&["--guided-include-novel"]).unwrap();
        assert_eq!(legacy.guided_novel_in_main, ContigRecruitMode::On);
        assert_eq!(
            legacy.novel_min_len, 0,
            "旧旗标未指定 --novel-min-len 时保持全量并入"
        );
        assert!(
            (legacy.novel_max_main_overlap - 1.0).abs() < 1e-12,
            "旧旗标未指定重叠上限时保持关闭过滤"
        );

        let explicit_len = parse_with(&[
            "--guided-include-novel",
            "--novel-min-len",
            "500",
            "--novel-max-main-overlap",
            "0.4",
        ])
        .unwrap();
        assert_eq!(explicit_len.guided_novel_in_main, ContigRecruitMode::On);
        assert_eq!(explicit_len.novel_min_len, 500);
        assert!((explicit_len.novel_max_main_overlap - 0.4).abs() < 1e-12);

        assert!(parse_with(&["--guided-include-novel", "--contig-novel", "on"]).is_ok());
    }

    #[test]
    fn contig_novel_invalid_and_conflicts() {
        assert!(parse_with(&["--contig-novel", "bad"]).is_err());
        assert!(parse_with(&["--contig-novel", "on", "--no-contig-novel"]).is_err());
        assert!(parse_with(&["--guided-include-novel", "--no-contig-novel"]).is_err());
        assert!(parse_with(&["--guided-include-novel", "--contig-novel", "off"]).is_err());
        assert!(parse_with(&["--guided-include-novel", "--contig-novel", "auto"]).is_err());
        assert!(parse_with(&["--novel-min-len", "-5"]).is_err());
        assert!(parse_with(&["--novel-max-main-overlap", "-0.1"]).is_err());
        assert!(parse_with(&["--novel-max-main-overlap", "1.2"]).is_err());
        assert!(parse_with(&["--novel-max-main-overlap", "nan"]).is_err());
    }

    #[test]
    fn classic_denovo_ignores_contig_novel_with_warning() {
        let argv = vec![
            "--seqType".to_string(),
            "fq".to_string(),
            "--left".to_string(),
            "r1.fq".to_string(),
            "--right".to_string(),
            "r2.fq".to_string(),
            "--max_memory".to_string(),
            "16G".to_string(),
            "--output".to_string(),
            "out".to_string(),
            "--contig-novel".to_string(),
            "on".to_string(),
            "--novel-min-len".to_string(),
            "700".to_string(),
        ];
        let a = parse_args(&argv).unwrap();
        assert!(a.ref_path.is_none());
    }

    #[test]
    fn contig_novel_help_documents_flags() {
        let h = help_text();
        assert!(h.contains("--contig-novel"));
        assert!(h.contains("--no-contig-novel"));
        assert!(h.contains("--novel-min-len"));
        assert!(h.contains("--novel-max-main-overlap"));
        assert!(h.contains("--guided-include-novel"));
    }

    #[test]
    fn orf_flags_defaults_and_parse() {
        let a = parse_with(&[]).unwrap();
        assert!(a.orf);
        assert_eq!(a.orf_min_aa, 100);
        assert!(!a.orf_complete_only);
        let a = parse_with(&["--no-orf"]).unwrap();
        assert!(!a.orf);
        let a = parse_with(&["--orf-min-aa", "50", "--orf-complete-only"]).unwrap();
        assert_eq!(a.orf_min_aa, 50);
        assert!(a.orf_complete_only);
        assert!(parse_with(&["--no-orf", "--orf"]).is_err());
        assert!(parse_with(&["--orf-min-aa", "0"]).is_err());
        let h = help_text();
        assert!(h.contains("--no-orf"));
        assert!(h.contains("--orf-min-aa"));
        assert!(h.contains("--orf-complete-only"));
    }
}
