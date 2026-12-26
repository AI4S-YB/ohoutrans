//! DigiNorm 编排 — insilico_read_normalization.pl 的 together 模式镜像:
//! fq→fa（名字规范 + SS 'R' 端 revcomp）→ 计数（dump -L 2 语义）→ 双端 stats → merge → nbkc 选择
//! → 按名单扫描原始文件抽取记录（原格式原样写出）。
//!
//! 原版管线（v2.15.2，行号对照）: prep L318-368/L660-719（fq 走 `seqtk-trinity seq -A -R <1|2> [-r]`，
//! fa 走 `cat`——**名字已规范假定，不过 seqtk**; SS 端类型恰为 "R" 时 fa 走 revcomp_fasta.pl），
//! both.fa = `cat left.fa right.fa` L350; jellyfish count [--canonical] + `dump -L 2` L588-654;
//! fastaToKmerCoverageStats per-side L816-898 + `sort -k1,1`; PE merge L950-985
//! （nbkc_merge_left_right_stats.pl --sorted）; nbkc_normalize.pl（srand(12345)）选名单;
//! 抽取 L505-584（Fastq_reader/Fasta_reader.pm 逐记录，命中原样写出）;
//! 输出命名 L398-410 + left/right/single.norm.{fq,fa} 便捷名 L442-453（原版为 symlink，此处硬链接）。
//!
//! SS_lib_type 语义（读原版确认，与任务稿的假设不同处以源码为准）:
//! - 空 = DS（jellyfish --canonical + stats --DS）;
//! - 单端 'R' 在 L200-202 被改写为 'F'（"just treat it as F ... waste of time"）→ **单端恒不 revcomp**;
//! - PE 按 `split(//, $SS_lib_type)` 逐字符: 'RF' → left='R' → **left revcomp**;
//!   'FR' → right='R' → **right revcomp**（不是"无 revcomp"!）。
//!
//! **SS 模式 stats 阶段恒 canonical**（两处源码互证）:
//! - fastaToKmerCoverageStats.cpp:75 `bool is_DS = (! args.isArgSet("--SS"))` → DS 是默认;
//! - insilico_read_normalization.pl:838 只在**非** SS 时追加 ` --DS `、从不传 `--SS`
//!   → stats 工具的 is_DS 恒真，与 SS_lib_type 无关。
//!
//! 故 SS 链路是: jellyfish 无 --canonical 计数（literal 键）→ dump -L 过滤（literal 计数）→
//! fastaToKmerCoverageStats 以 DS 装载 dump（KmerCounter.cpp:476-487 add_kmer: 键 canonical 化 +
//! `_kmer_counter[kmer_val] += count` 求和）→ canonical 键查询。SS_lib_type 只影响计数阶段，
//! 触发场景: SS F PE 左右端互补（典型 dUTP 文库）与单端混链输入。
//!
//! 双次文本往返是本模块的关键保真点（T4 审查 Important）:
//! 1. stats → StatsRow: mean/stdev 经 `format_g6 → parse::<f64>()`（镜像 stats TSV 落盘再被
//!    nbkc/merge 脚本数值化解析; 直接 f32 as f64 会在 CV/ratio 边界分歧）。median 是整数文本 → 精确直转。
//! 2. PE merge → StatsRow: MergedRow 的 %.1f 字符串再 parse 回 f64（镜像 pairs.stats 落盘文本）。

use std::io::Read;
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use ohoutrans_common::error::CommonError;
use rustc_hash::FxHashMap;
use ohoutrans_common::io_util::open_maybe_gz;
use ohoutrans_common::kmer::{KmerId, RollingKey};

use crate::counter::CountMap;
use crate::coverage_stats::{
    coverage_stats_rows_compact_of, sort_compact_stats_rows, CompactStatsRow, CompactStatsRows,
};
#[cfg(test)]
use crate::coverage_stats::{coverage_stats_rows_of, CoverageStatsRow};
use crate::drand48::Drand48;
#[cfg(test)]
use crate::nbkc::{merge_pairs, MergedRow, NbkcParams, StatsRow};
use crate::read_names::{core_read_name, fq_records_to_fa, ReadType};

/// together 模式参数（默认值 = 原版默认: KMER_SIZE 25、MIN_KMER_COV_CONST 2 "DO NOT CHANGE"、
/// max_cov 由 CLI 必填、min_cov 0→本 CLI 取 1、max_CV 10000）。
#[derive(Debug, Clone)]
pub struct DigiNormParams {
    pub k: usize,
    /// jellyfish `dump -L`（原版 L45 固定 2）: 计数 < 2 的 kmer 不进查表（查表侧缺失按 1）。
    pub min_kmer_cov_const: u32,
    pub max_cov: f64,
    pub min_cov: f64,
    pub max_cv: f64,
    /// SS 'R' 端 revcomp（PE: left 对应 'RF'; 单端原版恒 false，见模块文档）。
    pub ss_revcomp_left: bool,
    /// PE 'FR' → right revcomp。
    pub ss_revcomp_right: bool,
    /// 非 SS 即 true。只影响**计数阶段**（jellyfish --canonical）; stats 阶段恒 DS
    /// （见模块文档），SS 时由 stats_query_table 补 canonical 合并。
    pub ds: bool,
    /// fq 输入直接产出归一化 **fa**（从已 prep 的内存 fa 抽取选中记录,
    /// 跳过 norm.fq 全量物化与下游 fq→fa 往返; ohoutrans 默认开）。
    /// SS revcomp 已在 prep 内完成 → 下游 prep 不得再 revcomp（编排层负责）。
    /// 库默认 false（保持原版行为: 原格式 fq 抽取写出）。
    pub fa_direct: bool,
    /// fa_direct 时**额外**保留 norm.fq（ohoutrans 的 --no_cleanup 语义;
    /// 原版 Trinity 恒把归一化 fq 留给用户, 此处默认不留——既定差异, 见 README）。
    pub keep_fq: bool,
}

impl Default for DigiNormParams {
    fn default() -> Self {
        DigiNormParams {
            k: 25,
            min_kmer_cov_const: 2,
            max_cov: 200.0,
            min_cov: 1.0,
            max_cv: 10000.0,
            ss_revcomp_left: false,
            ss_revcomp_right: false,
            ds: true,
            fa_direct: false,
            keep_fq: false,
        }
    }
}

/// 输入: 双端（left/right）或单端。格式（fq/fa）按扩展名或魔数嗅探，各文件
/// 与两侧须一致。多文件（逗号列表展开）：按列表序拼接成一个输入流，全部
/// 文件**一起**归一化（单一输出、单一 outdir——原版 prep_list_of_seqs 把
/// 每侧文件列表串成一个 left.fa/right.fa/single.fa，kmer 计数与选取都在
/// 合并流上做；输出 basename = 第一个文件名，多文件时加 `_ext_all_reads`，
/// insilico_read_normalization.pl L399）。
pub enum ReadsInput {
    Single(Vec<PathBuf>),
    Paired(Vec<PathBuf>, Vec<PathBuf>),
}

/// 一侧文件列表：按序读入拼接 + 逐文件格式判定（须全一致）。
fn read_side(paths: &[PathBuf]) -> Result<(Vec<u8>, SeqFormat), CommonError> {
    let mut data = Vec::new();
    let mut fmt_all: Option<SeqFormat> = None;
    for p in paths {
        let raw = read_input(p)?;
        let f = detect_format(p, &raw)?;
        match fmt_all {
            Some(f0) if f0 != f => {
                return Err(CommonError::FastqFormat(format!(
                    "Error, {} is {f0:?} but {} is {f:?}; seqType must agree",
                    paths[0].display(),
                    p.display()
                )))
            }
            _ => fmt_all = Some(f),
        }
        data.extend_from_slice(&raw);
    }
    Ok((data, fmt_all.unwrap()))
}

/// 输出 basename：第一个文件名；多文件时 `<first>_ext_all_reads`（L399）。
fn side_base_name(paths: &[PathBuf]) -> String {
    let first = paths[0]
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| "reads".to_string());
    if paths.len() == 1 {
        first
    } else {
        format!("{first}_ext_all_reads")
    }
}

/// 输出文件（长名，镜像原版 L398-410 的 `{basename}.normalized_K.._maxC.._minC.._maxCV..` 命名）。
/// 便捷名 `left.norm.*`/`right.norm.*`/`single.norm.*` 一并写出（硬链接同内容，见 [`run`]）。
/// `fmt` = 主产物实际格式（fa_direct 时 fq 输入的主产物是 fa）。
pub struct DigiNormOutputs {
    pub left: Option<PathBuf>,
    pub right: Option<PathBuf>,
    pub single: Option<PathBuf>,
    pub fmt: SeqFormat,
}

/// 输入序列格式。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SeqFormat {
    Fq,
    Fa,
}

/// 运行 together 模式 DigiNorm。out_dir 递归创建；返回各侧输出路径。
///
/// 单端走 ss_revcomp_left 作为该侧标志（库层通用性; 原版管线因 L200-202 的 'R'→'F'
/// 改写，单端实际恒为 false）。
pub fn run(
    params: &DigiNormParams,
    reads: &ReadsInput,
    out_dir: &Path,
) -> Result<DigiNormOutputs, CommonError> {
    std::fs::create_dir_all(out_dir)?;
    // DN_PROFILE=1 时分段计时（性能调优用, 不对外承诺格式）
    macro_rules! lap {
        ($tag:expr, $start:expr) => {
            if std::env::var_os("DN_PROFILE").is_some() {
                eprintln!("[dn] {}: {:?}", $tag, $start.elapsed());
            }
        };
    }
    let __t = std::time::Instant::now();
    match reads {
        ReadsInput::Paired(left_paths, right_paths) => {
            // 读写+prep 按侧串行（刀M9, 2026-09-06 内存战役）: 旧形态双侧
            // 解压并行 + 双侧 prep 并行使两侧 raw fq 缓冲（QM4 13.8GB）与
            // 两侧 fa 产物（7.4GB）全程并存 ≈ 21-24GB——diginorm 段最终
            // 约束; 串行峰值 = 在制侧 raw+fa + 已完成侧 fa ≈ 14GB。
            // 墙钟代价 ≈ 解压/转换串行 ~+50s（内存战役口径下换取）。
            // need_raw 判定提前到读右册之前——左册 raw 在不需要时先释放。
            let (left_raw, lf) = read_side(left_paths)?;
            let need_raw = !(params.fa_direct && lf == SeqFormat::Fq) || params.keep_fq;
            let left_fa = prep_side(&left_raw, lf, ReadType::R1, params.ss_revcomp_left)?;
            let left_raw = need_raw.then_some(left_raw);
            let (right_raw, rf) = read_side(right_paths)?;
            let fmt = if lf != rf {
                return Err(CommonError::FastqFormat(format!(
                    "Error, left is {lf:?} but right is {rf:?}; seqType must agree"
                )));
            } else {
                lf
            };
            let right_fa = prep_side(&right_raw, fmt, ReadType::R2, params.ss_revcomp_right)?;
            let right_raw = need_raw.then_some(right_raw);
            lap!("read_side", __t);
            lap!("prep_side", __t);
            // both.fa 拼接语义 → 两侧分别计数再合并（计数多重集等价: ds 路径
            // 键已 canonical, 非 ds 的 canonical_merge_sum 是线性计数相加——
            // 分侧合并 = 拼接合并; 省全量拷贝与一次性大分配）。
            // 侧计数串行（刀M7a, 2026-09-06 内存战役）: 并行两侧时两套片表+
            // 折叠输出同时在场（片表 hashbrown pow2 容量浪费 ~2.2×/侧, QM4
            // 计数段棘轮实测 24.6GiB）; 串行下每侧独占 rayon 池, 总墙钟持平,
            // 峰值减半。语义不变——两侧表本就各自构建后 merge_other。
            let mut table = stats_query_table(&left_fa, params);
            table.merge_other(stats_query_table(&right_fa, params));
            lap!("stats_query_table", __t);
            let left_stats = sorted_stats_rows_compact(&left_fa, &table, params)?;
            let right_stats = sorted_stats_rows_compact(&right_fa, &table, params)?;
            lap!("sorted_stats_rows", __t);
            // 计数表此后无消费方（行选择/索引/抽取均不查表）——立即释放
            // （QM4 合并表 ~4.1GB; 刀M7b）
            drop(table);
            let index = {
                let left_names: &[u8] = left_stats.owned_names.as_deref().unwrap_or(&left_fa);
                let right_names: &[u8] = right_stats.owned_names.as_deref().unwrap_or(&right_fa);
                let merged = merge_pairs_compact(
                    &left_stats.rows,
                    left_names,
                    &right_stats.rows,
                    right_names,
                );
                lap!("merge_pairs", __t);
                let index = select_compact_index(
                    merged.len(),
                    merged.iter().map(|m| {
                        let names = if m.side == 0 { left_names } else { right_names };
                        let name = &names[m.core_off..m.core_off + m.core_len as usize];
                        (name, m.median, m.mean, m.stdev)
                    }),
                    params,
                )?;
                lap!("select_rows", __t);
                index
            };
            drop(left_stats);
            drop(right_stats);
            lap!("index_keys", __t);
            // 两侧输出并行（抽取+写盘, 各侧独立）
            let (l, r) = std::thread::scope(|s| {
                let hl = s.spawn(|| {
                    emit_side(
                        left_raw.as_deref(),
                        &left_fa,
                        fmt,
                        params,
                        &index,
                        SideOut {
                            dir: out_dir,
                            base: &side_base_name(left_paths),
                            side: "left",
                        },
                    )
                });
                let hr = s.spawn(|| {
                    emit_side(
                        right_raw.as_deref(),
                        &right_fa,
                        fmt,
                        params,
                        &index,
                        SideOut {
                            dir: out_dir,
                            base: &side_base_name(right_paths),
                            side: "right",
                        },
                    )
                });
                (hl.join().expect("emit left panic"), hr.join().expect("emit right panic"))
            });
            let (out_left, out_fmt) = l?;
            let (out_right, _) = r?;
            lap!("emit_side", __t);
            Ok(DigiNormOutputs {
                left: Some(out_left),
                right: Some(out_right),
                single: None,
                fmt: out_fmt,
            })
        }
        ReadsInput::Single(paths) => {
            let (raw, fmt) = read_side(paths)?;
            let fa = prep_side(&raw, fmt, ReadType::R1, params.ss_revcomp_left)?;
            // 同双侧: fa_direct+fq 且不 keep_fq 时 raw 提前释放
            let need_raw = !(params.fa_direct && fmt == SeqFormat::Fq) || params.keep_fq;
            let raw = need_raw.then_some(raw);
            let table = stats_query_table(&fa, params);
            let rows = sorted_stats_rows_compact(&fa, &table, params)?;
            drop(table); // 同双侧: 行阶段后无消费方（刀M7b）
            let index = {
                let names: &[u8] = rows.owned_names.as_deref().unwrap_or(&fa);
                select_compact_index(
                    rows.rows.len(),
                    rows.rows.iter().map(|r| {
                        let name = &names[r.acc_off..r.acc_off + r.acc_len as usize];
                        (name, r.median as f64, r.mean, r.stdev)
                    }),
                    params,
                )?
            };
            drop(rows); // emit 只用 index（刀M7b）
            let (out, out_fmt) = emit_side(
                raw.as_deref(),
                &fa,
                fmt,
                params,
                &index,
                SideOut {
                    dir: out_dir,
                    base: &side_base_name(paths),
                    side: "single",
                },
            )?;
            Ok(DigiNormOutputs {
                left: None,
                right: None,
                single: Some(out),
                fmt: out_fmt,
            })
        }
    }
}

/// 一侧输出（IO 优化）: `fa_direct` 且 fq 输入 → 从**内存中已 prep 的 fa**
/// 抽取选中记录直出 `.fa`（跳过 norm.fq 全量物化与下游 fq→fa 转换——
/// 名字规范/SS revcomp 在 prep 阶段已完成, 抽取产物与 fq→fa 往返逐字节一致）;
/// `keep_fq` 时额外再写一份原格式 fq（ohoutrans --no_cleanup 语义）。
/// 返回（主产物长名路径, 实际格式）。
///
/// `raw` 为 None = 调用方已按"fa_direct+fq 且不 keep_fq"判定提前释放
/// （该形态 emit 不读 raw; 需要 raw 的分支上 None 即编程错误）。
fn emit_side(
    raw: Option<&[u8]>,
    fa: &[u8],
    fmt: SeqFormat,
    params: &DigiNormParams,
    index: &NameSet,
    dst: SideOut<'_>,
) -> Result<(PathBuf, SeqFormat), CommonError> {
    if params.fa_direct && fmt == SeqFormat::Fq {
        let out = normalized_out_path(dst.dir, dst.base, SeqFormat::Fa, params);
        extract_to_file(fa, SeqFormat::Fa, index, &out)?;
        write_convenience(&out, dst.dir, dst.side, SeqFormat::Fa)?;
        if params.keep_fq {
            let fq = normalized_out_path(dst.dir, dst.base, SeqFormat::Fq, params);
            extract_to_file(
                raw.expect("keep_fq 形态 emit 需要 raw（need_raw 判定不一致）"),
                fmt,
                index,
                &fq,
            )?;
            write_convenience(&fq, dst.dir, dst.side, SeqFormat::Fq)?;
        }
        Ok((out, SeqFormat::Fa))
    } else {
        let out = normalized_out_path(dst.dir, dst.base, fmt, params);
        extract_to_file(
            raw.expect("非 fa_direct+fq 形态 emit 需要 raw（need_raw 判定不一致）"),
            fmt,
            index,
            &out,
        )?;
        write_convenience(&out, dst.dir, dst.side, fmt)?;
        Ok((out, fmt))
    }
}

/// emit_side 的输出位置三元组（out_dir / basename / 侧名）。
struct SideOut<'a> {
    dir: &'a Path,
    base: &'a str,
    side: &'a str,
}

// ---------------------------------------------------------------- 读入与格式

/// 读原始输入（gzip 魔数嗅探透明解压——原版经 FIFO+gunzip 等价）。
fn read_input(path: &Path) -> Result<Vec<u8>, CommonError> {
    let mut data = Vec::new();
    open_maybe_gz(path)?.read_to_end(&mut data)?;
    Ok(data)
}

/// 格式判定: 优先扩展名（.gz 先剥再判），否则按首个非空行首字节嗅探（'@'→fq, '>'→fa）。
fn detect_format(path: &Path, data: &[u8]) -> Result<SeqFormat, CommonError> {
    let mut name = path
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    if let Some(stem) = name.strip_suffix(".gz") {
        name = stem.to_string();
    }
    match name.rsplit('.').next() {
        Some("fa" | "fasta" | "fna") => return Ok(SeqFormat::Fa),
        Some("fq" | "fastq") => return Ok(SeqFormat::Fq),
        _ => {}
    }
    let first = data
        .split(|&b| b == b'\n')
        .find(|l| !l.is_empty())
        .and_then(|l| l.first())
        .copied();
    match first {
        Some(b'@') => Ok(SeqFormat::Fq),
        Some(b'>') => Ok(SeqFormat::Fa),
        other => Err(CommonError::FastqFormat(format!(
            "Error, cannot determine seqType (fq or fa) for {}: first byte {:?} not '@' or '>'",
            path.display(),
            other
        ))),
    }
}

/// PE 两侧格式须一致（原版单一 --seqType）。
#[cfg(test)]
fn detect_pair_format(
    left_path: &Path,
    left: &[u8],
    right_path: &Path,
    right: &[u8],
) -> Result<SeqFormat, CommonError> {
    let lf = detect_format(left_path, left)?;
    let rf = detect_format(right_path, right)?;
    if lf != rf {
        return Err(CommonError::FastqFormat(format!(
            "Error, left is {:?} but right is {:?}; seqType must agree",
            lf, rf
        )));
    }
    Ok(lf)
}

// ---------------------------------------------------------------- prep（L660-719）

/// 一侧预处理: fq → `seqtk-trinity seq -A -R <1|2> [-r]`（fq_records_to_fa）;
/// fa → `cat` 语义（字节原样，**名字已规范假定**——原版 fa 不再过 seqtk），
/// SS 端 'R' 时镜像 revcomp_fasta.pl。
pub fn prep_side(
    data: &[u8],
    fmt: SeqFormat,
    read_type: ReadType,
    revcomp: bool,
) -> Result<Vec<u8>, CommonError> {
    match fmt {
        SeqFormat::Fq => fq_records_to_fa(data, read_type, revcomp),
        SeqFormat::Fa => Ok(if revcomp {
            revcomp_fasta_mirror(data)
        } else {
            data.to_vec()
        }),
    }
}

/// revcomp_fasta.pl 逐字镜像（fa 输入 + SS 端 'R'，原版 L698-700 调用）:
/// 按 `>` 分块（$/=">"，**任意位置**的 '>' 都切）; header = 首个 \n 前;
/// 序列 = 从该 \n 起（**含 \n**）整体字节反转 → tr 映射（\n 无替换 → /d 删除;
/// 换行先参与反转再删，因互补是逐字节的，数学上等价于"拼行后 revcomp"）→ 60 列折行。
/// tr 表: ACGTUMRWSYKVHDBN ↔ TGCAAKYWSRMBDHVN（注意 U→A 不是 T、N→N），
/// 同字母表外字符（E/F/I/X/Z/数字等）原样保留。
const REVCOMP_TR: [(u8, u8); 32] = [
    (b'A', b'T'),
    (b'C', b'G'),
    (b'G', b'C'),
    (b'T', b'A'),
    (b'U', b'A'),
    (b'M', b'K'),
    (b'R', b'Y'),
    (b'W', b'S'),
    (b'S', b'S'),
    (b'Y', b'R'),
    (b'K', b'M'),
    (b'V', b'B'),
    (b'H', b'D'),
    (b'D', b'H'),
    (b'B', b'V'),
    (b'N', b'N'),
    (b'a', b't'),
    (b'c', b'g'),
    (b'g', b'c'),
    (b't', b'a'),
    (b'u', b'a'),
    (b'm', b'k'),
    (b'r', b'y'),
    (b'w', b's'),
    (b's', b's'),
    (b'y', b'r'),
    (b'k', b'm'),
    (b'v', b'b'),
    (b'h', b'd'),
    (b'd', b'h'),
    (b'b', b'v'),
    (b'n', b'n'),
];

fn revcomp_fasta_mirror(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(data.len() + data.len() / 60 + 8);
    // while(<>) with $/=">" : 首块为首个 '>' 前的内容（正常为空），其后每块无前导 '>'
    for chunk in data.split(|&b| b == b'>') {
        let Some(nl) = chunk.iter().position(|&b| b == b'\n') else {
            continue; // 无 \n: header 为整块（含空块 → if($header) 跳过空块）
        };
        let header = &chunk[..nl];
        // Perl `if($header)`: 空串与 "0" 均为假
        if header.is_empty() || header == b"0" {
            continue;
        }
        out.extend_from_slice(b">");
        out.extend_from_slice(header);
        out.push(b'\n');
        // reverse(substr($_, lineSepPos)): 含首个 \n 起的所有字节反转
        let mut seq: Vec<u8> = chunk[nl..].iter().rev().copied().collect();
        // tr/.../\n/d: 表内映射，\n 无对应 → 删除; 表外字符保留
        for b in seq.iter_mut() {
            if *b == b'\n' {
                *b = 0; // 标记删除（tr 表与 0 不相交，安全）
            } else if let Some(&(_, to)) = REVCOMP_TR.iter().find(|(from, _)| *from == *b) {
                *b = to;
            }
        }
        seq.retain(|&b| b != 0);
        for line in seq.chunks(60) {
            out.extend_from_slice(line);
            out.push(b'\n');
        }
    }
    out
}

// ---------------------------------------------------------------- 计数（dump -L 语义）

/// 归一化计数表三分派（性能分层, 2026-09-02; 2026-09-04 加 u64 层）:
/// k≤32 走 u64 最紧凑键（diginorm k=25 主路径, 键带宽减半）, k≤64 走 u128
/// （24B/槽 vs KmerId 表 40B/槽）, k>64 落 KmerId 全宽。表只活在 diginorm
/// 内部（计数→过滤→canonical 合并→逐 read 查表）, 键不外泄到管线其他环节。
#[derive(PartialEq, Debug)]
enum CountTable {
    S(FxHashMap<u64, u32>),
    N(FxHashMap<u128, u32>),
    W(CountMap),
}

impl CountTable {
    fn build(both_fa: &[u8], params: &DigiNormParams) -> Self {
        // 分片共享表计数 + 折叠过滤（刀2 分片化, 2026-09-05; 刀M12 折叠带
        // min_kmer_cov 过滤——与全量折叠后 retain_min 恒等, 输出表免为
        // 单例错误 k-mer（QM4 ~30-40% distinct）付容量, 侧折叠瞬时同步降）。
        if params.k <= 32 {
            CountTable::S(crate::counter::count_fasta_data_of_sharded_min::<u64>(
                both_fa,
                params.k,
                params.ds,
                0,
                params.min_kmer_cov_const,
            ))
        } else if params.k <= 64 {
            CountTable::N(crate::counter::count_fasta_data_of_sharded_min::<u128>(
                both_fa,
                params.k,
                params.ds,
                0,
                params.min_kmer_cov_const,
            ))
        } else {
            CountTable::W(crate::counter::count_fasta_data_of_sharded_min::<KmerId>(
                both_fa,
                params.k,
                params.ds,
                0,
                params.min_kmer_cov_const,
            ))
        }
    }

    /// 同 k 构建 → 变体恒同; 跨变体合并在此为编程错误（debug_assert 兜底丢弃）。
    fn merge_other(&mut self, other: CountTable) {
        match (self, other) {
            (CountTable::S(a), CountTable::S(b)) => {
                for (k2, c) in b {
                    *a.entry(k2).or_insert(0) += c;
                }
            }
            (CountTable::N(a), CountTable::N(b)) => {
                for (k2, c) in b {
                    *a.entry(k2).or_insert(0) += c;
                }
            }
            (CountTable::W(a), CountTable::W(b)) => {
                for (k2, c) in b {
                    *a.entry(k2).or_insert(0) += c;
                }
            }
            (this, other) => {
                debug_assert!(false, "CountTable 变体不一致（k 约定被破坏）");
                let _ = (this, other);
            }
        }
    }

    fn retain_min(&mut self, min: u32) {
        match self {
            CountTable::S(m) => m.retain(|_, c| *c >= min),
            CountTable::N(m) => m.retain(|_, c| *c >= min),
            CountTable::W(m) => m.retain(|_, c| *c >= min),
        }
    }

    fn canonical_merge_sum(self, k: usize) -> Self {
        match self {
            CountTable::S(m) => CountTable::S(canonical_merge_sum_of(m, k)),
            CountTable::N(m) => CountTable::N(canonical_merge_sum_of(m, k)),
            CountTable::W(m) => CountTable::W(canonical_merge_sum_of(m, k)),
        }
    }

    /// stats 阶段恒 DS（见模块文档）
    fn coverage_compact_rows(
        &self,
        reads_fa: &[u8],
        k: usize,
    ) -> Result<CompactStatsRows, CommonError> {
        match self {
            CountTable::S(m) => coverage_stats_rows_compact_of::<u64>(reads_fa, m, k, true),
            CountTable::N(m) => coverage_stats_rows_compact_of::<u128>(reads_fa, m, k, true),
            CountTable::W(m) => coverage_stats_rows_compact_of::<KmerId>(reads_fa, m, k, true),
        }
    }

    /// 旧 String 行路径（仅测试 oracle 用）。
    #[cfg(test)]
    fn coverage_rows(
        &self,
        reads_fa: &[u8],
        k: usize,
    ) -> Result<Vec<CoverageStatsRow>, CommonError> {
        match self {
            CountTable::S(m) => coverage_stats_rows_of::<u64>(reads_fa, m, k, true),
            CountTable::N(m) => coverage_stats_rows_of::<u128>(reads_fa, m, k, true),
            CountTable::W(m) => coverage_stats_rows_of::<KmerId>(reads_fa, m, k, true),
        }
    }

    /// 测试访问器: 以全宽键查计数（u64/u128 分支要求高位为 0, 域内恒真）
    #[cfg(test)]
    fn get(&self, key: &KmerId) -> Option<u32> {
        match self {
            CountTable::S(m) => {
                debug_assert!(key.hi == 0 && key.lo <= u64::MAX as u128);
                m.get(&(key.lo as u64)).copied()
            }
            CountTable::N(m) => {
                debug_assert!(key.hi == 0);
                m.get(&key.lo).copied()
            }
            CountTable::W(m) => m.get(key).copied(),
        }
    }

    #[cfg(test)]
    fn len(&self) -> usize {
        match self {
            CountTable::S(m) => m.len(),
            CountTable::N(m) => m.len(),
            CountTable::W(m) => m.len(),
        }
    }

    #[cfg(test)]
    fn contains_key(&self, key: &KmerId) -> bool {
        self.get(key).is_some()
    }
}

/// stats 查表（对齐原版管道 "jellyfish count → dump -L → fastaToKmerCoverageStats 装载" 三步）:
/// 计数 → -L 过滤 → SS 模式再做 canonical 合并求和。DS 计数的表已 canonical，合并为
/// 恒等映射，直接原样返回（等价于只对 literal 计数表做 [`canonical_merge_sum`]）。
/// 时序推理见 [`canonical_merge_sum_of`] 的注记。
fn stats_query_table(both_fa: &[u8], params: &DigiNormParams) -> CountTable {
    let filtered = filtered_counts(both_fa, params);
    if params.ds {
        filtered // 已是 canonical 键（jellyfish --canonical），add_kmer 合并为恒等映射
    } else {
        filtered.canonical_merge_sum(params.k)
    }
}

/// `jellyfish count [--canonical] both.fa` + `dump -L min_kmer_cov_const` 语义:
/// 完整计数后过滤 count < min_kmer_cov_const（计数 1 的不进表 → 查表侧缺失按 1，
/// 与"全表 + 查表 clamp"数学等价，此处按原版路径走以保证语义保真）。
/// DS 计数得 canonical 键、SS 得 literal 键——过滤均作用在**该表**的计数上。
///
/// M7-norm: 过滤用 retain 原地删（避免重建第二张表）; 预留 per-thread 槽位
/// （count_fasta_data_with_capacity）减少生长 rehash。两者与旧路径多重集等价
/// （KmerCountTable::count_fasta_data_with_capacity 的等价测试）。
fn filtered_counts(both_fa: &[u8], params: &DigiNormParams) -> CountTable {
    let mut table = CountTable::build(both_fa, params);
    table.retain_min(params.min_kmer_cov_const);
    table
}

/// KmerCounter.cpp:476-487 add_kmer 的 DS 装载语义: 键 canonical 化（get_DS_kmer_val
/// 等价式 max(key, revcomp)）后 `_kmer_counter[kmer_val] += count` 求和——两条互补
/// 链的计数在此合并。
///
/// **先 -L 过滤、后合并**（时序承重）: 原版管道序是 `dump -L` 过滤计数表 → stats 工具
/// add_kmer 求和装载。DS 下 canonical 计数就是合并后的计数（jellyfish 计数时已合并），
/// 两种时序等价; SS 下两条链各 literal 计数 1 的 kmer 先被 dump -L 丢弃、**不参与**合并
/// （canonical 键缺失 → 查表侧 clamp 1）; 若先合并再过滤会错得计数 2。
/// fixtures/p1/diginorm 的 ssB1（左 1 份 + 右 2 份互补，正确 median 2）锁定该序。
fn canonical_merge_sum_of<K: RollingKey>(
    table: FxHashMap<K, u32>,
    k: usize,
) -> FxHashMap<K, u32> {
    let mut merged: FxHashMap<K, u32> = FxHashMap::default();
    for (key, count) in table {
        let rc = key.revcomp(k);
        let canon = if rc > key { rc } else { key };
        *merged.entry(canon).or_insert(0) += count;
    }
    merged
}

// ---------------------------------------------------------------- stats → 排序 → 文本往返

/// 紧凑一侧 stats: 计算并排序。大样本路径不物化逐 read String（见
/// [`crate::coverage_stats::CompactStatsRows`]），排序语义与原
/// `stats_lines + par_sort_by` 逐字节一致。
fn sorted_stats_rows_compact(
    reads_fa: &[u8],
    counts: &CountTable,
    params: &DigiNormParams,
) -> Result<CompactStatsRows, CommonError> {
    let mut rows = counts.coverage_compact_rows(reads_fa, params.k)?;
    let CompactStatsRows {
        rows: ref mut r,
        owned_names: ref owned,
    } = rows;
    let names: &[u8] = owned.as_deref().unwrap_or(reads_fa);
    sort_compact_stats_rows(r, names);
    Ok(rows)
}

/// 旧 String 行路径（仅测试 oracle 用）：保留原实现供紧凑路径逐字段对拍。
#[cfg(test)]
fn sorted_stats_rows(
    reads_fa: &[u8],
    counts: &CountTable,
    params: &DigiNormParams,
) -> Result<Vec<StatsRow>, CommonError> {
    let rows = counts.coverage_rows(reads_fa, params.k)?;
    let mut lines = stats_lines(&rows);
    // M7-norm: 并行排序 + 并行 parse 回（行序由比较器全序决定，acc 唯一 → 结果确定）。
    lines.par_sort_by(|a, b| {
        acc_field(a)
            .cmp(acc_field(b))
            .then_with(|| a.as_bytes().cmp(b.as_bytes()))
    });
    Ok(lines.par_iter().map(|l| parse_stats_line(l)).collect())
}

/// 渲染 stats 行文本（无表头; 与 write_stats_tsv 的数据行逐字节一致——
/// 本函数与 write_stats_tsv 的 writeln! 格式串逐字符相同，oracle 测试锁定）。
#[cfg(test)]
fn stats_lines(rows: &[CoverageStatsRow]) -> Vec<String> {
    rows.par_iter()
        .map(|r| {
            format!(
                "{}\t{}\t{}\t{}\tthread:0",
                r.acc,
                r.median,
                crate::fmt::format_g6(r.mean),
                crate::fmt::format_g6(r.stdev)
            )
        })
        .collect()
}

#[cfg(test)]
fn acc_field(line: &str) -> &str {
    line.split('\t').next().unwrap_or("")
}

/// parse 一行 stats 文本（DelimParser 语义: \t 列; acc/median_cov/mean_cov/stdev）。
#[cfg(test)]
fn parse_stats_line(line: &str) -> StatsRow {
    let f: Vec<&str> = line.split('\t').collect();
    StatsRow {
        acc: f.first().copied().unwrap_or("").to_string(),
        median: crate::fmt::parse_num(f.get(1).copied().unwrap_or("nan")),
        mean: crate::fmt::parse_num(f.get(2).copied().unwrap_or("nan")),
        stdev: crate::fmt::parse_num(f.get(3).copied().unwrap_or("nan")),
    }
}

// ---------------------------------------------------------------- 紧凑 merge / select / 索引

/// 原 `core_acc`: 仅剥结尾 "/1" 或 "/2"（一次）。字节版避免逐行 String 分配。
fn core_acc_bytes(acc: &[u8]) -> &[u8] {
    if let Some(s) = acc.strip_suffix(b"/1") {
        s
    } else if let Some(s) = acc.strip_suffix(b"/2") {
        s
    } else {
        acc
    }
}

/// build_selected_index（L470-501）: 名单键 = 名单行剥尾部 "/"+单字 \w 字符
/// （`s|/\w$||`——比 core_acc 的仅 /1|/2 更宽: "/3" 也剥; \w = [A-Za-z0-9_]）。
fn index_key_bytes(s: &[u8]) -> &[u8] {
    if s.len() >= 2 && s[s.len() - 2] == b'/' && is_word_byte(s[s.len() - 1]) {
        &s[..s.len() - 2]
    } else {
        s
    }
}

/// 紧凑 PE merge 行: core 名引用左/右名字缓冲（side: 0=left, 1=right），
/// 三项数值是 `avg_1f` 文本往返后的 f64（与原 `merged_to_stats_rows` 一致）。
#[derive(Debug, Clone, Copy)]
struct CompactMergedRow {
    median: f64,
    mean: f64,
    stdev: f64,
    core_off: usize,
    core_len: u32,
    side: u8,
}

/// `sprintf("%.1f", (l+r)/2)` 镜像 + `parse_num` 往返；复用 scratch 不分配。
fn avg_1f_parsed(l: f64, r: f64, scratch: &mut String) -> f64 {
    use std::fmt::Write as _;
    scratch.clear();
    write!(scratch, "{:.1}", (l + r) / 2.0).expect("write to String cannot fail");
    crate::fmt::parse_num(scratch)
}

/// 紧凑版 `merge_pairs`（nbkc_merge_left_right_stats.pl L89-148）: 比较 core 字节
/// （剥 /1|/2），数值经 %.1f 文本往返；输出顺序/跳过语义与 [`merge_pairs`] 相同。
fn merge_pairs_compact(
    left: &[CompactStatsRow],
    left_names: &[u8],
    right: &[CompactStatsRow],
    right_names: &[u8],
) -> Vec<CompactMergedRow> {
    let mut li = 0usize;
    let mut ri = 0usize;
    let mut out = Vec::new();
    let mut scratch = String::new();
    while li < left.len() && ri < right.len() {
        let l = &left[li];
        let r = &right[ri];
        let l_acc = &left_names[l.acc_off..l.acc_off + l.acc_len as usize];
        let r_acc = &right_names[r.acc_off..r.acc_off + r.acc_len as usize];
        let lc = core_acc_bytes(l_acc);
        let rc = core_acc_bytes(r_acc);
        match lc.cmp(rc) {
            std::cmp::Ordering::Less => li += 1,
            std::cmp::Ordering::Greater => ri += 1,
            std::cmp::Ordering::Equal => {
                out.push(CompactMergedRow {
                    median: avg_1f_parsed(l.median as f64, r.median as f64, &mut scratch),
                    mean: avg_1f_parsed(l.mean, r.mean, &mut scratch),
                    stdev: avg_1f_parsed(l.stdev, r.stdev, &mut scratch),
                    core_off: l.acc_off,
                    core_len: u32::try_from(lc.len())
                        .expect("core read name exceeds 4GB"),
                    side: 0,
                });
                li += 1;
                ri += 1;
            }
        }
    }
    out
}

/// 紧凑名字集合（替代 `HashSet<String>`）: 名字字节集中在单一 arena，开放寻址
/// 表存 entry id。2000 万 selected read 不再产生 2000 万个小 String 分配
/// （否则 mimalloc 64 KB 段同样会把 `vm.max_map_count` 撑爆）。
struct NameSet {
    arena: Vec<u8>,
    entries: Vec<NameEntry>,
    /// 0 = 空槽; 否则 entry id + 1
    table: Vec<u32>,
}

#[derive(Clone, Copy)]
struct NameEntry {
    off: usize,
    len: u32,
}

impl NameSet {
    fn with_expected(rows: usize) -> Self {
        let table_len = (rows.saturating_add(1) * 10 / 7 + 1)
            .next_power_of_two()
            .max(1024);
        NameSet {
            arena: Vec::new(),
            entries: Vec::with_capacity(rows),
            table: vec![0u32; table_len],
        }
    }

    fn len(&self) -> usize {
        self.entries.len()
    }

    fn name(&self, id: u32) -> &[u8] {
        let e = self.entries[id as usize];
        &self.arena[e.off..e.off + e.len as usize]
    }

    fn hash(name: &[u8]) -> u64 {
        use std::hash::Hasher;
        let mut h = rustc_hash::FxHasher::default();
        h.write(name);
        h.finish()
    }

    fn rehash(&mut self, new_len: usize) {
        let mut table = vec![0u32; new_len];
        let mask = new_len - 1;
        for (i, e) in self.entries.iter().enumerate() {
            let name = &self.arena[e.off..e.off + e.len as usize];
            let mut slot = (Self::hash(name) as usize) & mask;
            while table[slot] != 0 {
                slot = (slot + 1) & mask;
            }
            table[slot] = i as u32 + 1;
        }
        self.table = table;
    }

    /// 插入（已存在则返回既有 id）: 与 HashSet 插入去重语义一致。
    fn insert(&mut self, name: &[u8]) -> u32 {
        if self.table.is_empty() {
            self.rehash(1024);
        }
        if (self.entries.len() + 1) * 10 >= self.table.len() * 7 {
            let new_len = self.table.len() * 2;
            self.rehash(new_len);
        }
        let mask = self.table.len() - 1;
        let mut slot = (Self::hash(name) as usize) & mask;
        loop {
            let v = self.table[slot];
            if v == 0 {
                let id = self.entries.len();
                let off = self.arena.len();
                self.arena.extend_from_slice(name);
                self.entries.push(NameEntry {
                    off,
                    len: u32::try_from(name.len()).expect("read name exceeds 4GB"),
                });
                self.table[slot] = id as u32 + 1;
                return id as u32;
            }
            let e = self.entries[(v - 1) as usize];
            if e.len as usize == name.len()
                && &self.arena[e.off..e.off + name.len()] == name
            {
                return v - 1;
            }
            slot = (slot + 1) & mask;
        }
    }

    fn find(&self, name: &[u8]) -> Option<u32> {
        if self.table.is_empty() {
            return None;
        }
        let mask = self.table.len() - 1;
        let mut slot = (Self::hash(name) as usize) & mask;
        loop {
            let v = self.table[slot];
            if v == 0 {
                return None;
            }
            let e = self.entries[(v - 1) as usize];
            if e.len as usize == name.len()
                && &self.arena[e.off..e.off + name.len()] == name
            {
                return Some(v - 1);
            }
            slot = (slot + 1) & mask;
        }
    }

    #[cfg(test)]
    fn contains(&self, name: &str) -> bool {
        self.find(name.as_bytes()).is_some()
    }

    #[cfg(test)]
    fn iter_names(&self) -> impl Iterator<Item = &[u8]> {
        (0..self.entries.len() as u32).map(move |i| self.name(i))
    }
}

/// 紧凑版 `select_rows + index_keys`: 按 nbkc_normalize.pl 规则过滤/概率保留
/// （Drand48 seed 12345，随机数消耗序与 [`crate::nbkc::select`] 完全一致），
/// 保留的 core 名经 `index_keys` 剥离后直接插入 [`NameSet`]。
fn select_compact_index<'a>(
    n_rows: usize,
    rows: impl Iterator<Item = (&'a [u8], f64, f64, f64)>,
    params: &DigiNormParams,
) -> Result<NameSet, CommonError> {
    if n_rows == 0 {
        return Err(CommonError::FastqFormat(
            "Error, no reads made it to the normalization process...".to_string(),
        ));
    }
    let mut rng = Drand48::new(12345);
    let mut index = NameSet::with_expected(n_rows);
    for (acc, median, mean, stdev) in rows {
        if median < params.min_cov {
            continue;
        }
        if mean <= 0.0 {
            continue;
        }
        let cv = stdev / mean;
        if cv > params.max_cv {
            continue;
        }
        if rng.next_f64() <= params.max_cov / median {
            let core = core_acc_bytes(acc);
            index.insert(index_key_bytes(core));
        }
    }
    Ok(index)
}

/// 旧 String 路径（仅测试 oracle 用）。
#[cfg(test)]
fn merged_to_stats_rows(merged: &[MergedRow]) -> Vec<StatsRow> {
    merged
        .iter()
        .map(|m| StatsRow {
            acc: m.core.clone(),
            median: crate::fmt::parse_num(&m.median),
            mean: crate::fmt::parse_num(&m.mean),
            stdev: crate::fmt::parse_num(&m.stdev),
        })
        .collect()
}

/// nbkc_normalize.pl: srand(12345) 每 run 一次（PE together 是单次进程调用）。
/// 名单为空输入（stats 无数据行）时镜像原版 die "no reads made it..."。
#[cfg(test)]
fn select_rows(rows: &[StatsRow], params: &DigiNormParams) -> Result<Vec<String>, CommonError> {
    if rows.is_empty() {
        return Err(CommonError::FastqFormat(
            "Error, no reads made it to the normalization process...".to_string(),
        ));
    }
    let mut rng = Drand48::new(12345);
    Ok(crate::nbkc::select(
        rows,
        &NbkcParams {
            max_cov: params.max_cov,
            min_cov: params.min_cov,
            max_cv: params.max_cv,
        },
        &mut rng,
    ))
}

/// build_selected_index（L470-501）原文 String 版（仅测试 oracle 用）。
#[cfg(test)]
fn index_keys(selected: &[String]) -> NameSet {
    let mut set = NameSet::with_expected(selected.len());
    for s in selected {
        set.insert(index_key_bytes(s.as_bytes()));
    }
    set
}

fn is_word_byte(b: u8) -> bool {
    b.is_ascii_alphanumeric() || b == b'_'
}

// ---------------------------------------------------------------- 抽取（L505-584）

/// 扫描原始输入抽取命中记录写入 out 文件。返回后校验名单全部命中
/// （原版 die "not all specified records have been retrieved"，文件已写出，镜像）。
///
/// 流式写（刀M7c, 2026-09-06 内存战役）: 旧实现把全部输出先攒进 `out: Vec<u8>`
/// （QM4 每侧 ~2GB, 双侧 emit 并行叠加）且 fq 路径每命中另拷一条记录 Vec
/// （再 +一整份输出）——改 BufWriter 边扫边写（命中记录从 data 原位切片,
/// 零拷贝）。与旧版字节序一致; 错误路径（fq 格式错）下会留下部分写出文件
/// （旧版不落文件）——调用方错误即中止, 无消费方。
fn extract_to_file(
    data: &[u8],
    fmt: SeqFormat,
    index: &NameSet,
    out_path: &Path,
) -> Result<(), CommonError> {
    use std::io::Write;
    if let Some(parent) = out_path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    let file = std::fs::File::create(out_path)?;
    let mut w = std::io::BufWriter::with_capacity(1 << 22, file);
    let mut found: Vec<bool> = vec![false; index.len()];
    match fmt {
        SeqFormat::Fq => extract_fq_records(data, index, &mut w, &mut found)?,
        SeqFormat::Fa => extract_fa_records(data, index, &mut w, &mut found)?,
    }
    w.flush()?;
    let missing: Vec<&[u8]> = (0..index.len() as u32)
        .filter(|&i| !found[i as usize])
        .map(|i| index.name(i))
        .collect();
    if !missing.is_empty() {
        return Err(CommonError::FastqFormat(format!(
            "Error, not all specified records have been retrieved (missing {}): {}",
            missing.len(),
            missing
                .iter()
                .map(|b| String::from_utf8_lossy(b))
                .collect::<Vec<_>>()
                .join(",")
        )));
    }
    Ok(())
}

/// fq 抽取 — Fastq_reader.pm 的字节级 4 行扫描（**不做 UTF-8 校验、原始字节透传**,
/// P5 字节路径的前置）: 每次取 4 条原始行（空行也是一行、\r 保留、末行可无 \n）;
/// 首 token（'@' 后、kseq isspace 前）经 [`core_read_name`] 查名单; 命中输出原始 4 行。
/// 错误镜像 Perl confess: 少于 4 行 / 首行不以 '@' 开始。
///
/// M7-norm: 记录互独立 → 先串行定位各记录起点（行扫描），再 rayon 并行逐记录
/// 判定, 最后按原顺序串行拼接（out 字节序、found 集合与串行版恒等;
/// 错误取最低记录序——rayon Result collect 的 leftmost 语义）。
/// 刀M7c（2026-09-06）: 命中产物从 `(String, Vec<u8>)`（每命中整条记录拷贝,
/// QM4 21.5M 命中 ≈ 再攒一整份输出）改为 `(String, span)`——输出字节由
/// data[pos..end] 原位切片流出, 逐命中写 BufWriter。
fn extract_fq_records(
    data: &[u8],
    index: &NameSet,
    w: &mut impl std::io::Write,
    found: &mut [bool],
) -> Result<(), CommonError> {
    // pass 1: 记录起点（每记录 4 行; 残尾也是一条记录 → 错误路径）
    let mut starts: Vec<usize> = Vec::new();
    let mut pos = 0usize;
    while pos < data.len() {
        starts.push(pos);
        let mut p = pos;
        for _ in 0..4 {
            if p >= data.len() {
                break;
            }
            let end = data[p..]
                .iter()
                .position(|&b| b == b'\n')
                .map_or(data.len(), |i| p + i + 1);
            p = end;
        }
        pos = p;
    }
    // pass 2: 并行逐记录（逻辑与串行版逐行同构）; 命中 = (名单 id, 记录区间)。
    // 注意: 用 indexed map → Vec<Option<...>> 直接收集，不能用 `Result<Vec<_>,_>`
    // collect（Rayon 会转 unindexed while_some + ListVecFolder：每个拆分任务一个
    // Vec + LinkedList 节点，千万级 read 会产生千万级小分配 → VMA 爆炸）。错误仅
    // 出现在畸形输入，用 Mutex 记录记录序最小的一条并在串行写前返回。
    type MaybeHit = Option<(u32, usize, usize)>;
    let saved_error: std::sync::Mutex<Option<(usize, CommonError)>> = std::sync::Mutex::new(None);
    let hits: Vec<MaybeHit> = starts
        .par_iter()
        .map(|&pos| -> MaybeHit {
            let mut lines: [Option<&[u8]>; 4] = [None; 4];
            let mut p = pos;
            for slot in lines.iter_mut() {
                if p >= data.len() {
                    break;
                }
                let end = data[p..]
                    .iter()
                    .position(|&b| b == b'\n')
                    .map_or(data.len(), |i| p + i + 1);
                *slot = Some(&data[p..end]);
                p = end;
            }
            let n_lines = lines.iter().filter(|l| l.is_some()).count();
            if n_lines == 0 {
                return None;
            }
            if n_lines < 4 {
                let mut joined = Vec::new();
                for l in lines.iter().flatten() {
                    joined.extend_from_slice(l);
                }
                let err = CommonError::FastqFormat(format!(
                    "Error, fastQ entry doesn't have 4 lines: {}",
                    String::from_utf8_lossy(&joined)
                ));
                let mut slot = saved_error.lock().unwrap();
                if slot.as_ref().map_or(true, |(p0, _)| pos < *p0) {
                    *slot = Some((pos, err));
                }
                return None;
            }
            let name_line = trim_line_end(lines[0].expect("4 行齐全时首行必在"));
            if !name_line.starts_with(b"@") {
                let err = CommonError::FastqFormat(format!(
                    "Error, cannot identify first line as read name line: {}",
                    String::from_utf8_lossy(lines[0].unwrap())
                ));
                let mut slot = saved_error.lock().unwrap();
                if slot.as_ref().map_or(true, |(p0, _)| pos < *p0) {
                    *slot = Some((pos, err));
                }
                return None;
            }
            // Fastq_record.pm: read_name = split(/\s+/, $name_line)[0] 去 '@'
            let token = first_token(&name_line[1..]);
            let acc = core_read_name(&String::from_utf8_lossy(token));
            match index.find(acc.as_bytes()) {
                Some(id) => {
                    // 记录区间 [pos, p) = 原始 4 行（含行尾; 末行可无 \n）——
                    // 与旧版逐行 concat 的输出字节恒等
                    Some((id, pos, p))
                }
                None => None,
            }
        })
        .collect();
    let take_err = saved_error.lock().unwrap().take();
    if let Some((_, err)) = take_err {
        return Err(err);
    }
    for (id, start, end) in hits.into_iter().flatten() {
        w.write_all(&data[start..end])?;
        found[id as usize] = true;
    }
    Ok(())
}

/// fa 抽取 — Fasta_reader.pm（$/="\n>"）镜像: 块内先 tr 删控制字符
/// （保留 \t \n; \r 及 >=0x7F 全删）→ header = 首行（含空白，原样保留）→
/// sequence = 其余行 join 后去全部空白 → acc = header 首 token 再剥尾部 /1|/2。
/// 命中输出 `>{header}\n{sequence}\n`（fasta_line_len=-1 → 不折行、序列单行化——
/// 多行 fa 的输出与输入**不是**字节一致，这是原版行为）。无 word 字符的块跳过。
fn extract_fa_records(
    data: &[u8],
    index: &NameSet,
    w: &mut impl std::io::Write,
    found: &mut [bool],
) -> Result<(), CommonError> {
    // 分块: "\n>" 为界（首块 = 首个 "\n>" 前）
    let mut chunks: Vec<&[u8]> = Vec::new();
    let mut start = 0usize;
    for i in 0..data.len().saturating_sub(1) {
        if data[i] == b'\n' && data[i + 1] == b'>' {
            chunks.push(&data[start..i]); // 不含 "\n>"（\n 归上一块——原版分隔符含 \n）
            start = i + 2;
        }
    }
    chunks.push(&data[start..]);
    for chunk in chunks {
        // tr/\t\n\000-\037\177-\377/\t\n/d
        let cleaned: Vec<u8> = chunk
            .iter()
            .copied()
            .filter(|&b| b == b'\t' || b == b'\n' || (0x20..0x7F).contains(&b))
            .collect();
        // next(): 块内无 \w → 跳过（前导空白块 / 尾部空块）
        if !cleaned.iter().any(|&b| is_word_byte(b)) {
            continue;
        }
        let Some(nl) = cleaned.iter().position(|&b| b == b'\n') else {
            return Err(CommonError::FastaFormat(format!(
                "Error, no newline in fasta record: {}",
                String::from_utf8_lossy(&cleaned)
            )));
        };
        let header = &cleaned[..nl];
        // sequence = 其余行 join（\n 已被 split 拿掉）后 s/\s//g（残留空白仅 ' ' 与 \t）
        let sequence: Vec<u8> = cleaned[nl + 1..]
            .iter()
            .copied()
            .filter(|&b| b != b' ' && b != b'\t' && b != b'\n')
            .collect();
        // s/^>|>$//g（分块后首块以 '>' 开始时剥之）
        let header = header.strip_prefix(b">").unwrap_or(header);
        let header = header.strip_suffix(b">").unwrap_or(header);
        // acc = split(/\s+/, $header)[0]，再 s|/[12]\s*$||
        let token = first_token(header);
        let acc = strip_pair_suffix(&String::from_utf8_lossy(token));
        if let Some(id) = index.find(acc.as_bytes()) {
            found[id as usize] = true;
            w.write_all(b">")?;
            w.write_all(header)?;
            w.write_all(b"\n")?;
            w.write_all(&sequence)?;
            w.write_all(b"\n")?;
        }
    }
    Ok(())
}

/// L539-541 fa 路径: `s|/[12]\s*$||`（比 core_read_name 少 _forward/_reverse 删除）。
fn strip_pair_suffix(acc: &str) -> String {
    acc.strip_suffix("/1")
        .or_else(|| acc.strip_suffix("/2"))
        .unwrap_or(acc)
        .to_string()
}

/// 行内容去尾部 \n（\r 保留——Perl split(/\n/) 语义）。
fn trim_line_end(line: &[u8]) -> &[u8] {
    line.strip_suffix(b"\n").unwrap_or(line)
}

/// 首 token: 到 kseq/C isspace（' ' \t \v \f \r）为止。
fn first_token(s: &[u8]) -> &[u8] {
    let end = s
        .iter()
        .position(|b| matches!(b, b' ' | b'\t' | 0x0B | 0x0C | b'\r'))
        .unwrap_or(s.len());
    &s[..end]
}

// ---------------------------------------------------------------- 输出命名

/// L398-410: `{basename(原输入)}.normalized_K{K}_maxC{max}_minC{min}_maxCV{cv}.{fq|fa}`。
/// 数值格式化镜像 Perl 整数插值（Rust Display 对整值 f64 恰为无小数点形式）。
fn normalized_out_path(
    out_dir: &Path,
    base: &str,
    fmt: SeqFormat,
    params: &DigiNormParams,
) -> PathBuf {
    let ext = match fmt {
        SeqFormat::Fq => "fq",
        SeqFormat::Fa => "fa",
    };
    out_dir.join(format!(
        "{}.normalized_K{}_maxC{}_minC{}_maxCV{}.{}",
        base, params.k, params.max_cov, params.min_cov, params.max_cv, ext
    ))
}

/// 便捷名（原版为 `ln -sf`，此处硬链接，跨设备/目标已存在时回落复制）。
/// 硬链同内容只占一份物理空间——长名与便捷名内容恒同，双写曾是 ~2.6GB
/// 白写（10M PE 实测）。
fn write_convenience(
    long: &Path,
    out_dir: &Path,
    side: &str,
    fmt: SeqFormat,
) -> Result<(), CommonError> {
    let ext = match fmt {
        SeqFormat::Fq => "fq",
        SeqFormat::Fa => "fa",
    };
    let dst = out_dir.join(format!("{side}.norm.{ext}"));
    if dst.exists() {
        std::fs::remove_file(&dst)?;
    }
    match std::fs::hard_link(long, &dst) {
        Ok(()) => Ok(()),
        Err(_) => {
            std::fs::copy(long, &dst)?;
            Ok(())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::Path;

    // ---------------- 格式判定 ----------------

    #[test]
    fn detect_format_by_extension_then_magic() {
        let p = Path::new("/tmp/x.l.fq");
        assert_eq!(detect_format(p, b"@r\nAC\n").unwrap(), SeqFormat::Fq);
        assert_eq!(
            detect_format(Path::new("/tmp/x.fa"), b">r\nAC\n").unwrap(),
            SeqFormat::Fa
        );
        assert_eq!(
            detect_format(Path::new("/tmp/x.fasta"), b"").unwrap(),
            SeqFormat::Fa
        );
        // 无扩展名 → 嗅探（跳过前导空行）
        assert_eq!(
            detect_format(Path::new("/tmp/x"), b"\n\n@r\n").unwrap(),
            SeqFormat::Fq
        );
        assert_eq!(
            detect_format(Path::new("/tmp/x"), b">r\n").unwrap(),
            SeqFormat::Fa
        );
        assert!(detect_format(Path::new("/tmp/x"), b"garbage\n").is_err());
        // .gz 剥后再看扩展名（数据已解压）
        assert_eq!(
            detect_format(Path::new("/tmp/x.fq.gz"), b"@r\n").unwrap(),
            SeqFormat::Fq
        );
    }

    #[test]
    fn pair_format_must_agree() {
        let l = Path::new("/tmp/l.fq");
        let r = Path::new("/tmp/r.fq");
        assert_eq!(
            detect_pair_format(l, b"@a\n", r, b"@b\n").unwrap(),
            SeqFormat::Fq
        );
        assert!(detect_pair_format(l, b"@a\n", Path::new("/tmp/r.fa"), b">b\n").is_err());
    }

    // ---------------- revcomp_fasta 镜像 ----------------

    /// revcomp_fasta.pl 实测（od 逐字节）: ">a desc\nACGTacgtNRY\n>b\nTTTT\n" →
    /// ">a desc\nRYNacgtACGT\n>b\nAAAA\n"（U→A、N→N 的 tr 表; 单行序列输出单行）。
    #[test]
    fn revcomp_fasta_oracle_locked() {
        let out = revcomp_fasta_mirror(b">a desc\nACGTacgtNRY\n>b\nTTTT\n");
        assert_eq!(out, b">a desc\nRYNacgtACGT\n>b\nAAAA\n");
    }

    /// tr 表外字符原样保留; 60 列折行（65bp → 60+5）。
    #[test]
    fn revcomp_fasta_wrap_and_passthrough() {
        let seq = "ACGT".repeat(17); // 68bp → revcomp 后折 60+8
        let inp = format!(">x\n{seq}\n");
        let out = revcomp_fasta_mirror(inp.as_bytes());
        let text = String::from_utf8(out).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], ">x");
        assert_eq!(lines[1].len(), 60);
        assert_eq!(lines[2].len(), 8);
        assert_eq!(lines[1].parse::<String>().unwrap().chars().count(), 60);
        // 表外字符: 数字与 E/X 原样
        let out = revcomp_fasta_mirror(b">y\n123EX\n");
        assert_eq!(out, b">y\nXE321\n");
    }

    /// \n 参与反转后再删除: 逐字节互补与删除可交换，数学上等价于"先拼行再 revcomp"
    /// （"ACGT\nAAAA" → TTTTACGT; 单行序列是特例）。锁多行输入路径。
    #[test]
    fn revcomp_fasta_multiline() {
        assert_eq!(revcomp_fasta_mirror(b">z\nACGT\nAAAA\n"), b">z\nTTTTACGT\n");
        assert_eq!(revcomp_fasta_mirror(b">z\nACGT\nAAAA\n"), {
            // 与"拼行后 revcomp"的一致性（同上论证）
            let joined = "ACGTAAAA".as_bytes();
            let comp: Vec<u8> = joined
                .iter()
                .rev()
                .map(|&b| match b {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    o => o,
                })
                .collect();
            let expect = format!(">z\n{}\n", String::from_utf8(comp).unwrap());
            expect.as_bytes().to_vec()
        });
    }

    // ---------------- dump -L 过滤 ----------------

    #[test]
    fn filtered_counts_drops_below_min_kmer_cov() {
        let mut p = DigiNormParams {
            k: 4,
            ds: false, // SS 模式使键与字面 kmer 一致，便于断言
            ..Default::default()
        };
        // AAAA ×2、CCCC ×1（均为单窗序列，窗口数=1）→ dump -L 2 后仅 AAAA
        let fa = b">a\nAAAA\n>b\nAAAA\n>c\nCCCC\n";
        let t = filtered_counts(fa, &p);
        use ohoutrans_common::kmer::kmer_to_intval;
        assert_eq!(t.get(&kmer_to_intval(b"AAAA").unwrap()).unwrap(), 2);
        assert!(!t.contains_key(&kmer_to_intval(b"CCCC").unwrap()));
        // min_kmer_cov_const=1 → 全表（"count>=1 全在表 + 查表缺失按 1"的等价路径 sanity）
        p.min_kmer_cov_const = 1;
        assert_eq!(
            filtered_counts(fa, &p).get(&kmer_to_intval(b"CCCC").unwrap()).unwrap(),
            1
        );
    }

    // ---------------- SS stats 恒 canonical（先 -L 过滤后合并） ----------------

    /// SS 计数(literal) → -L2 过滤 → canonical 合并求和。ACGA=2 保留、其互补 TCGT=1 被
    /// dump -L 丢弃 → 合并后 canonical 键（ACGA/TCGT 的编码序大者）计数 **2**;
    /// 若（错误地）先合并再过滤会得 3。canonical("ACGA") vs ("TCGT"):
    /// G=0,A=1,T=2,C=3 编码下 TCGT(2,1,3,2)=158 > ACGA(1,1,3,1)=93 → 键为 TCGT。
    #[test]
    fn ss_stats_query_table_merges_after_l2_filter() {
        use ohoutrans_common::kmer::kmer_to_intval;
        let p = DigiNormParams {
            k: 4,
            ds: false, // SS: literal 计数
            ..Default::default()
        };
        let fa = b">a\nACGA\n>b\nACGA\n>c\nTCGT\n";
        let table = stats_query_table(fa, &p);
        assert_eq!(table.len(), 1);
        assert_eq!(table.get(&kmer_to_intval(b"TCGT").unwrap()).unwrap(), 2);
        // 对照: dump -L 表（未合并）仍是 literal 键
        let dump = filtered_counts(fa, &p);
        assert_eq!(dump.get(&kmer_to_intval(b"ACGA").unwrap()).unwrap(), 2);
        assert!(!dump.contains_key(&kmer_to_intval(b"TCGT").unwrap()));
        // DS 路径: 表已 canonical，stats_query_table 与 filtered_counts 恒等
        let pds = DigiNormParams {
            k: 4,
            ds: true,
            ..Default::default()
        };
        assert_eq!(stats_query_table(fa, &pds), filtered_counts(fa, &pds));
    }

    /// SS stats 查询恒 canonical: 互补链 read（rc）经 ds=true 查表命中合并计数。
    /// ">r\nACGA" 与 ">s\nTCGT"（rc 关系）各 ×2 → canonical 计数 4 → stats median 4。
    #[test]
    fn ss_stats_rows_query_canonically() {
        use ohoutrans_common::kmer::kmer_to_intval;
        let p = DigiNormParams {
            k: 4,
            ds: false,
            ..Default::default()
        };
        let fa = b">r\nACGA\n>r2\nACGA\n>s\nTCGT\n>s2\nTCGT\n";
        let table = stats_query_table(fa, &p);
        assert_eq!(table.get(&kmer_to_intval(b"TCGT").unwrap()).unwrap(), 4);
        let rows = sorted_stats_rows(fa, &table, &p).unwrap();
        // 两 read 的全部窗口查同一 canonical 键 → median 4（buggy 版: r 命中 literal 2、
        // s 查 literal 缺失 clamp 1）
        for r in &rows {
            assert_eq!(r.median, 4.0, "acc={}", r.acc);
        }
    }

    // ---------------- stats 文本往返与排序 ----------------

    #[test]
    fn stats_lines_match_write_stats_tsv_and_sort_by_acc_bytes() {
        use crate::coverage_stats::{write_stats_tsv, CoverageStatsRow};
        let rows = vec![
            CoverageStatsRow {
                acc: "z/1".into(),
                median: 2,
                mean: 2.0,
                stdev: 0.0,
            },
            CoverageStatsRow {
                acc: "a/1".into(),
                median: 1,
                mean: 1.4,
                stdev: 0.8,
            },
        ];
        let lines = stats_lines(&rows);
        assert_eq!(
            lines,
            vec!["z/1\t2\t2\t0\tthread:0", "a/1\t1\t1.4\t0.8\tthread:0"]
        );
        // oracle: 并行渲染与 write_stats_tsv 的数据行逐字节一致（M7-norm 格式串锁定）
        let mut buf = Vec::new();
        write_stats_tsv(&mut buf, &rows).unwrap();
        let text = String::from_utf8(buf).unwrap();
        assert_eq!(lines, text.lines().skip(1).collect::<Vec<_>>());
        let mut sorted = lines;
        sorted.sort_by(|a, b| {
            acc_field(a)
                .cmp(acc_field(b))
                .then_with(|| a.as_bytes().cmp(b.as_bytes()))
        });
        assert!(sorted[0].starts_with("a/1"));
        // 字节序: 'Z'(0x5A) < 'a'(0x61)
        let mut l = vec!["a/1\t1", "Z/1\t2"];
        l.sort_by(|a, b| acc_field(a).cmp(acc_field(b)));
        assert_eq!(l, vec!["Z/1\t2", "a/1\t1"]);
    }

    /// 第一次文本往返: mean/stdev 经 %g6 文本再 parse（f32 直接 as f64 会保留
    /// 尾随精度，0.894427f32 as f64 = 0.8944269895553589 ≠ parse("0.894427")）。
    #[test]
    fn parse_stats_line_round_trips_g6_text() {
        let r = parse_stats_line("r1\t1\t0.894427\t-0\tthread:0");
        assert_eq!(r.acc, "r1");
        assert_eq!(r.median, 1.0);
        assert_eq!(r.mean, "0.894427".parse::<f64>().unwrap());
        assert_ne!(r.mean, 0.894427f32 as f64);
        assert_eq!(r.stdev, 0.0); // "-0" 归一为 +0（perl 数值化丢符号，见 parse_num 文档）
        assert!(r.stdev.is_sign_positive());
        // nan 文本（原版短 read 的 stdev 列为 "-nan"）
        let r = parse_stats_line("s\t0\t0\t-nan\tthread:0");
        assert!(r.stdev.is_nan());
        assert!(r.median == 0.0);
    }

    #[test]
    fn merged_rows_round_trip_percent_1f_text() {
        let merged = vec![MergedRow {
            core: "p".into(),
            median: "2.5".into(),
            mean: "2.0".into(),
            stdev: "NaN".into(),
        }];
        let rows = merged_to_stats_rows(&merged);
        assert_eq!(rows[0].acc, "p");
        assert_eq!(rows[0].median, 2.5);
        assert_eq!(rows[0].mean, 2.0);
        assert!(rows[0].stdev.is_nan());
    }

    // ---------------- 名单索引 ----------------

    #[test]
    fn index_keys_strip_trailing_slash_wordchar() {
        let idx = index_keys(&["rd".into(), "x/3".into(), "y/12".into(), "/1".into()]);
        assert!(idx.contains("rd"));
        // s|/\w$||: 任意单字 word 字符都剥（比 core_acc 的 [12] 宽）
        assert!(idx.contains("x"));
        // "y/12" 尾二字符 "/2" 前是 '1' 不是 '/' → 不剥
        assert!(idx.contains("y/12"));
        // "/1" 整体被剥 → 空键
        assert!(idx.contains(""));
    }

    // ---------------- fq 字节级抽取 ----------------

    /// 4 行原样透传（含 \r、'+' 行内容）; 空 seq 行也是 4 行之一; 末行无 \n 原样。
    #[test]
    fn extract_fq_byte_transparent() {
        // CRLF 的 header 行 + 末条记录 qual 无换行（原版 get_fastq_record 原文输出）
        let data = b"@r1/1 desc\r\nACGT\n+r1\nIIII\n@r2/1\nTT\n+\nII";
        let idx = index_keys(&["r1".into()]);
        let mut out = Vec::new();
        let mut found = vec![false; idx.len()];
        extract_fq_records(data, &idx, &mut out, &mut found).unwrap();
        assert_eq!(out, b"@r1/1 desc\r\nACGT\n+r1\nIIII\n");
        let idx = index_keys(&["r2".into()]);
        let mut out = Vec::new();
        let mut found = vec![false; idx.len()];
        extract_fq_records(data, &idx, &mut out, &mut found).unwrap();
        assert_eq!(out, b"@r2/1\nTT\n+\nII"); // 无尾换行原样透传
                                              // 记录内空行: 作为 4 行之一透传（seq 位空行 → 原版无长度校验照样输出）
        let data = b"@r4/1\n\n+\nII\n";
        let idx = index_keys(&["r4".into()]);
        let mut out = Vec::new();
        let mut found = vec![false; idx.len()];
        extract_fq_records(data, &idx, &mut out, &mut found).unwrap();
        assert_eq!(out, b"@r4/1\n\n+\nII\n");
    }

    /// 少于 4 行 / 首行非 '@' → Err（镜像 Perl confess）。
    #[test]
    fn extract_fq_errors_mirror_perl() {
        let idx = index_keys(&[]);
        // 尾部多余空行 → 读到 1 行即 EOF
        let mut out = Vec::new();
        let mut found = vec![false; idx.len()];
        let e = extract_fq_records(b"@r\nAC\n+\nII\n\n", &idx, &mut out, &mut found);
        assert!(e.is_err());
        let e = extract_fq_records(b"r\nAC\n+\nII\n", &idx, &mut out, &mut found);
        assert!(e.is_err());
        // 恰好 3 行的残尾
        let e = extract_fq_records(b"@r\nAC\n+\n", &idx, &mut out, &mut found);
        assert!(e.is_err());
    }

    /// _forward/_reverse 与 /1|/2 的 core 名匹配（L534-535 + Fastq_reader.pm）。
    #[test]
    fn extract_fq_core_name_forward_reverse() {
        let idx = index_keys(&["xandmore".into()]);
        let data = b"@x_forwardandmore_reverse/1\nAC\n+\nII\n";
        let mut out = Vec::new();
        let mut found = vec![false; idx.len()];
        extract_fq_records(data, &idx, &mut out, &mut found).unwrap();
        assert_eq!(out.len(), data.len());
    }

    // ---------------- fa 抽取 ----------------

    /// header 原样保留（含描述）、序列单行化、多行序列拼接、acc 剥 /1|/2。
    #[test]
    fn extract_fa_record_formatting() {
        let idx = index_keys(&["a".into(), "b".into()]);
        let data = b">a desc line\nACGT\nACGT\n>b/1\nTT\n";
        let mut out = Vec::new();
        let mut found = vec![false; idx.len()];
        extract_fa_records(data, &idx, &mut out, &mut found).unwrap();
        assert_eq!(out, b">a desc line\nACGTACGT\n>b/1\nTT\n");
        assert!(found[idx.find(b"a").unwrap() as usize]);
        // ">" 在序列行中间不切（分隔符是 "\n>"）
        let data = b">c/2 x\nAC>GT\n";
        let idx2 = index_keys(&["c".into()]);
        let mut out = Vec::new();
        let mut found = vec![false; idx2.len()];
        extract_fa_records(data, &idx2, &mut out, &mut found).unwrap();
        assert_eq!(out, b">c/2 x\nAC>GT\n");
        // 控制字符（\r 等）删除; 前导空块跳过
        let data = b"\n>d/1\r\nAC\rGT\n";
        let idx3 = index_keys(&["d".into()]);
        let mut out = Vec::new();
        let mut found = vec![false; idx3.len()];
        extract_fa_records(data, &idx3, &mut out, &mut found).unwrap();
        assert_eq!(out, b">d/1\nACGT\n");
    }

    // ---------------- 输出命名 ----------------

    /// 便捷名与长名同一 inode（硬链接，IO 优化: 同内容不再双写物理页）。
    #[test]
    fn convenience_name_is_hard_link() {
        use std::os::unix::fs::MetadataExt;
        let dir = std::env::temp_dir().join(format!("diginorm_hl_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let long = dir.join("x.normalized_K25_maxC200_minC1_maxCV10000.fq");
        std::fs::write(&long, b"@r/1\nAC\n+\nII\n").unwrap();
        write_convenience(&long, &dir, "left", SeqFormat::Fq).unwrap();
        let dst = dir.join("left.norm.fq");
        assert_eq!(std::fs::read(&dst).unwrap(), b"@r/1\nAC\n+\nII\n");
        // 同文件系统上应为硬链接（同 inode）; 失败说明静默走了复制分支
        assert_eq!(
            std::fs::metadata(&long).unwrap().ino(),
            std::fs::metadata(&dst).unwrap().ino()
        );
        // 目标已存在时（重跑）先删再链，不报错
        write_convenience(&long, &dir, "left", SeqFormat::Fq).unwrap();
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn normalized_out_path_matches_original_pattern() {
        let p = DigiNormParams::default();
        let path = normalized_out_path(Path::new("/o"), "pe.l.fq", SeqFormat::Fq, &p);
        assert_eq!(
            path.to_str().unwrap(),
            "/o/pe.l.fq.normalized_K25_maxC200_minC1_maxCV10000.fq"
        );
        let p2 = DigiNormParams {
            max_cov: 50.0,
            ..Default::default()
        };
        let path = normalized_out_path(Path::new("/o"), "s.fa", SeqFormat::Fa, &p2);
        assert!(path
            .to_str()
            .unwrap()
            .ends_with("s.fa.normalized_K25_maxC50_minC1_maxCV10000.fa"));
    }

    // ---------------- 紧凑 stats/merge/select/index 与 legacy oracle 对拍 ----------------

    fn fixture_bytes(name: &str) -> Vec<u8> {
        std::fs::read(
            Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../../fixtures/p1/diginorm")
                .join(name),
        )
        .unwrap()
    }

    fn assert_compact_rows_match_legacy(
        compact: &CompactStatsRows,
        legacy: &[StatsRow],
        reads_fa: &[u8],
    ) {
        let names = compact.owned_names.as_deref().unwrap_or(reads_fa);
        assert_eq!(compact.rows.len(), legacy.len());
        for (c, l) in compact.rows.iter().zip(legacy) {
            let acc = &names[c.acc_off..c.acc_off + c.acc_len as usize];
            assert_eq!(acc, l.acc.as_bytes());
            assert_eq!((c.median as f64).to_bits(), l.median.to_bits());
            assert_eq!(c.mean.to_bits(), l.mean.to_bits());
            assert_eq!(c.stdev.to_bits(), l.stdev.to_bits());
        }
    }

    fn assert_indexes_match(a: &NameSet, b: &NameSet) {
        let mut av: Vec<&[u8]> = a.iter_names().collect();
        let mut bv: Vec<&[u8]> = b.iter_names().collect();
        av.sort_unstable();
        bv.sort_unstable();
        assert_eq!(av, bv);
    }

    fn legacy_single_index(fa: &[u8], p: &DigiNormParams, table: &CountTable) -> (Vec<StatsRow>, NameSet) {
        let rows = sorted_stats_rows(fa, table, p).unwrap();
        let selected = select_rows(&rows, p).unwrap();
        let index = index_keys(&selected);
        (rows, index)
    }

    fn compact_single_index(fa: &[u8], p: &DigiNormParams, table: &CountTable) -> (CompactStatsRows, NameSet) {
        let rows = sorted_stats_rows_compact(fa, table, p).unwrap();
        let names = rows.owned_names.as_deref().unwrap_or(fa);
        let index = select_compact_index(
            rows.rows.len(),
            rows.rows.iter().map(|r| {
                let acc = &names[r.acc_off..r.acc_off + r.acc_len as usize];
                (acc, r.median as f64, r.mean, r.stdev)
            }),
            p,
        )
        .unwrap();
        (rows, index)
    }

    #[test]
    fn compact_stats_pipeline_matches_legacy_single() {
        let p = DigiNormParams::default();
        for name in ["pe.l.fa", "pe.r.fa"] {
            let fa = fixture_bytes(name);
            let table = stats_query_table(&fa, &p);
            let (legacy_rows, legacy_index) = legacy_single_index(&fa, &p, &table);
            let (compact_rows, compact_index) = compact_single_index(&fa, &p, &table);
            assert_compact_rows_match_legacy(&compact_rows, &legacy_rows, &fa);
            assert_indexes_match(&legacy_index, &compact_index);
        }
    }

    #[test]
    fn compact_stats_pipeline_matches_legacy_pe() {
        let p = DigiNormParams::default();
        let left_fa = fixture_bytes("pe.l.fa");
        let right_fa = fixture_bytes("pe.r.fa");
        let mut table = stats_query_table(&left_fa, &p);
        table.merge_other(stats_query_table(&right_fa, &p));

        let legacy_l = sorted_stats_rows(&left_fa, &table, &p).unwrap();
        let legacy_r = sorted_stats_rows(&right_fa, &table, &p).unwrap();
        let compact_l = sorted_stats_rows_compact(&left_fa, &table, &p).unwrap();
        let compact_r = sorted_stats_rows_compact(&right_fa, &table, &p).unwrap();
        assert_compact_rows_match_legacy(&compact_l, &legacy_l, &left_fa);
        assert_compact_rows_match_legacy(&compact_r, &legacy_r, &right_fa);

        let legacy_merged = merge_pairs(&legacy_l, &legacy_r);
        let legacy_final = merged_to_stats_rows(&legacy_merged);
        let legacy_selected = select_rows(&legacy_final, &p).unwrap();
        let legacy_index = index_keys(&legacy_selected);

        let lnames = compact_l.owned_names.as_deref().unwrap_or(&left_fa);
        let rnames = compact_r.owned_names.as_deref().unwrap_or(&right_fa);
        let compact_merged = merge_pairs_compact(
            &compact_l.rows,
            lnames,
            &compact_r.rows,
            rnames,
        );
        assert_eq!(compact_merged.len(), legacy_merged.len());
        for (cm, lm) in compact_merged.iter().zip(&legacy_merged) {
            let names = if cm.side == 0 { lnames } else { rnames };
            let core = &names[cm.core_off..cm.core_off + cm.core_len as usize];
            assert_eq!(core, lm.core.as_bytes());
            assert_eq!(
                cm.median.to_bits(),
                crate::fmt::parse_num(&lm.median).to_bits()
            );
            assert_eq!(
                cm.mean.to_bits(),
                crate::fmt::parse_num(&lm.mean).to_bits()
            );
            assert_eq!(
                cm.stdev.to_bits(),
                crate::fmt::parse_num(&lm.stdev).to_bits()
            );
        }
        let compact_index = select_compact_index(
            compact_merged.len(),
            compact_merged.iter().map(|m| {
                let names = if m.side == 0 { lnames } else { rnames };
                let acc = &names[m.core_off..m.core_off + m.core_len as usize];
                (acc, m.median, m.mean, m.stdev)
            }),
            &p,
        )
        .unwrap();
        assert_indexes_match(&legacy_index, &compact_index);
    }

    /// 边界名（/1/2 双层后缀、/3、_forward、空/空格 header、重复 acc）+
    /// 概率过滤（max_cov 小）对拍 legacy 路径。
    #[test]
    fn compact_stats_pipeline_matches_legacy_edge_names_and_filtering() {
        let p = DigiNormParams {
            k: 4,
            max_cov: 2.0,
            min_cov: 1.0,
            max_cv: 10000.0,
            ..Default::default()
        };
        let fa = b">a/1/2\nACGTACGTACGTACGTACGTACGT\n\
                   >b/3\nACGTACGTACGTACGTACGTACGT\n\
                   >c/1\nTTTTGGGGCCCCAAAATTTTGGGGC\n\
                   >dup/1\nAAAAAAAAAAAAAAAAAAAAAAAA\n\
                   >dup/1\nCCCCCCCCCCCC\n\
                   >x_forward/1\nACGTACGTACGTACGTACGTACGT\n\
                   >  spaced head\nGGGGGGGGGGGGGGGGGGGGGGGG\n";
        let table = stats_query_table(fa, &p);
        let (legacy_rows, legacy_index) = legacy_single_index(fa, &p, &table);
        let (compact_rows, compact_index) = compact_single_index(fa, &p, &table);
        assert_compact_rows_match_legacy(&compact_rows, &legacy_rows, fa);
        assert_indexes_match(&legacy_index, &compact_index);

        // 双侧同样走边界名 merge
        let left_fa = fa;
        let right_fa = b">a/2\nACGTACGTACGTACGTACGTACGT\n\
                           >b/3\nACGTACGTACGTACGTACGTACGT\n\
                           >c/2\nTTTTGGGGCCCCAAAATTTTGGGGC\n\
                           >dup/2\nAAAAAAAAAAAAAAAAAAAAAAAA\n\
                           >x_forward/2\nACGTACGTACGTACGTACGTACGT\n";
        let mut table2 = stats_query_table(left_fa, &p);
        table2.merge_other(stats_query_table(right_fa, &p));
        let legacy_l = sorted_stats_rows(left_fa, &table2, &p).unwrap();
        let legacy_r = sorted_stats_rows(right_fa, &table2, &p).unwrap();
        let legacy_merged = merge_pairs(&legacy_l, &legacy_r);
        let legacy_final = merged_to_stats_rows(&legacy_merged);
        let legacy_selected = select_rows(&legacy_final, &p).unwrap();
        let legacy_index2 = index_keys(&legacy_selected);

        let compact_l = sorted_stats_rows_compact(left_fa, &table2, &p).unwrap();
        let compact_r = sorted_stats_rows_compact(right_fa, &table2, &p).unwrap();
        let lnames = compact_l.owned_names.as_deref().unwrap_or(left_fa);
        let rnames = compact_r.owned_names.as_deref().unwrap_or(right_fa);
        let compact_merged =
            merge_pairs_compact(&compact_l.rows, lnames, &compact_r.rows, rnames);
        assert_eq!(compact_merged.len(), legacy_merged.len());
        for (cm, lm) in compact_merged.iter().zip(&legacy_merged) {
            let names = if cm.side == 0 { lnames } else { rnames };
            let core = &names[cm.core_off..cm.core_off + cm.core_len as usize];
            assert_eq!(core, lm.core.as_bytes());
        }
        let compact_index2 = select_compact_index(
            compact_merged.len(),
            compact_merged.iter().map(|m| {
                let names = if m.side == 0 { lnames } else { rnames };
                let acc = &names[m.core_off..m.core_off + m.core_len as usize];
                (acc, m.median, m.mean, m.stdev)
            }),
            &p,
        )
        .unwrap();
        assert_indexes_match(&legacy_index2, &compact_index2);
    }
}
