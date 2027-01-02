//! 内置纯 Rust ORF 预测：每基因最长转录本 + 编码代表转录本 + 最长 ORF（含 --ref 参考蛋白 polish）。
//!
//! 默认在 ohoutrans 写主 fasta / gene_trans_map 后自动运行（`--orf` 默认开，`--no-orf` 关闭），
//! 产物（与主输出同目录、同前缀 `<stem>`，其中 `<stem>` 是 `<out>.ohoutrans`）：
//! - `<stem>.longest.fa`        每基因最长转录本（按 `gene_trans_map` 的 gene_id 分组；等长按 transcript 名升序）
//! - `<stem>.orf.pep.fa`        最长 ORF 翻译蛋白（不含末端 stop `*`）
//! - `<stem>.orf.cds.fa`        最长 ORF CDS 核酸（与蛋白同阅读方向；complete ORF 含末端 stop 密码子）
//! - `<stem>.orf.gff3`          在转录本序列坐标系上的 gene/mRNA/exon/CDS（CDS 标 partial 属性）
//! - `<stem>.orf.tsv`           每基因一行审计表（gene/transcript/长度/ORF 类型/坐标/长度）
//!
//! ORF 枚举口径与 TransDecoder LongOrfs (`Longest_orf.pm`, `-m` 默认 100) 兼容用于对照：
//! - 正反两条链 6 个阅读框；
//! - 允许 5'/3' partial 与 internal stop-to-stop ORF（`--orf-complete-only` 只保留完整 ATG..stop）；
//! - 每个起始（所有 ATG，加 partial 模式的转录本 5' 端 3 个框位）取同框下一个 stop（含 3' 端 partial 哨兵），
//!   按 TD 的 `int((abs(start-stop)+1)/3)` 口径过滤 `--orf-min-aa`（默认 100）；
//! - 每个转录本选蛋白最长 ORF（并列按 complete > start_ok > stop_ok > 正链 > 起点小 次序）。

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};

use rayon::prelude::*;
use rustc_hash::FxHashMap;

use ohoutrans_common::error::CommonError;

use crate::args::OhoutransArgs;
use crate::guided::miniprot::{parse_paf, PafRec};
use crate::guided::reference::read_fasta_flat;

/// T/C/A/G bit order translation table (same as `guided::reference::codon_aa_index`).
const CODON_AA: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

#[inline]
fn base_bits(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'T' | b'U' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    }
}

#[inline]
fn codon_aa(c: &[u8]) -> u8 {
    let (Some(a), Some(b), Some(d)) = (base_bits(c[0]), base_bits(c[1]), base_bits(c[2])) else {
        return b'X';
    };
    CODON_AA[(a << 4) | (b << 2) | d]
}

#[inline]
fn is_stop(c: &[u8]) -> bool {
    codon_aa(c) == b'*'
}

#[inline]
fn is_atg(c: &[u8]) -> bool {
    c.len() >= 3
        && c[0].to_ascii_uppercase() == b'A'
        && c[1].to_ascii_uppercase() == b'T'
        && c[2].to_ascii_uppercase() == b'G'
}

fn revcomp(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'N',
        })
        .collect()
}

fn translate(s: &[u8]) -> Vec<u8> {
    let n_codons = s.len() / 3;
    let mut aa = Vec::with_capacity(n_codons);
    for i in 0..n_codons {
        aa.push(codon_aa(&s[3 * i..3 * i + 3]));
    }
    aa
}

/// 参考蛋白 miniprot cs 驱动的转录本 polish（与 scripts/polish_transcripts.py 同一规则）。
#[derive(Debug, Clone, Copy, Default)]
struct PolishCounts {
    edits: usize,
    splice_del: usize,
    f_del: usize,
    g_pre: usize,
    g_suf: usize,
}

#[derive(Debug, Clone)]
enum CsToken {
    M(usize),
    S(Vec<u8>, u8),
    I,
    D(Vec<u8>),
    N(usize),
}

fn parse_cs_tokens(cs: &str) -> Option<Vec<CsToken>> {
    let b = cs.as_bytes();
    let mut i = 0usize;
    let mut out = Vec::new();
    while i < b.len() {
        let op = b[i];
        i += 1;
        match op {
            b':' => {
                let st = i;
                while i < b.len() && b[i].is_ascii_digit() {
                    i += 1;
                }
                if i == st {
                    return None;
                }
                let n = std::str::from_utf8(&b[st..i]).ok()?.parse::<usize>().ok()?;
                out.push(CsToken::M(n));
            }
            b'*' => {
                let st = i;
                while i < b.len() && b[i].is_ascii_lowercase() {
                    i += 1;
                }
                let nt: Vec<u8> = b[st..i].iter().map(|c| c.to_ascii_uppercase()).collect();
                let st_aa = i;
                while i < b.len() && b[i].is_ascii_uppercase() {
                    i += 1;
                }
                if nt.is_empty() || i != st_aa + 1 {
                    return None;
                }
                out.push(CsToken::S(nt, b[st_aa].to_ascii_uppercase()));
            }
            b'+' => {
                let st = i;
                while i < b.len() && b[i].is_ascii_uppercase() {
                    i += 1;
                }
                if i == st {
                    return None;
                }
                out.push(CsToken::I);
            }
            b'-' => {
                let st = i;
                while i < b.len() && b[i].is_ascii_lowercase() {
                    i += 1;
                }
                if i == st {
                    return None;
                }
                let nt: Vec<u8> = b[st..i].iter().map(|c| c.to_ascii_uppercase()).collect();
                out.push(CsToken::D(nt));
            }
            b'~' => {
                if i + 2 > b.len() || !b[i].is_ascii_lowercase() || !b[i + 1].is_ascii_lowercase() {
                    return None;
                }
                i += 2;
                let st = i;
                while i < b.len() && b[i].is_ascii_digit() {
                    i += 1;
                }
                if i == st {
                    return None;
                }
                let n = std::str::from_utf8(&b[st..i]).ok()?.parse::<usize>().ok()?;
                if i + 2 > b.len() || !b[i].is_ascii_lowercase() || !b[i + 1].is_ascii_lowercase() {
                    return None;
                }
                i += 2;
                out.push(CsToken::N(n));
            }
            _ => return None,
        }
    }
    Some(out)
}

fn choose_insert_seq(nt_run: &[u8], aa: u8) -> Option<(bool, Vec<u8>)> {
    let need = 3usize.checked_sub(nt_run.len())?;
    if need == 1 {
        for &suf in &[true, false] {
            for b in b"ACGT" {
                let mut codon = [0u8; 3];
                if suf {
                    codon[0..nt_run.len()].copy_from_slice(nt_run);
                    codon[nt_run.len()] = *b;
                } else {
                    codon[0] = *b;
                    codon[1..1 + nt_run.len()].copy_from_slice(nt_run);
                }
                if codon_aa(&codon) == aa {
                    return Some((suf, vec![*b]));
                }
            }
        }
    } else if need == 2 {
        for &suf in &[true, false] {
            for b1 in b"ACGT" {
                for b2 in b"ACGT" {
                    let mut codon = [0u8; 3];
                    if suf {
                        codon[0] = nt_run[0];
                        codon[1] = *b1;
                        codon[2] = *b2;
                    } else {
                        codon[0] = *b1;
                        codon[1] = *b2;
                        codon[2] = nt_run[0];
                    }
                    if codon_aa(&codon) == aa {
                        return Some((suf, vec![*b1, *b2]));
                    }
                }
            }
        }
    }
    None
}

/// 按 miniprot PAF(cs) 修复单条转录本：F 删除多余 1-2bp、G 补齐密码子、`~` 剪除滞留内含子。
fn repair_transcript_with_paf(
    tx: &[u8],
    r: &PafRec,
    remove_introns: bool,
    min_intron_len: usize,
) -> Option<(Vec<u8>, PolishCounts)> {
    if r.tstart < 0 || r.tend < 0 || r.tstart > r.tend {
        return None;
    }
    let tstart = r.tstart as usize;
    let tend = r.tend as usize;
    if tend > tx.len() {
        return None;
    }
    let view: Vec<u8> = if !r.minus {
        tx[tstart..tend]
            .iter()
            .map(|b| b.to_ascii_uppercase())
            .collect()
    } else {
        revcomp(&tx[tstart..tend])
    };
    let cs = r.cs.as_deref()?;
    let toks = parse_cs_tokens(cs)?;
    let mut out: Vec<u8> = Vec::with_capacity(view.len());
    let mut pos = 0usize;
    let mut last = 0usize;
    let mut counts = PolishCounts::default();
    for (idx, tok) in toks.iter().enumerate() {
        match tok {
            CsToken::M(n) => {
                pos = pos.checked_add(3usize.checked_mul(*n)?)?;
            }
            CsToken::I => {}
            CsToken::N(nint) => {
                if !remove_introns || *nint < min_intron_len || pos + *nint > view.len() {
                    return None;
                }
                out.extend_from_slice(&view[last..pos]);
                counts.edits += 1;
                counts.splice_del += 1;
                pos += *nint;
                last = pos;
            }
            CsToken::S(nts, aa) => {
                let ln = nts.len();
                if ln == 0 || pos + ln > view.len() || view[pos..pos + ln] != nts[..] {
                    return None;
                }
                if ln == 3 {
                    pos += 3;
                } else if ln < 3 {
                    if matches!(toks.get(idx + 1), Some(CsToken::N(_))) {
                        pos += ln;
                    } else {
                        let (suf, ins) = choose_insert_seq(nts, *aa)?;
                        out.extend_from_slice(&view[last..pos]);
                        if suf {
                            out.extend_from_slice(nts);
                            out.extend_from_slice(&ins);
                            counts.g_suf += 1;
                        } else {
                            out.extend_from_slice(&ins);
                            out.extend_from_slice(nts);
                            counts.g_pre += 1;
                        }
                        counts.edits += 1;
                        pos += ln;
                        last = pos;
                    }
                } else {
                    return None;
                }
            }
            CsToken::D(nts) => {
                let ln = nts.len();
                if pos + ln > view.len() || view[pos..pos + ln] != nts[..] {
                    return None;
                }
                if ln == 1 || ln == 2 {
                    let prev_n = idx > 0 && matches!(toks[idx - 1], CsToken::N(_));
                    if prev_n {
                        pos += ln;
                    } else {
                        out.extend_from_slice(&view[last..pos]);
                        counts.edits += 1;
                        counts.f_del += 1;
                        pos += ln;
                        last = pos;
                    }
                } else {
                    pos += ln;
                }
            }
        }
    }
    if pos != view.len() || counts.edits == 0 {
        return None;
    }
    out.extend_from_slice(&view[last..]);
    let mut tx_fixed = Vec::with_capacity(tx.len() + out.len());
    tx_fixed.extend_from_slice(&tx[..tstart]);
    if r.minus {
        tx_fixed.extend_from_slice(&revcomp(&out));
    } else {
        tx_fixed.extend_from_slice(&out);
    }
    tx_fixed.extend_from_slice(&tx[tend..]);
    Some((tx_fixed, counts))
}

/// 预测出的最长 ORF（坐标在转录本正向序列上，CDS 1-based inclusive；末位 stop 仅在 complete 时计入 CDS）。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OrfPrediction {
    pub strand_plus: bool,
    pub start0: usize,
    pub coding_nt: usize,
    pub has_stop: bool,
    pub start_ok: bool,
    pub protein: Vec<u8>,
    pub cds: Vec<u8>,
    pub cds_start1: usize,
    pub cds_end1: usize,
}

impl OrfPrediction {
    pub fn orf_type(&self) -> &'static str {
        match (self.start_ok, self.has_stop) {
            (true, true) => "complete",
            (false, true) => "5prime_partial",
            (true, false) => "3prime_partial",
            (false, false) => "internal",
        }
    }

    pub fn is_complete(&self) -> bool {
        self.start_ok && self.has_stop
    }
}

type ScoreKey = (usize, u8, u8, u8, u8, std::cmp::Reverse<usize>);

/// 在单条转录本上按 TransDecoder LongOrfs 规则枚举 ORF 并选最长者。
pub fn find_best_orf(seq: &[u8], min_aa: usize, complete_only: bool) -> Option<OrfPrediction> {
    let l = seq.len();
    if l < 3 {
        return None;
    }
    let allow_partial = !complete_only;
    let mut best: Option<(OrfPrediction, ScoreKey)> = None;
    for strand_plus in [true, false] {
        let oriented: Vec<u8> = if strand_plus {
            seq.iter().map(|b| b.to_ascii_uppercase()).collect()
        } else {
            revcomp(seq)
        };
        // 真实 stop 密码子起点（对所有位置搜索；per-frame 再筛同框）
        let mut real_stops: Vec<usize> = Vec::new();
        if l >= 3 {
            for p in 0..=l - 3 {
                if is_stop(&oriented[p..p + 3]) {
                    real_stops.push(p);
                }
            }
        }
        // 每个框的 stop 列表（真实 stop + 3' 端 partial 哨兵；TD identify_putative_stops 语义）
        let mut stops_by_frame: [Vec<usize>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        for &p in &real_stops {
            stops_by_frame[p % 3].push(p);
        }
        if allow_partial {
            for p in [l, l.saturating_sub(1), l.saturating_sub(2)] {
                stops_by_frame[p % 3].push(p);
            }
        }
        for v in &mut stops_by_frame {
            v.sort_unstable();
            v.dedup();
        }
        // starts：所有 ATG + (partial 模式) 转录本 5' 端 3 个框位（该位置不是 stop 时）
        let mut starts: Vec<usize> = Vec::new();
        if allow_partial {
            for p in 0..3.min(l) {
                if !real_stops.contains(&p) {
                    starts.push(p);
                }
            }
        }
        if l >= 3 {
            for p in 0..=l - 3 {
                if is_atg(&oriented[p..p + 3]) {
                    starts.push(p);
                }
            }
        }
        starts.sort_unstable();
        starts.dedup();

        let mut last_delete: [Option<usize>; 3] = [None, None, None];
        for st in starts {
            let frame = st % 3;
            if let Some(last) = last_delete[frame] {
                if st <= last {
                    continue;
                }
            }
            let arr = &stops_by_frame[frame];
            let pos = arr.partition_point(|&p| p <= st);
            if pos >= arr.len() {
                continue;
            }
            let sp = arr[pos];
            last_delete[frame] = Some(sp);
            // TD LongOrfs 的蛋白长度过滤：(abs(start-stop)+1)/3，其中 start=st+1, stop=sp+3；
            // 对 partial 哨兵仍按同一公式（complete 含末端 stop 密码子；partial 等价 aa+1）。
            let td_len = (sp - st) / 3 + 1;
            if td_len < min_aa {
                continue;
            }
            let real_stop = sp + 3 <= l && is_stop(&oriented[sp..sp + 3]);
            let coding_codons = (sp - st) / 3;
            let coding_nt = coding_codons * 3;
            if coding_nt == 0 || st + coding_nt > l {
                continue;
            }
            let protein = translate(&oriented[st..st + coding_nt]);
            if protein.is_empty() || protein.iter().any(|&b| b == b'*') {
                continue;
            }
            let cds_end_oriented = st + coding_nt + if real_stop { 3 } else { 0 };
            if cds_end_oriented > l {
                continue;
            }
            let cds = oriented[st..cds_end_oriented].to_vec();
            let cds_len = cds.len();
            let (cds_start1, cds_end1) = if strand_plus {
                (st + 1, st + cds_len)
            } else {
                (l - st - cds_len + 1, l - st)
            };
            let start_ok = is_atg(&oriented[st..st + 3]);
            let orf = OrfPrediction {
                strand_plus,
                start0: st,
                coding_nt,
                has_stop: real_stop,
                start_ok,
                protein,
                cds,
                cds_start1,
                cds_end1,
            };
            if complete_only && !orf.is_complete() {
                continue;
            }
            let key: ScoreKey = (
                orf.protein.len(),
                if orf.is_complete() { 1 } else { 0 },
                if orf.start_ok { 1 } else { 0 },
                if orf.has_stop { 1 } else { 0 },
                if orf.strand_plus { 1 } else { 0 },
                std::cmp::Reverse(st),
            );
            let replace = match &best {
                None => true,
                Some((_, old)) => key > *old,
            };
            if replace {
                best = Some((orf, key));
            }
        }
    }
    best.map(|(o, _)| o)
}

#[derive(Debug, Clone)]
pub struct OrfSummary {
    pub n_genes: usize,
    pub n_with_orf: usize,
    pub n_complete: usize,
    pub n_without_orf: usize,
    pub n_selected_not_longest: usize,
    pub n_polished: usize,
    pub n_polish_edits: usize,
    pub longest_fa: PathBuf,
    pub transcripts_fa: PathBuf,
    pub pep_fa: PathBuf,
    pub cds_fa: PathBuf,
    pub gff3: PathBuf,
    pub tsv: PathBuf,
}

/// 参考蛋白 miniprot polish 配置（仅 `--ref` 且找到 miniprot + 参考蛋白时启用）。
pub struct OrfPolishConfig<'a> {
    pub miniprot: &'a Path,
    pub ref_proteins: &'a [(&'a str, &'a [u8])],
    pub threads: usize,
    pub remove_introns: bool,
    pub min_intron_len: usize,
}

#[derive(Debug, Clone)]
struct GeneRecord {
    gene: String,
    tx_idx: usize,
    n_isoforms: usize,
    is_longest: bool,
    pred: Option<OrfPrediction>,
    final_seq: Option<Vec<u8>>,
    polished: bool,
    polish_edits: usize,
}

fn read_gene_map(map_path: &Path) -> FxHashMap<String, String> {
    let mut out = FxHashMap::default();
    if let Ok(text) = fs::read_to_string(map_path) {
        for line in text.lines() {
            let line = line.trim_end_matches('\r');
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut parts = line.split('\t');
            let (Some(gene), Some(tx)) = (parts.next(), parts.next()) else {
                continue;
            };
            let gene = gene.trim();
            let tx = tx.trim();
            if !gene.is_empty() && !tx.is_empty() {
                out.entry(tx.to_string())
                    .or_insert_with(|| gene.to_string());
            }
        }
    }
    out
}

fn write_wrapped(w: &mut impl Write, seq: &[u8]) -> Result<(), CommonError> {
    for chunk in seq.chunks(60) {
        w.write_all(chunk)?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

fn orf_rank(p: &OrfPrediction) -> (usize, u8, u8, u8, u8) {
    (
        p.protein.len(),
        if p.is_complete() { 1 } else { 0 },
        if p.start_ok { 1 } else { 0 },
        if p.has_stop { 1 } else { 0 },
        if p.strand_plus { 1 } else { 0 },
    )
}

static POLISH_TMP_SEQ: AtomicU64 = AtomicU64::new(0);

fn run_polish_records(
    fa: &crate::guided::reference::FlatFasta,
    tx_names: &[String],
    records: &mut [GeneRecord],
    min_aa: usize,
    complete_only: bool,
    cfg: &OrfPolishConfig<'_>,
) -> Result<(usize, PolishCounts), CommonError> {
    if records.is_empty() || cfg.ref_proteins.is_empty() {
        return Ok((0, PolishCounts::default()));
    }
    let dir = std::env::temp_dir().join(format!(
        "ohoutrans_orf_polish_{}_{}",
        std::process::id(),
        POLISH_TMP_SEQ.fetch_add(1, Ordering::Relaxed)
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir)?;
    let res = (|| -> Result<(usize, PolishCounts), CommonError> {
        let target = dir.join("selected.fa");
        {
            let f = File::create(&target)?;
            let mut w = BufWriter::new(f);
            for rec in records.iter() {
                writeln!(w, ">{}", tx_names[rec.tx_idx])?;
                write_wrapped(&mut w, fa.seq(rec.tx_idx))?;
            }
            w.flush()?;
        }
        let query = dir.join("ref.faa");
        {
            let f = File::create(&query)?;
            let mut w = BufWriter::new(f);
            let mut n = 0usize;
            for (idx, (_id, seq)) in cfg.ref_proteins.iter().enumerate() {
                if seq.is_empty() {
                    continue;
                }
                writeln!(w, ">R{idx}")?;
                write_wrapped(&mut w, seq)?;
                n += 1;
            }
            w.flush()?;
            if n == 0 {
                return Ok((0, PolishCounts::default()));
            }
        }
        let paf_path = dir.join("mp.paf");
        let paf_file = File::create(&paf_path)?;
        let status = Command::new(cfg.miniprot)
            .arg("-t")
            .arg(cfg.threads.max(1).to_string())
            .arg("--trans")
            .arg(&target)
            .arg(&query)
            .stdout(Stdio::from(paf_file))
            .stderr(Stdio::null())
            .status()?;
        if !status.success() {
            return Err(CommonError::Parse(format!(
                "ORF polish miniprot failed: {:?}",
                status.code()
            )));
        }
        let text = fs::read_to_string(&paf_path)?;
        let pafs = parse_paf(&text)?;
        let mut best: FxHashMap<String, PafRec> = FxHashMap::default();
        for r in pafs {
            let better = match best.get(&r.tname) {
                None => true,
                Some(old) => (r.score, r.qe - r.qs) > (old.score, old.qe - old.qs),
            };
            if better {
                best.insert(r.tname.clone(), r);
            }
        }
        let mut n_polished = 0usize;
        let mut total = PolishCounts::default();
        for rec in records.iter_mut() {
            let tx_name = &tx_names[rec.tx_idx];
            let Some(paf) = best.get(tx_name) else {
                continue;
            };
            let Some((fixed, counts)) = repair_transcript_with_paf(
                fa.seq(rec.tx_idx),
                paf,
                cfg.remove_introns,
                cfg.min_intron_len,
            ) else {
                continue;
            };
            // 与 scripts/polish_transcripts.py 一致：参考蛋白对齐判定可修复的移码/滞留内含子直接落盘修复序列，
            // 再在修复后的转录本上重新求最长 ORF（即使新 ORF 蛋白较短也可能是正确阅读框）。
            rec.final_seq = Some(fixed);
            rec.pred = find_best_orf(rec.final_seq.as_deref().unwrap(), min_aa, complete_only);
            rec.polished = true;
            rec.polish_edits = counts.edits;
            n_polished += 1;
            total.edits += counts.edits;
            total.splice_del += counts.splice_del;
            total.f_del += counts.f_del;
            total.g_pre += counts.g_pre;
            total.g_suf += counts.g_suf;
        }
        Ok((n_polished, total))
    })();
    let _ = fs::remove_dir_all(&dir);
    res
}

/// 生成内置 ORF 输出（假定 `final_fa` 与 `<final_fa>.gene_trans_map` 已写盘）。
/// 默认从每个基因的全部 isoform 中选最长 ORF 的编码代表转录本。
pub fn write_orf_outputs(
    final_fa: &Path,
    min_aa: usize,
    complete_only: bool,
) -> Result<OrfSummary, CommonError> {
    write_orf_outputs_with_polish(final_fa, min_aa, complete_only, true, None)
}

/// 严格“最长转录本 -> 最长 ORF”兼容入口（不跨 isoform 选优）。
pub fn write_orf_outputs_selection(
    final_fa: &Path,
    min_aa: usize,
    complete_only: bool,
    select_best_isoform: bool,
) -> Result<OrfSummary, CommonError> {
    write_orf_outputs_with_polish(final_fa, min_aa, complete_only, select_best_isoform, None)
}

/// 完整入口：可选参考蛋白 miniprot polish。
pub fn write_orf_outputs_with_polish(
    final_fa: &Path,
    min_aa: usize,
    complete_only: bool,
    select_best_isoform: bool,
    polish: Option<OrfPolishConfig<'_>>,
) -> Result<OrfSummary, CommonError> {
    let fa = read_fasta_flat(final_fa)?;
    let map_path = final_fa.with_file_name(format!(
        "{}.gene_trans_map",
        final_fa
            .file_name()
            .map(|s| s.to_string_lossy().to_string())
            .unwrap_or_default()
    ));
    let gene_map = read_gene_map(&map_path);
    let n = fa.len();
    let mut tx_names: Vec<String> = Vec::with_capacity(n);
    let mut gene_order: Vec<String> = Vec::new();
    let mut gene_txs: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    for i in 0..n {
        let tx = fa.accession(i).to_string();
        let gene = gene_map.get(&tx).cloned().unwrap_or_else(|| tx.clone());
        tx_names.push(tx);
        let entry = gene_txs.entry(gene.clone()).or_default();
        if entry.is_empty() {
            gene_order.push(gene);
        }
        entry.push(i);
    }
    let longest_indices: Vec<usize> = gene_order
        .iter()
        .map(|g| {
            let idxs = &gene_txs[g];
            let mut best = idxs[0];
            for &i in idxs.iter().skip(1) {
                let li = fa.seq(i).len();
                let lb = fa.seq(best).len();
                if li > lb || (li == lb && tx_names[i].as_str() < tx_names[best].as_str()) {
                    best = i;
                }
            }
            best
        })
        .collect();

    let groups: Vec<(String, Vec<usize>, usize)> = gene_order
        .iter()
        .enumerate()
        .map(|(gi, g)| (g.clone(), gene_txs[g].clone(), longest_indices[gi]))
        .collect();
    let mut records: Vec<GeneRecord> = groups
        .par_iter()
        .map(|(gene, idxs, longest)| {
            if select_best_isoform {
                let mut best: Option<(OrfPrediction, usize)> = None;
                for &i in idxs {
                    if let Some(p) = find_best_orf(fa.seq(i), min_aa, complete_only) {
                        let replace = match &best {
                            None => true,
                            Some((bp, bi)) => {
                                let r = orf_rank(&p);
                                let br = orf_rank(bp);
                                if r != br {
                                    r > br
                                } else {
                                    tx_names[i].as_str() < tx_names[*bi].as_str()
                                }
                            }
                        };
                        if replace {
                            best = Some((p, i));
                        }
                    }
                }
                let (tx_idx, pred) = match best {
                    Some((p, i)) => (i, Some(p)),
                    None => (*longest, None),
                };
                GeneRecord {
                    gene: gene.clone(),
                    tx_idx,
                    n_isoforms: idxs.len(),
                    is_longest: tx_idx == *longest,
                    pred,
                    final_seq: None,
                    polished: false,
                    polish_edits: 0,
                }
            } else {
                let i = *longest;
                let p = find_best_orf(fa.seq(i), min_aa, complete_only);
                GeneRecord {
                    gene: gene.clone(),
                    tx_idx: i,
                    n_isoforms: idxs.len(),
                    is_longest: true,
                    pred: p,
                    final_seq: None,
                    polished: false,
                    polish_edits: 0,
                }
            }
        })
        .collect();
    records.sort_by_key(|r| r.tx_idx);

    let mut n_polished = 0usize;
    let mut polish_counts = PolishCounts::default();
    if let Some(cfg) = polish {
        match run_polish_records(&fa, &tx_names, &mut records, min_aa, complete_only, &cfg) {
            Ok((np, pc)) => {
                n_polished = np;
                polish_counts = pc;
            }
            Err(e) => {
                eprintln!(
                    "WARNING: 参考蛋白 transcript polish 失败，保留未 polish 的 ORF 输出: {e}"
                );
            }
        }
    }

    let final_name = final_fa
        .file_name()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_else(|| "out.ohoutrans.fasta".to_string());
    let stem = final_name
        .strip_suffix(".fasta")
        .unwrap_or(&final_name)
        .to_string();
    let parent = final_fa.parent().unwrap_or_else(|| Path::new("."));
    let longest_fa = parent.join(format!("{stem}.longest.fa"));
    let transcripts_fa = parent.join(format!("{stem}.orf.transcripts.fa"));
    let pep_fa = parent.join(format!("{stem}.orf.pep.fa"));
    let cds_fa = parent.join(format!("{stem}.orf.cds.fa"));
    let gff3 = parent.join(format!("{stem}.orf.gff3"));
    let tsv = parent.join(format!("{stem}.orf.tsv"));

    {
        let mut sorted_longest = longest_indices.clone();
        sorted_longest.sort_unstable();
        let f = File::create(&longest_fa)?;
        let mut w = BufWriter::new(f);
        for &i in &sorted_longest {
            writeln!(w, ">{}", tx_names[i])?;
            write_wrapped(&mut w, fa.seq(i))?;
        }
        w.flush()?;
    }
    {
        let f = File::create(&transcripts_fa)?;
        let mut w = BufWriter::new(f);
        for rec in &records {
            let seq = rec
                .final_seq
                .as_deref()
                .unwrap_or_else(|| fa.seq(rec.tx_idx));
            writeln!(w, ">{}", tx_names[rec.tx_idx])?;
            write_wrapped(&mut w, seq)?;
        }
        w.flush()?;
    }
    let mut n_with_orf = 0usize;
    let mut n_complete = 0usize;
    {
        let f = File::create(&pep_fa)?;
        let mut w = BufWriter::new(f);
        for rec in &records {
            if let Some(p) = &rec.pred {
                writeln!(w, ">{}", tx_names[rec.tx_idx])?;
                write_wrapped(&mut w, &p.protein)?;
            }
        }
        w.flush()?;
    }
    {
        let f = File::create(&cds_fa)?;
        let mut w = BufWriter::new(f);
        for rec in &records {
            if let Some(p) = &rec.pred {
                writeln!(w, ">{}", tx_names[rec.tx_idx])?;
                write_wrapped(&mut w, &p.cds)?;
            }
        }
        w.flush()?;
    }
    {
        let f = File::create(&gff3)?;
        let mut w = BufWriter::new(f);
        w.write_all(b"##gff-version 3\n")?;
        w.write_all(b"# ohoutrans built-in ORF predictions on transcript sequences (seqid = transcript ID; 1-based inclusive)\n")?;
        for rec in &records {
            let Some(p) = &rec.pred else { continue };
            n_with_orf += 1;
            if p.is_complete() {
                n_complete += 1;
            }
            let tx = &tx_names[rec.tx_idx];
            let gene = &rec.gene;
            let tx_len = rec
                .final_seq
                .as_ref()
                .map(|s| s.len())
                .unwrap_or_else(|| fa.seq(rec.tx_idx).len());
            let strand = if p.strand_plus { '+' } else { '-' };
            let orf_name = format!("ORF type:{} ({strand})", p.orf_type());
            writeln!(
                w,
                "{}\tohoutrans_orf\tgene\t1\t{}\t.\t{}\t.\tID=GENE.{};Name=\"{}\"",
                tx, tx_len, strand, tx, orf_name
            )?;
            writeln!(
                w,
                "{}\tohoutrans_orf\tmRNA\t1\t{}\t.\t{}\t.\tID={}.orf1;Parent=GENE.{};gene_id={};Name=\"{}\"",
                tx, tx_len, strand, tx, tx, gene, orf_name
            )?;
            writeln!(
                w,
                "{}\tohoutrans_orf\texon\t1\t{}\t.\t{}\t.\tID={}.orf1.exon1;Parent={}.orf1",
                tx, tx_len, strand, tx, tx
            )?;
            let mut attrs = format!("ID=cds.{}.orf1;Parent={}.orf1", tx, tx);
            if !p.start_ok {
                attrs.push_str(";5_prime_partial=true");
            }
            if !p.has_stop {
                attrs.push_str(";3_prime_partial=true");
            }
            writeln!(
                w,
                "{}\tohoutrans_orf\tCDS\t{}\t{}\t.\t{}\t0\t{}",
                tx, p.cds_start1, p.cds_end1, strand, attrs
            )?;
        }
        w.flush()?;
    }
    {
        let f = File::create(&tsv)?;
        let mut w = BufWriter::new(f);
        w.write_all(b"gene_id\ttranscript_id\ttranscript_len\tn_isoforms\tselected_is_longest\tpolished\tpolish_edits\torf_status\torf_type\tstrand\torf_start\torf_end\tprotein_len\tstart_codon\tstop_codon\n")?;
        for rec in &records {
            let tx = &tx_names[rec.tx_idx];
            let gene = &rec.gene;
            let tx_len = rec
                .final_seq
                .as_ref()
                .map(|s| s.len())
                .unwrap_or_else(|| fa.seq(rec.tx_idx).len());
            let n_iso = rec.n_isoforms;
            let is_longest = if rec.is_longest { "yes" } else { "no" };
            let polished = if rec.polished { "yes" } else { "no" };
            if let Some(p) = &rec.pred {
                writeln!(
                    w,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\tok\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    gene,
                    tx,
                    tx_len,
                    n_iso,
                    is_longest,
                    polished,
                    rec.polish_edits,
                    p.orf_type(),
                    if p.strand_plus { "+" } else { "-" },
                    p.cds_start1,
                    p.cds_end1,
                    p.protein.len(),
                    if p.start_ok { "yes" } else { "no" },
                    if p.has_stop { "yes" } else { "no" },
                )?;
            } else {
                writeln!(
                    w,
                    "{}\t{}\t{}\t{}\t{}\t{}\t{}\tno_orf\t\t\t\t\t\t\t",
                    gene, tx, tx_len, n_iso, is_longest, polished, rec.polish_edits
                )?;
            }
        }
        w.flush()?;
    }
    let n_genes = records.len();
    let n_selected_not_longest = records.iter().filter(|r| !r.is_longest).count();
    let summary = OrfSummary {
        n_genes,
        n_with_orf,
        n_complete,
        n_without_orf: n_genes.saturating_sub(n_with_orf),
        n_selected_not_longest,
        n_polished,
        n_polish_edits: polish_counts.edits,
        longest_fa,
        transcripts_fa,
        pep_fa,
        cds_fa,
        gff3,
        tsv,
    };
    eprintln!(
        "-- built-in ORF: genes {} (with_orf {}: complete {} / partial {}; no_orf {}; selected_non-longest isoform {}; polish {} tx / {} edits [splice {}, F {}, G {}]), outputs {}.longest.fa / .orf.transcripts.fa / .orf.pep.fa / .orf.cds.fa / .orf.gff3 / .orf.tsv",
        summary.n_genes,
        summary.n_with_orf,
        summary.n_complete,
        summary.n_with_orf.saturating_sub(summary.n_complete),
        summary.n_without_orf,
        summary.n_selected_not_longest,
        summary.n_polished,
        summary.n_polish_edits,
        polish_counts.splice_del,
        polish_counts.f_del,
        polish_counts.g_pre + polish_counts.g_suf,
        stem
    );
    Ok(summary)
}

/// 主流程入口（classic / 无参考蛋白可用时）：仅纯 Rust ORF，不做参考蛋白 polish。
pub fn maybe_write_orf_outputs(
    final_fa: &Path,
    args: &OhoutransArgs,
) -> Result<Option<OrfSummary>, CommonError> {
    if !args.orf {
        return Ok(None);
    }
    write_orf_outputs_with_polish(
        final_fa,
        args.orf_min_aa,
        args.orf_complete_only,
        !args.orf_longest_transcript,
        None,
    )
    .map(Some)
}

/// 有参模式入口：若启用 --orf-polish 且提供 miniprot + 参考蛋白，对编码代表转录本先做参考蛋白 polish 再 ORF。
pub fn maybe_write_orf_outputs_guided(
    final_fa: &Path,
    args: &OhoutransArgs,
    ref_proteins: &[(&str, &[u8])],
    miniprot: Option<&Path>,
) -> Result<Option<OrfSummary>, CommonError> {
    if !args.orf {
        return Ok(None);
    }
    let polish = if args.orf_polish && !ref_proteins.is_empty() {
        miniprot.map(|bin| OrfPolishConfig {
            miniprot: bin,
            ref_proteins,
            threads: args.cpu.max(1),
            remove_introns: true,
            min_intron_len: 20,
        })
    } else {
        None
    };
    write_orf_outputs_with_polish(
        final_fa,
        args.orf_min_aa,
        args.orf_complete_only,
        !args.orf_longest_transcript,
        polish,
    )
    .map(Some)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wrap_utr(seq: &str, left: &str, right: &str) -> Vec<u8> {
        format!("{left}{seq}{right}").into_bytes()
    }

    #[test]
    fn translates_and_finds_complete_orf() {
        let seq = wrap_utr("ATGAAATAA", "CCC", "GGG");
        let p = find_best_orf(&seq, 3, true).expect("complete orf");
        assert_eq!(p.orf_type(), "complete");
        assert_eq!(p.protein, b"MK");
        assert_eq!(p.cds, b"ATGAAATAA");
        assert!(p.strand_plus);
        assert!(p.start_ok && p.has_stop);
    }

    #[test]
    fn finds_reverse_strand_orf_and_coords() {
        let coding = b"ATGAAATAA";
        let mut seq = revcomp(coding);
        seq.extend_from_slice(b"CCC");
        // forward sequence contains no complete ORF; use complete-only to avoid tiny reverse artifacts
        let p = find_best_orf(&seq, 3, true).expect("minus orf");
        assert!(!p.strand_plus);
        assert_eq!(p.orf_type(), "complete");
        assert_eq!(p.protein, b"MK");
        // forward 1-based CDS coordinates should be 1..=9
        assert_eq!((p.cds_start1, p.cds_end1), (1, 9));
    }

    #[test]
    fn allows_partial_and_complete_only_mode() {
        // no ATG..stop complete ORF on either strand, but partial stop-to-stop ORFs exist in partial mode
        let seq = b"CCCAAATAA";
        let p = find_best_orf(seq, 1, false).expect("partial/internal");
        assert!(!p.is_complete());
        assert!(find_best_orf(seq, 1, true).is_none());
        // 3' partial: ATG start but no in-frame stop; complete-only must reject
        let seq2 = b"ATGAAA";
        assert!(find_best_orf(seq2, 1, true).is_none());
        let p2 = find_best_orf(seq2, 1, false).expect("3prime partial");
        assert!(p2.start_ok && !p2.has_stop);
    }

    #[test]
    fn min_aa_filter_matches_td_codon_counting() {
        // ATG + 98 codons + TAA => protein 99 aa; TD -m 100 counts terminal stop -> accepted
        let mut s = b"ATG".to_vec();
        s.extend(std::iter::repeat(b'A').take(98 * 3)); // 98 AAA -> K
        s.extend_from_slice(b"TAA");
        let p99 = find_best_orf(&s, 100, true);
        assert_eq!(p99.expect("99aa+stop accepted").protein.len(), 99);
        assert!(find_best_orf(&s, 101, true).is_none());
        // 98 aa + stop (99 codons) rejected by -m 100
        let mut s2 = b"ATG".to_vec();
        s2.extend(std::iter::repeat(b'A').take(97 * 3));
        s2.extend_from_slice(b"TAA");
        assert!(find_best_orf(&s2, 100, true).is_none());
    }

    #[test]
    fn writes_outputs_for_longest_transcript() {
        let dir = std::env::temp_dir().join(format!("ohoutrans_orf_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let fa_path = dir.join("out.ohoutrans.fasta");
        let map_path = dir.join("out.ohoutrans.fasta.gene_trans_map");
        let long_orf = format!("ATG{}TAA", "AAA".repeat(120));
        let short_seq = "ATGAAATAA";
        fs::write(
            &fa_path,
            format!(
                ">g1_i1\n{}\n>g1_i2\n{}\n>g2_i1\n{}\n",
                short_seq, long_orf, short_seq
            ),
        )
        .unwrap();
        fs::write(&map_path, "g1\tg1_i1\ng1\tg1_i2\ng2\tg2_i1\n").unwrap();
        let sum = write_orf_outputs(&fa_path, 100, true).unwrap();
        assert_eq!(sum.n_genes, 2);
        assert_eq!(sum.n_with_orf, 1);
        assert_eq!(sum.n_complete, 1);
        let pep = fs::read_to_string(&sum.pep_fa).unwrap();
        assert!(pep.contains(">g1_i2\nM"), "{pep}");
        assert!(pep.len() > 100);
        let gff = fs::read_to_string(&sum.gff3).unwrap();
        assert!(gff.contains("gene"), "{gff}");
        assert!(gff.contains("CDS"), "{gff}");
        assert!(!gff.contains("5_prime_partial=true"), "{gff}");
        let tsv = fs::read_to_string(&sum.tsv).unwrap();
        assert!(tsv.contains("g1\tg1_i2\t"), "{tsv}");
        assert!(tsv.contains("g2\tg2_i1\t"), "{tsv}");
        assert!(tsv.contains("no_orf"), "{tsv}");
        let longest = fs::read_to_string(&sum.longest_fa).unwrap();
        assert!(longest.contains(">g1_i2\n") && !longest.contains(">g1_i1\n"));
        let selected = fs::read_to_string(&sum.transcripts_fa).unwrap();
        assert!(selected.contains(">g1_i2\n") && selected.contains(">g2_i1\n"));
        let cds = fs::read_to_string(&sum.cds_fa).unwrap();
        assert!(cds.starts_with(">g1_i2\n"));
        let _ = fs::remove_dir_all(&dir);
    }

    fn dummy_paf(cs: &str, tlen: usize, minus: bool) -> PafRec {
        PafRec {
            qname: "Q".to_string(),
            qs: 0,
            qe: 10,
            minus,
            tname: "tx".to_string(),
            tlen: tlen as i64,
            tstart: 0,
            tend: tlen as i64,
            score: 100,
            cs: Some(cs.to_string()),
        }
    }

    #[test]
    fn polish_f_del_repairs_frameshift() {
        // view: ATG AAAA TAA (10 nt); delete one extra A via cs :1-a:2 -> ATG AAA TAA
        let tx = b"ATGAAAATAA";
        let paf = dummy_paf(":1-a:2", tx.len(), false);
        let (fixed, counts) = repair_transcript_with_paf(tx, &paf, true, 20).expect("repair");
        assert_eq!(fixed, b"ATGAAATAA");
        assert_eq!(counts.f_del, 1);
        assert_eq!(counts.edits, 1);
    }

    #[test]
    fn polish_g_ins_repairs_codon() {
        // view: ATG A TAA (7 nt): cs :1*aK:1 -> insert "AA" after A, ATG AAA TAA
        let tx = b"ATGATAA";
        let paf = dummy_paf(":1*aK:1", tx.len(), false);
        let (fixed, counts) = repair_transcript_with_paf(tx, &paf, true, 20).expect("repair");
        assert_eq!(fixed, b"ATGAAATAA");
        assert_eq!(counts.g_suf, 1);
        assert_eq!(counts.edits, 1);
    }

    #[test]
    fn polish_removes_short_intron_and_respects_length_threshold() {
        // view: ATG + 24nt + TAA (30 nt): cs :1~gt24ag:1 -> remove 24 nt intron
        let tx = format!("ATG{}TAA", "G".repeat(24));
        let tx = tx.as_bytes();
        let paf = dummy_paf(":1~gt24ag:1", tx.len(), false);
        let (fixed, counts) = repair_transcript_with_paf(tx, &paf, true, 20).expect("repair");
        assert_eq!(fixed, b"ATGTAA");
        assert_eq!(counts.splice_del, 1);
        // below min_intron_len -> skip
        assert!(repair_transcript_with_paf(tx, &paf, true, 25).is_none());
        // remove_introns=false -> skip (contains ~)
        assert!(repair_transcript_with_paf(tx, &paf, false, 20).is_none());
    }

    #[test]
    fn selects_coding_isoform_over_longest_transcript_and_fallback_flag() {
        let dir =
            std::env::temp_dir().join(format!("ohoutrans_orf_isoform_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let d1 = dir.join("best");
        fs::create_dir_all(&d1).unwrap();
        let fa_path = d1.join("out.ohoutrans.fasta");
        let map_path = d1.join("out.ohoutrans.fasta.gene_trans_map");
        let long_noncoding = "CCC".repeat(200);
        let short_coding = format!("ATG{}TAA", "AAA".repeat(10));
        fs::write(
            &fa_path,
            format!(">g1_i1\n{}\n>g1_i2\n{}\n", long_noncoding, short_coding),
        )
        .unwrap();
        fs::write(&map_path, "g1\tg1_i1\ng1\tg1_i2\n").unwrap();
        let sum = write_orf_outputs(&fa_path, 5, true).unwrap();
        assert_eq!(sum.n_genes, 1);
        assert_eq!(sum.n_with_orf, 1);
        assert_eq!(sum.n_selected_not_longest, 1);
        assert!(fs::read_to_string(&sum.longest_fa)
            .unwrap()
            .contains(">g1_i1\n"));
        assert!(fs::read_to_string(&sum.transcripts_fa)
            .unwrap()
            .contains(">g1_i2\n"));
        let pep = fs::read_to_string(&sum.pep_fa).unwrap();
        assert!(pep.starts_with(">g1_i2\nM"), "{pep}");
        let tsv = fs::read_to_string(&sum.tsv).unwrap();
        assert!(
            tsv.contains("g1\tg1_i2\t36\t2\tno\tno\t0\tok\tcomplete\t+"),
            "{tsv}"
        );

        // strict longest transcript mode: 600nt noncoding isoform has no complete ORF
        let d2 = dir.join("longest_only");
        fs::create_dir_all(&d2).unwrap();
        let fa2 = d2.join("out.ohoutrans.fasta");
        let map2 = d2.join("out.ohoutrans.fasta.gene_trans_map");
        fs::copy(&fa_path, &fa2).unwrap();
        fs::copy(&map_path, &map2).unwrap();
        let sum2 = write_orf_outputs_selection(&fa2, 5, true, false).unwrap();
        assert_eq!(sum2.n_with_orf, 0);
        assert_eq!(sum2.n_selected_not_longest, 0);
        let tsv2 = fs::read_to_string(&sum2.tsv).unwrap();
        assert!(
            tsv2.contains("g1\tg1_i1\t600\t2\tyes\tno\t0\tno_orf"),
            "{tsv2}"
        );
        let _ = fs::remove_dir_all(&dir);
    }
}
