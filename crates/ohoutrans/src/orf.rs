//! 内置纯 Rust ORF 预测（TransDecoder_rs 轻量版）：每基因最长转录本 + 最长转录本最长 ORF。
//!
//! 默认在 ohoutrans 写主 fasta / gene_trans_map 后自动运行（`--orf` 默认开，`--no-orf` 关闭），
//! 产物（与主输出同目录、同前缀 `<stem>`，其中 `<stem>` 是 `<out>.ohoutrans`）：
//! - `<stem>.longest.fa`        每基因最长转录本（按 `gene_trans_map` 的 gene_id 分组；等长按 transcript 名升序）
//! - `<stem>.orf.pep.fa`        最长 ORF 翻译蛋白（不含末端 stop `*`）
//! - `<stem>.orf.cds.fa`        最长 ORF CDS 核酸（与蛋白同阅读方向；complete ORF 含末端 stop 密码子）
//! - `<stem>.orf.gff3`          在转录本序列坐标系上的 gene/mRNA/exon/CDS（CDS 标 partial 属性）
//! - `<stem>.orf.tsv`           每基因一行审计表（gene/transcript/长度/ORF 类型/坐标/长度）
//!
//! ORF 规则与 TransDecoder LongOrfs (`Longest_orf.pm`, `-m` 默认 100) 保持一致：
//! - 正反两条链 6 个阅读框；
//! - 允许 5'/3' partial 与 internal stop-to-stop ORF（`--orf-complete-only` 只保留完整 ATG..stop）；
//! - 每个起始（所有 ATG，加 partial 模式的转录本 5' 端 3 个框位）取同框下一个 stop（含 3' 端 partial 哨兵），
//!   按 TD 的 `int((abs(start-stop)+1)/3)` 口径过滤 `--orf-min-aa`（默认 100）；
//! - 每个转录本选蛋白最长 ORF（并列按 complete > start_ok > stop_ok > 正链 > 起点小 次序）。

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

use rayon::prelude::*;
use rustc_hash::FxHashMap;

use ohoutrans_common::error::CommonError;

use crate::args::OhoutransArgs;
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
    pub longest_fa: PathBuf,
    pub transcripts_fa: PathBuf,
    pub pep_fa: PathBuf,
    pub cds_fa: PathBuf,
    pub gff3: PathBuf,
    pub tsv: PathBuf,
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

/// 生成内置 ORF 输出（假定 `final_fa` 与 `<final_fa>.gene_trans_map` 已写盘）。
/// 默认从每个基因的全部 isoform 中选最长 ORF 的编码代表转录本。
pub fn write_orf_outputs(
    final_fa: &Path,
    min_aa: usize,
    complete_only: bool,
) -> Result<OrfSummary, CommonError> {
    write_orf_outputs_selection(final_fa, min_aa, complete_only, true)
}

/// `select_best_isoform=false` 时回退为严格“每基因最长转录本 -> 最长 ORF”。
pub fn write_orf_outputs_selection(
    final_fa: &Path,
    min_aa: usize,
    complete_only: bool,
    select_best_isoform: bool,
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

    // 每个基因返回: (gene, selected_tx_idx, n_isoforms, selected_is_longest, pred)
    let groups: Vec<(String, Vec<usize>, usize)> = gene_order
        .iter()
        .enumerate()
        .map(|(gi, g)| (g.clone(), gene_txs[g].clone(), longest_indices[gi]))
        .collect();
    let mut records: Vec<(String, usize, usize, bool, Option<OrfPrediction>)> = groups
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
                match best {
                    Some((p, i)) => (gene.clone(), i, idxs.len(), i == *longest, Some(p)),
                    None => (gene.clone(), *longest, idxs.len(), true, None),
                }
            } else {
                let i = *longest;
                let p = find_best_orf(fa.seq(i), min_aa, complete_only);
                (gene.clone(), i, idxs.len(), true, p)
            }
        })
        .collect();
    records.sort_by_key(|r| r.1);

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

    // 1) 每基因真正最长转录本（按主 fasta 顺序）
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
    // 2) 选中的编码代表转录本（默认最长 ORF isoform；无 ORF 时回退最长转录本）
    {
        let f = File::create(&transcripts_fa)?;
        let mut w = BufWriter::new(f);
        for rec in &records {
            let i = rec.1;
            writeln!(w, ">{}", tx_names[i])?;
            write_wrapped(&mut w, fa.seq(i))?;
        }
        w.flush()?;
    }
    // 3) 蛋白
    let mut n_with_orf = 0usize;
    let mut n_complete = 0usize;
    {
        let f = File::create(&pep_fa)?;
        let mut w = BufWriter::new(f);
        for rec in &records {
            if let Some(p) = &rec.4 {
                writeln!(w, ">{}", tx_names[rec.1])?;
                write_wrapped(&mut w, &p.protein)?;
            }
        }
        w.flush()?;
    }
    // 4) CDS
    {
        let f = File::create(&cds_fa)?;
        let mut w = BufWriter::new(f);
        for rec in &records {
            if let Some(p) = &rec.4 {
                writeln!(w, ">{}", tx_names[rec.1])?;
                write_wrapped(&mut w, &p.cds)?;
            }
        }
        w.flush()?;
    }
    // 5) GFF3
    {
        let f = File::create(&gff3)?;
        let mut w = BufWriter::new(f);
        w.write_all(b"##gff-version 3\n")?;
        w.write_all(b"# ohoutrans built-in ORF predictions on transcript sequences (seqid = transcript ID; 1-based inclusive)\n")?;
        for rec in &records {
            let Some(p) = &rec.4 else { continue };
            n_with_orf += 1;
            if p.is_complete() {
                n_complete += 1;
            }
            let i = rec.1;
            let tx = &tx_names[i];
            let gene = &rec.0;
            let tx_len = fa.seq(i).len();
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
    // 6) TSV audit
    {
        let f = File::create(&tsv)?;
        let mut w = BufWriter::new(f);
        w.write_all(b"gene_id\ttranscript_id\ttranscript_len\tn_isoforms\tselected_is_longest\torf_status\torf_type\tstrand\torf_start\torf_end\tprotein_len\tstart_codon\tstop_codon\n")?;
        for rec in &records {
            let i = rec.1;
            let tx = &tx_names[i];
            let gene = &rec.0;
            let tx_len = fa.seq(i).len();
            let n_iso = rec.2;
            let is_longest = if rec.3 { "yes" } else { "no" };
            if let Some(p) = &rec.4 {
                writeln!(
                    w,
                    "{}\t{}\t{}\t{}\t{}\tok\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                    gene,
                    tx,
                    tx_len,
                    n_iso,
                    is_longest,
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
                    "{}\t{}\t{}\t{}\t{}\tno_orf\t\t\t\t\t\t\t",
                    gene, tx, tx_len, n_iso, is_longest
                )?;
            }
        }
        w.flush()?;
    }
    let n_genes = records.len();
    let n_selected_not_longest = records.iter().filter(|r| !r.3).count();
    let summary = OrfSummary {
        n_genes,
        n_with_orf,
        n_complete,
        n_without_orf: n_genes.saturating_sub(n_with_orf),
        n_selected_not_longest,
        longest_fa,
        transcripts_fa,
        pep_fa,
        cds_fa,
        gff3,
        tsv,
    };
    eprintln!(
        "-- built-in ORF: genes {} (with_orf {}: complete {} / partial {}; no_orf {}; selected_non-longest isoform {}), outputs {}.longest.fa / .orf.transcripts.fa / .orf.pep.fa / .orf.cds.fa / .orf.gff3 / .orf.tsv",
        summary.n_genes,
        summary.n_with_orf,
        summary.n_complete,
        summary.n_with_orf.saturating_sub(summary.n_complete),
        summary.n_without_orf,
        summary.n_selected_not_longest,
        stem
    );
    Ok(summary)
}

/// 主流程入口：根据 args 开关调用内置 ORF 预测（默认开）。
pub fn maybe_write_orf_outputs(
    final_fa: &Path,
    args: &OhoutransArgs,
) -> Result<Option<OrfSummary>, CommonError> {
    if !args.orf {
        return Ok(None);
    }
    write_orf_outputs_selection(
        final_fa,
        args.orf_min_aa,
        args.orf_complete_only,
        !args.orf_longest_transcript,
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
            tsv.contains("g1\tg1_i2\t36\t2\tno\tok\tcomplete\t+"),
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
        assert!(tsv2.contains("g1\tg1_i1\t600\t2\tyes\tno_orf"), "{tsv2}");
        let _ = fs::remove_dir_all(&dir);
    }
}
