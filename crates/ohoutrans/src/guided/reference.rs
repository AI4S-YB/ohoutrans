//! 有参模式的统一参考目录（`RefCatalog`）：把「参考基因组 + GFF3/GTF」和「参考转录本/CDS FASTA」
//! 两种输入统一成按基因转录链方向（5'→3'）排列的外显子拼接坐标轴。
//!
//! 坐标约定（全 guided 模块统一）：
//! - `RefLocus::exonic_seq` 是 locus 外显子序列（转录方向 5'→3'），坐标即字节下标。
//! - `exon_ranges` 给出各个合并外显子在 `exonic_seq` 内的区间，作为精确位置索引段。
//! - `junc_arena` / `junc_spans` 存放注释跨外显子 junction 片段（只投基因票、不给精确坐标）。
//! - `ref_protein` 为代表拼接 CDS **完整拼接后从 0 位整体翻译**的氨基酸序列（ASCII 字母，遇首个 stop 截断；
//!   不逐段跳 phase，避免丢跨外显子密码子）。`protein_seg_aa` / `protein_seg_nt0` 平行给出各连续 CDS 段的
//!   AA 区间 `[aa0, aa1)` 与段首密码子首碱基在 locus exonic 轴上的位置——段内任意 AA `a` 的参考核苷酸位置为
//!   `nt0 + 3 * (a - aa0)`。

use std::io::{BufRead, Read};
use std::path::Path;

use ohoutrans_common::error::CommonError;
use ohoutrans_common::io_util::open_maybe_gz;
use rustc_hash::{FxHashMap, FxHashSet};

use super::kmer2::revcomp_into;

pub const AA_LETTERS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// 标准密码子翻译：`c` 为 3 个碱基，返回 `AA_LETTERS` 下标（0..19），stop 或非 ACGT 返回 `>=20`（31）。
pub fn codon_aa_index(c: &[u8]) -> usize {
    const T: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    let bits = |b: u8| -> Option<usize> {
        match b {
            b'T' | b't' => Some(0),
            b'C' | b'c' => Some(1),
            b'A' | b'a' => Some(2),
            b'G' | b'g' => Some(3),
            _ => None,
        }
    };
    let (Some(b0), Some(b1), Some(b2)) = (bits(c[0]), bits(c[1]), bits(c[2])) else {
        return 31;
    };
    let letter = T[(b0 << 4) | (b1 << 2) | b2];
    AA_LETTERS.iter().position(|&x| x == letter).unwrap_or(31)
}

/// 平坦序列集合：所有序列拼接在一块字节缓冲里，仅记录 `(start, len)` 区间，零逐条 Vec 分配。
#[derive(Default, Clone, Debug)]
pub struct SeqList {
    pub data: Vec<u8>,
    pub spans: Vec<(u32, u32)>,
}

impl SeqList {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn push(&mut self, bytes: &[u8]) -> usize {
        let start = self.data.len() as u32;
        self.data.extend_from_slice(bytes);
        self.spans.push((start, bytes.len() as u32));
        self.spans.len() - 1
    }

    pub fn get(&self, i: usize) -> &[u8] {
        let (s, l) = self.spans[i];
        &self.data[s as usize..(s + l) as usize]
    }

    pub fn len(&self) -> usize {
        self.spans.len()
    }

    pub fn is_empty(&self) -> bool {
        self.spans.is_empty()
    }

    pub fn clear(&mut self) {
        self.data.clear();
        self.spans.clear();
    }
}

/// 全文件读入字节后切片的 FASTA（一次 `read_to_end`，所有序列大写存入 `SeqList`，名字存一个 arena）。
pub struct FlatFasta {
    pub seqs: SeqList,
    names: Vec<u8>,
    name_spans: Vec<(u32, u32)>,
}

impl FlatFasta {
    pub fn len(&self) -> usize {
        self.seqs.len()
    }

    pub fn name(&self, i: usize) -> &str {
        let (s, l) = self.name_spans[i];
        std::str::from_utf8(&self.names[s as usize..(s + l) as usize]).unwrap_or("")
    }

    pub fn accession(&self, i: usize) -> &str {
        self.name(i)
            .split(|c: char| c.is_whitespace())
            .next()
            .unwrap_or("")
    }

    pub fn seq(&self, i: usize) -> &[u8] {
        self.seqs.get(i)
    }
}

pub fn read_fasta_flat(path: &Path) -> Result<FlatFasta, CommonError> {
    let mut r = open_maybe_gz(path)?;
    let mut raw = Vec::new();
    r.read_to_end(&mut raw)?;
    let mut seqs = SeqList::new();
    let mut names = Vec::new();
    let mut name_spans = Vec::new();
    let mut have_header = false;
    for line in raw.split(|&b| b == b'\n') {
        let line = if line.last() == Some(&b'\r') { &line[..line.len() - 1] } else { line };
        if line.is_empty() || line[0] == b';' {
            continue;
        }
        if line[0] == b'>' {
            have_header = true;
            let n0 = names.len();
            names.extend_from_slice(&line[1..]);
            name_spans.push((n0 as u32, (names.len() - n0) as u32));
            seqs.spans.push((seqs.data.len() as u32, 0));
        } else if have_header {
            for &b in line {
                if !b.is_ascii_whitespace() {
                    seqs.data.push(b.to_ascii_uppercase());
                }
            }
            if let Some(last) = seqs.spans.last_mut() {
                last.1 = (seqs.data.len() - last.0 as usize) as u32;
            }
        } else {
            return Err(CommonError::FastaFormat(format!(
                "非注释行出现在首个 '>' 之前: {}",
                path.display()
            )));
        }
    }
    Ok(FlatFasta {
        seqs,
        names,
        name_spans,
    })
}

#[derive(Debug, Clone)]
pub struct RefLocus {
    pub id: String,
    pub exonic_seq: Vec<u8>,
    /// 各独立外显子体（或 FASTA 模式下每条参考序列）在 `exonic_seq` 内的区间 `(lo, hi)`（精确坐标索引段）。
    pub exon_ranges: Vec<(usize, usize)>,
    /// 本基因参考 transcript 的相邻外显子在 `exon_ranges` 中的下标对（升序去重；FASTA 模式可为空）。
    pub ann_exon_adj: Vec<(u32, u32)>,
    /// junction 字符串在 `RefCatalog::junc_arena` 中的区间 `(start, end)`（只投基因票的索引段）。
    pub junc_spans: Vec<(usize, usize)>,
    /// 代表蛋白 AA 字母序列。
    pub ref_protein: Vec<u8>,
    /// 平行数组：各 CDS exon 段在 `ref_protein` 中的 AA 区间 `[aa0, aa1)`。
    pub protein_seg_aa: Vec<(usize, usize)>,
    /// 平行数组：各 AA 段首密码子首碱基在 locus exonic 轴上的位置。
    pub protein_seg_nt0: Vec<usize>,
}

impl RefLocus {
    pub fn exonic_len(&self) -> usize {
        self.exonic_seq.len()
    }

    /// 是否为注释支持的相邻外显子连接。
    pub fn has_ann_adj(&self, ex_a: u32, ex_b: u32) -> bool {
        self.ann_exon_adj.binary_search(&(ex_a, ex_b)).is_ok()
    }

    /// 给定 locus exonic 坐标位置返回所在外显子的下标（`exon_ranges` 按 `lo` 升序）。
    pub fn exon_index_at(&self, pos: usize) -> Option<u32> {
        let p = self.exon_ranges.partition_point(|&(lo, _)| lo <= pos);
        if p == 0 {
            return None;
        }
        let (lo, hi) = self.exon_ranges[p - 1];
        if pos >= lo && pos < hi {
            Some((p - 1) as u32)
        } else {
            None
        }
    }

    pub fn locus_nt_of_aa(&self, aa: usize) -> Option<usize> {
        let p = self.protein_seg_aa.partition_point(|&(_, e)| e <= aa);
        if p >= self.protein_seg_aa.len() {
            return None;
        }
        let (a0, a1) = self.protein_seg_aa[p];
        if aa < a0 || aa >= a1 {
            return None;
        }
        Some(self.protein_seg_nt0[p] + 3 * (aa - a0))
    }
}

pub struct RefCatalog {
    pub loci: Vec<RefLocus>,
    pub junc_arena: Vec<u8>,
    pub is_genome: bool,
}

/// 建索引用的一段参考切片：`bytes` 是连续序列，`locus_idx` 所属基因，`exonic_base` 若 Some(base)
/// 表示 `bytes[k]` 的 exonic 坐标就是 `base + k`（精确位置），None 表示只投基因票不给精确位置。
pub struct IndexSegment<'a> {
    pub bytes: &'a [u8],
    pub locus_idx: usize,
    pub exonic_base: Option<usize>,
}

impl RefCatalog {
    pub fn index_segments(&self) -> Vec<IndexSegment<'_>> {
        let mut out = Vec::new();
        for (li, l) in self.loci.iter().enumerate() {
            for &(lo, hi) in &l.exon_ranges {
                if hi > lo {
                    out.push(IndexSegment {
                        bytes: &l.exonic_seq[lo..hi],
                        locus_idx: li,
                        exonic_base: Some(lo),
                    });
                }
            }
            for &(s, e) in &l.junc_spans {
                out.push(IndexSegment {
                    bytes: &self.junc_arena[s..e],
                    locus_idx: li,
                    exonic_base: None,
                });
            }
        }
        out
    }
}

pub fn sanitize_id(raw: &str) -> String {
    let mut out = String::with_capacity(raw.len());
    for ch in raw.chars() {
        if ch.is_ascii_alphanumeric() || matches!(ch, '_' | '.' | '-' | ':') {
            out.push(ch);
        } else if !out.ends_with('_') {
            out.push('_');
        }
    }
    let trimmed = out.trim_matches('_');
    if trimmed.is_empty() {
        "gene".to_string()
    } else {
        trimmed.to_string()
    }
}

/// 解析 GFF3（`k=v`）或 GTF（`k "v"`）属性列，返回借用切片（零 String 分配）。
pub fn parse_attrs(field9: &str) -> FxHashMap<&str, &str> {
    let mut map = FxHashMap::default();
    for part in field9.split(';') {
        let p = part.trim();
        if p.is_empty() {
            continue;
        }
        if let Some((k, v)) = p.split_once('=') {
            let k = k.trim();
            let v = v.trim().trim_matches('"');
            if !k.is_empty() {
                map.insert(k, v);
            }
        } else if let Some(ws) = p.find(|c: char| c.is_whitespace()) {
            let k = &p[..ws];
            let v = p[ws..].trim().trim_matches('"');
            if !k.is_empty() {
                map.insert(k, v);
            }
        }
    }
    map
}

struct CdsRow {
    s: usize,
    e: usize,
}

struct GeneRaw {
    name: String,
    seqid: String,
    minus: bool,
    exons: Vec<(usize, usize)>,
    cds_pool: Vec<CdsRow>,
}

struct TxRaw {
    key: String,
    gene_idx: Option<usize>,
    exons: Vec<(usize, usize)>,
    cds: Vec<CdsRow>,
}

const F_GENE: u8 = 0;
const F_TX: u8 = 1;
const F_EXON: u8 = 2;
const F_CDS: u8 = 3;

fn classify_feature(f: &str) -> Option<u8> {
    match f {
        "gene" => Some(F_GENE),
        "mRNA" | "transcript" => Some(F_TX),
        "exon" => Some(F_EXON),
        "CDS" => Some(F_CDS),
        _ => None,
    }
}

fn first_parent<'a>(attrs: &FxHashMap<&str, &'a str>) -> Option<&'a str> {
    attrs.get("Parent").and_then(|p| p.split(',').map(str::trim).find(|s| !s.is_empty()))
}

fn ensure_gene(
    key: &str,
    name: &str,
    seqid: &str,
    minus: bool,
    genes: &mut Vec<GeneRaw>,
    gene_by_key: &mut FxHashMap<String, usize>,
) -> usize {
    if let Some(&gi) = gene_by_key.get(key) {
        return gi;
    }
    let gi = genes.len();
    genes.push(GeneRaw {
        name: name.to_string(),
        seqid: seqid.to_string(),
        minus,
        exons: Vec::new(),
        cds_pool: Vec::new(),
    });
    gene_by_key.insert(key.to_string(), gi);
    gi
}

fn scan_gff<F>(path: &Path, mut f: F) -> Result<(), CommonError>
where
    F: for<'a> FnMut(&'a str, &'a str, usize, usize, bool, u8, FxHashMap<&'a str, &'a str>) -> Result<(), CommonError>,
{
    let r = open_maybe_gz(path)?;
    let mut br = std::io::BufReader::new(r);
    let mut buf: Vec<u8> = Vec::with_capacity(4096);
    let mut line_no = 0usize;
    loop {
        buf.clear();
        let n = br.read_until(b'\n', &mut buf)?;
        if n == 0 {
            break;
        }
        line_no += 1;
        if buf.last() == Some(&b'\n') {
            buf.pop();
            if buf.last() == Some(&b'\r') {
                buf.pop();
            }
        }
        if buf.is_empty() || buf[0] == b'#' {
            continue;
        }
        // 无分配找 8 个 tab 位置切 9 列
        let mut bounds = [0usize; 10];
        let mut ntab = 0usize;
        bounds[0] = 0;
        for i in 0..buf.len() {
            if buf[i] == b'\t' && ntab < 9 {
                ntab += 1;
                bounds[ntab] = i;
            }
        }
        if ntab < 8 {
            return Err(CommonError::Parse(format!(
                "GFF {} 第 {} 行不足 9 列",
                path.display(),
                line_no
            )));
        }
        bounds[9] = buf.len();
        let col = |idx: usize| -> &str {
            let s = bounds[idx] + usize::from(idx > 0);
            let e = bounds[idx + 1];
            std::str::from_utf8(&buf[s..e]).unwrap_or("")
        };
        let ftype = col(2);
        if classify_feature(ftype).is_none() {
            continue;
        }
        let seqid = col(0);
        let s1: usize = col(3)
            .parse()
            .map_err(|_| CommonError::Parse(format!("GFF {} 第 {} 行 start 非整数", path.display(), line_no)))?;
        let e: usize = col(4)
            .parse()
            .map_err(|_| CommonError::Parse(format!("GFF {} 第 {} 行 end 非整数", path.display(), line_no)))?;
        if s1 == 0 || e < s1 {
            return Err(CommonError::Parse(format!(
                "GFF {} 第 {} 行坐标非法: {}..{}",
                path.display(),
                line_no,
                s1,
                e
            )));
        }
        let minus = col(6).starts_with('-');
        let phase = col(7).parse::<u8>().unwrap_or(0);
        let attrs_str = col(8);
        let attrs = parse_attrs(attrs_str);
        f(ftype, seqid, s1 - 1, e, minus, phase, attrs)?;
    }
    Ok(())
}

pub fn build_catalog(
    ref_fasta: &Path,
    gff: Option<&Path>,
    ref_gene_map: Option<&Path>,
    seed_k: usize,
) -> Result<RefCatalog, CommonError> {
    if let Some(gff_path) = gff {
        build_genome_catalog(ref_fasta, gff_path, seed_k)
    } else {
        build_fasta_catalog(ref_fasta, ref_gene_map)
    }
}

fn build_genome_catalog(fasta_path: &Path, gff_path: &Path, seed_k: usize) -> Result<RefCatalog, CommonError> {
    let genome = read_fasta_flat(fasta_path)?;
    let mut seq_lookup: FxHashMap<&str, usize> = FxHashMap::default();
    for i in 0..genome.len() {
        seq_lookup.insert(genome.accession(i), i);
    }

    // ---- Pass 1：gene 与 mRNA/transcript ----
    let mut genes: Vec<GeneRaw> = Vec::new();
    let mut gene_by_key: FxHashMap<String, usize> = FxHashMap::default();
    let mut txs: Vec<TxRaw> = Vec::new();
    let mut tx_by_key: FxHashMap<String, usize> = FxHashMap::default();

    scan_gff(gff_path, |ftype, seqid, s, e, minus, _phase, attrs| {
        let Some(kind) = classify_feature(ftype) else { return Ok(()) };
        match kind {
            F_GENE => {
                let key = attrs
                    .get("ID")
                    .or_else(|| attrs.get("gene_id"))
                    .map(|s| s.to_string())
                    .unwrap_or_else(|| format!("{seqid}:{}-{}", s + 1, e));
                let name = attrs
                    .get("Name")
                    .or_else(|| attrs.get("gene_name"))
                    .or_else(|| attrs.get("gene"))
                    .copied()
                    .unwrap_or(&key)
                    .to_string();
                ensure_gene(&key, &name, seqid, minus, &mut genes, &mut gene_by_key);
            }
            F_TX => {
                let key = attrs
                    .get("ID")
                    .or_else(|| attrs.get("transcript_id"))
                    .map(|s| s.to_string())
                    .unwrap_or_else(|| format!("{seqid}:{}-{}:tx", s + 1, e));
                if tx_by_key.contains_key(&key) {
                    return Ok(());
                }
                let gkey = first_parent(&attrs)
                    .map(str::to_string)
                    .or_else(|| attrs.get("gene_id").map(|s| s.to_string()))
                    .unwrap_or_else(|| format!("{key}__gene"));
                let gname = attrs
                    .get("gene_name")
                    .or_else(|| attrs.get("Name"))
                    .copied()
                    .unwrap_or_else(|| gkey.as_str());
                let gname_owned = gname.to_string();
                let gidx = ensure_gene(&gkey, &gname_owned, seqid, minus, &mut genes, &mut gene_by_key);
                let gi = txs.len();
                tx_by_key.insert(key.clone(), gi);
                txs.push(TxRaw {
                    key,
                    gene_idx: Some(gidx),
                    exons: Vec::new(),
                    cds: Vec::new(),
                });
            }
            _ => {}
        }
        Ok(())
    })?;

    // ---- Pass 2：exon 与 CDS 归属 ----
    scan_gff(gff_path, |ftype, seqid, s, e, minus, _phase, attrs| {
        let Some(kind) = classify_feature(ftype) else { return Ok(()) };
        if kind != F_EXON && kind != F_CDS {
            return Ok(());
        }
        let mut parent_keys: Vec<&str> = Vec::new();
        if let Some(p) = attrs.get("Parent") {
            for tok in p.split(',') {
                let t = tok.trim();
                if !t.is_empty() {
                    parent_keys.push(t);
                }
            }
        }
        if parent_keys.is_empty() {
            if let Some(tid) = attrs.get("transcript_id") {
                parent_keys.push(tid);
            }
        }
        let mut assigned_tx = false;
        for pk in &parent_keys {
            if let Some(&ti) = tx_by_key.get(*pk) {
                assigned_tx = true;
                if kind == F_EXON {
                    txs[ti].exons.push((s, e));
                } else {
                    txs[ti].cds.push(CdsRow { s, e });
                }
            }
        }
        if !assigned_tx {
            let gk = attrs
                .get("gene_id")
                .copied()
                .map(str::to_string)
                .or_else(|| parent_keys.first().map(|s| s.to_string()));
            if let Some(gk) = gk {
                let gi = ensure_gene(&gk, &gk, seqid, minus, &mut genes, &mut gene_by_key);
                if kind == F_EXON {
                    genes[gi].exons.push((s, e));
                } else {
                    genes[gi].cds_pool.push(CdsRow { s, e });
                }
            }
        }
        Ok(())
    })?;

    let mut loci: Vec<RefLocus> = Vec::new();
    let mut junc_arena: Vec<u8> = Vec::new();
    let mut used_ids: FxHashSet<String> = FxHashSet::default();
    let mut missing_seqid_genes = 0usize;
    let mut missing_seqid_examples: Vec<String> = Vec::new();

    for gi in 0..genes.len() {
        let g = &genes[gi];
        let mut owned_txs: Vec<usize> = (0..txs.len())
            .filter(|&ti| txs[ti].gene_idx == Some(gi))
            .collect();
        owned_txs.sort_by(|&a, &b| txs[a].key.cmp(&txs[b].key));

        let mut exon_pool: Vec<(usize, usize)> = g.exons.clone();
        for &ti in &owned_txs {
            exon_pool.extend_from_slice(&txs[ti].exons);
        }
        if exon_pool.is_empty() {
            for &ti in &owned_txs {
                for c in &txs[ti].cds {
                    exon_pool.push((c.s, c.e));
                }
            }
            for c in &g.cds_pool {
                exon_pool.push((c.s, c.e));
            }
        }
        if exon_pool.is_empty() {
            continue;
        }
        exon_pool.sort_unstable();
        let mut merged: Vec<(usize, usize)> = Vec::new();
        for (s, e) in exon_pool {
            if e <= s {
                continue;
            }
            if let Some(last) = merged.last_mut() {
                if s <= last.1 {
                    if e > last.1 {
                        last.1 = e;
                    }
                    continue;
                }
            }
            merged.push((s, e));
        }
        if merged.is_empty() {
            continue;
        }
        let Some(&grec) = seq_lookup.get(g.seqid.as_str()) else {
            missing_seqid_genes += 1;
            if missing_seqid_examples.len() < 5 && !missing_seqid_examples.iter().any(|x| x == &g.seqid) {
                missing_seqid_examples.push(g.seqid.clone());
            }
            continue;
        };
        let gseq = genome.seq(grec);
        let mut exons_oriented = merged.clone();
        if g.minus {
            exons_oriented.sort_by(|a, b| b.0.cmp(&a.0).then(b.1.cmp(&a.1)));
        } else {
            exons_oriented.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        }

        let mut exonic_seq: Vec<u8> = Vec::new();
        let mut exon_ranges: Vec<(usize, usize)> = Vec::new();
        // (g_lo, g_hi, ex_lo, ex_hi, orig_ex_idx_in_exon_ranges)
        let mut coord_map: Vec<(usize, usize, usize, usize, usize)> = Vec::new();
        for &(s, e) in &exons_oriented {
            if s >= e || e > gseq.len() {
                continue;
            }
            let lo = exonic_seq.len();
            if g.minus {
                revcomp_into(&gseq[s..e], &mut exonic_seq);
            } else {
                exonic_seq.extend_from_slice(&gseq[s..e]);
            }
            let hi = exonic_seq.len();
            let orig_idx = exon_ranges.len();
            exon_ranges.push((lo, hi));
            coord_map.push((s, e, lo, hi, orig_idx));
        }
        if exon_ranges.is_empty() {
            continue;
        }
        coord_map.sort_by_key(|x| x.0);

        let map_ex_lo = |cs: usize, ce: usize| -> Option<usize> {
            let pos = coord_map.partition_point(|&(glo, ..)| glo <= cs);
            if pos == 0 {
                return None;
            }
            let &(glo, ghi, elo, _, _) = &coord_map[pos - 1];
            if cs < glo || ce > ghi {
                return None;
            }
            if !g.minus {
                Some(elo + (cs - glo))
            } else {
                Some(elo + (ghi - ce))
            }
        };

        // 选代表 CDS：CDS 总核苷酸最长的转录本（tie 时保留先遍历到的有序 tx）
        let mut best_tx: Option<usize> = None;
        let mut best_cds_len = 0usize;
        for &ti in &owned_txs {
            let clen: usize = txs[ti].cds.iter().map(|c| c.e.saturating_sub(c.s)).sum();
            if clen > best_cds_len {
                best_cds_len = clen;
                best_tx = Some(ti);
            }
        }
        let mut cds_rows: Vec<(usize, usize)> = Vec::new();
        if let Some(ti) = best_tx {
            for c in &txs[ti].cds {
                cds_rows.push((c.s, c.e));
            }
        } else {
            for c in &g.cds_pool {
                cds_rows.push((c.s, c.e));
            }
        }
        cds_rows.sort_unstable();
        cds_rows.dedup();
        if g.minus {
            cds_rows.sort_by(|a, b| b.0.cmp(&a.0).then(b.1.cmp(&a.1)));
        } else {
            cds_rows.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        }

        let mut cds_dna: Vec<u8> = Vec::new();
        let mut dna_blocks: Vec<(usize, usize, usize)> = Vec::new();
        for &(cs, ce) in &cds_rows {
            if cs >= ce || ce > gseq.len() {
                continue;
            }
            let d0 = cds_dna.len();
            if g.minus {
                revcomp_into(&gseq[cs..ce], &mut cds_dna);
            } else {
                cds_dna.extend_from_slice(&gseq[cs..ce]);
            }
            let d1 = cds_dna.len();
            let lx0 = map_ex_lo(cs, ce).unwrap_or(usize::MAX);
            dna_blocks.push((d0, d1, lx0));
        }

        let mut ref_protein: Vec<u8> = Vec::new();
        let mut seg_aa: Vec<(usize, usize)> = Vec::new();
        let mut seg_nt0: Vec<usize> = Vec::new();
        let mut pos = 0usize;
        while pos + 3 <= cds_dna.len() {
            let aa = codon_aa_index(&cds_dna[pos..pos + 3]);
            if aa >= 20 {
                break;
            }
            ref_protein.push(AA_LETTERS[aa]);
            let b_idx = dna_blocks.partition_point(|&(_, end, _)| end <= pos);
            if b_idx < dna_blocks.len() {
                let (d0, d1, lx0) = dna_blocks[b_idx];
                if lx0 != usize::MAX && pos >= d0 && pos < d1 {
                    let locus_nt = lx0 + (pos - d0);
                    let a_idx = ref_protein.len() - 1;
                    let can_merge = match (seg_aa.last(), seg_nt0.last()) {
                        (Some(&(prev_a0, prev_end)), Some(&prev_nt0)) => {
                            a_idx == prev_end && prev_nt0 + 3 * (a_idx - prev_a0) == locus_nt
                        }
                        _ => false,
                    };
                    if can_merge {
                        seg_aa.last_mut().unwrap().1 = a_idx + 1;
                    } else {
                        seg_aa.push((a_idx, a_idx + 1));
                        seg_nt0.push(locus_nt);
                    }
                }
            }
            pos += 3;
        }
        if ref_protein.len() < 2 || seg_aa.is_empty() {
            ref_protein.clear();
            seg_aa.clear();
            seg_nt0.clear();
        }
        // 很多参考 GTF（如 StringTie GTF）只有 exon/transcript 没有 CDS 行——用 locus exonic 序列的最长 ORF 兜底参考蛋白，
        // 让纯 Rust 蛋白锚点和 miniprot 第三通道在无 CDS 注释时依然可用。
        if ref_protein.is_empty() {
            if let Some((orf_nt0, aa)) = longest_orf_on_seq(&exonic_seq) {
                seg_aa = vec![(0usize, aa.len())];
                seg_nt0 = vec![orf_nt0];
                ref_protein = aa;
            }
        }

        // junction 片段：转录相邻外显子首尾片段拼接（独立 segment，k-mer 不跨 segment 边界混入外显子体段）
        let jf = (2 * seed_k).max(40);
        let mut junc_spans: Vec<(usize, usize)> = Vec::new();
        for &ti in &owned_txs {
            if txs[ti].exons.len() < 2 {
                continue;
            }
            let mut te = txs[ti].exons.clone();
            te.sort_unstable();
            if g.minus {
                te.sort_by(|a, b| b.0.cmp(&a.0));
            }
            for w in te.windows(2) {
                let (a_s, a_e) = w[0];
                let (b_s, b_e) = w[1];
                if a_e > gseq.len() || b_e > gseq.len() || a_s >= a_e || b_s >= b_e {
                    continue;
                }
                let fa = jf.min(a_e - a_s);
                let fb = jf.min(b_e - b_s);
                let mut js = Vec::with_capacity(fa + fb);
                if g.minus {
                    revcomp_into(&gseq[a_s..a_s + fa], &mut js);
                    revcomp_into(&gseq[b_e - fb..b_e], &mut js);
                } else {
                    js.extend_from_slice(&gseq[a_e - fa..a_e]);
                    js.extend_from_slice(&gseq[b_s..b_s + fb]);
                }
                let dup = junc_spans
                    .iter()
                    .any(|&(s, e)| junc_arena[s..e] == js[..]);
                if !dup && js.len() >= seed_k {
                    let st = junc_arena.len();
                    junc_arena.extend_from_slice(&js);
                    junc_spans.push((st, junc_arena.len()));
                }
            }
        }

        // 注释相邻外显子对（映射到 union exon_ranges 下标）
        let mut ann_adj: Vec<(u32, u32)> = Vec::new();
        for &ti in &owned_txs {
            if txs[ti].exons.len() < 2 {
                continue;
            }
            let mut te = txs[ti].exons.clone();
            te.sort_unstable();
            if g.minus {
                te.sort_by(|a, b| b.0.cmp(&a.0));
            }
            let mut chain: Vec<u32> = Vec::with_capacity(te.len());
            for &(es, ee) in &te {
                if ee <= es {
                    continue;
                }
                let mid = (es + ee) / 2;
                let pos = coord_map.partition_point(|&(glo, ..)| glo <= mid);
                if pos > 0 {
                    let &(glo, ghi, _, _, orig_idx) = &coord_map[pos - 1];
                    if mid >= glo && mid < ghi {
                        chain.push(orig_idx as u32);
                    }
                }
            }
            chain.dedup();
            for w in chain.windows(2) {
                ann_adj.push((w[0], w[1]));
            }
        }
        ann_adj.sort_unstable();
        ann_adj.dedup();

        let base_id = sanitize_id(&g.name);
        let id = unique_name(&base_id, &mut used_ids);
        loci.push(RefLocus {
            id,
            exonic_seq,
            exon_ranges,
            ann_exon_adj: ann_adj,
            junc_spans,
            ref_protein,
            protein_seg_aa: seg_aa,
            protein_seg_nt0: seg_nt0,
        });
    }

    if missing_seqid_genes > 0 {
        eprintln!(
            "WARNING: 有参参考注释中有 {} 个基因的染色体名（如 {}）在参考基因组 FASTA 中找不到，已被跳过（已保留 {} 个位点）——如跳过比例偏高请检查基因组与 GFF 是否配套、seqid 命名是否一致",
            missing_seqid_genes,
            missing_seqid_examples.join(", "),
            loci.len()
        );
    }
    if loci.is_empty() {
        return Err(CommonError::Parse(format!(
            "有参模式：参考注释 {} 未解析出任何可用基因/外显子（请确认 --gff 格式与染色体名是否匹配参考基因组 {}）",
            gff_path.display(),
            fasta_path.display()
        )));
    }
    Ok(RefCatalog {
        loci,
        junc_arena,
        is_genome: true,
    })
}

/// 在外显子序列正向 3 帧中找最长无终止密码子的 AA 连续段，返回 `(首碱基在 seq 中的字节下标, AA 字母序列)`。
/// 段内严格线性：第 `a` 个氨基酸对应序列位置 `nt0 + 3*a`（供蛋白/miniprot 坐标映射直接使用）。
fn longest_orf_on_seq(seq: &[u8]) -> Option<(usize, Vec<u8>)> {
    let mut best_aa: Vec<u8> = Vec::new();
    let mut best_nt0 = 0usize;
    for frame in 0..3usize {
        let mut cur_start_nt = frame;
        let mut cur_len = 0usize;
        let mut pos = frame;
        while pos + 3 <= seq.len() {
            let a = codon_aa_index(&seq[pos..pos + 3]);
            if a >= 20 {
                if cur_len > best_aa.len() {
                    // 重建这一段 AA
                    let mut chosen = Vec::with_capacity(cur_len);
                    let mut p = cur_start_nt;
                    for _ in 0..cur_len {
                        chosen.push(AA_LETTERS[codon_aa_index(&seq[p..p + 3])]);
                        p += 3;
                    }
                    best_aa = chosen;
                    best_nt0 = cur_start_nt;
                }
                cur_len = 0;
            } else {
                if cur_len == 0 {
                    cur_start_nt = pos;
                }
                cur_len += 1;
            }
            pos += 3;
        }
        if cur_len > best_aa.len() {
            let mut chosen = Vec::with_capacity(cur_len);
            let mut p = cur_start_nt;
            for _ in 0..cur_len {
                chosen.push(AA_LETTERS[codon_aa_index(&seq[p..p + 3])]);
                p += 3;
            }
            best_aa = chosen;
            best_nt0 = cur_start_nt;
        }
    }
    if best_aa.len() >= 2 { Some((best_nt0, best_aa)) } else { None }
}

fn build_fasta_catalog(fasta_path: &Path, ref_gene_map: Option<&Path>) -> Result<RefCatalog, CommonError> {
    let fa = read_fasta_flat(fasta_path)?;
    let mut gmap: FxHashMap<String, String> = FxHashMap::default();
    if let Some(mp) = ref_gene_map {
        let mut text = String::new();
        open_maybe_gz(mp)?.read_to_string(&mut text)?;
        for (ln, line) in text.lines().enumerate() {
            let l = line.trim();
            if l.is_empty() || l.starts_with('#') {
                continue;
            }
            let mut it = l.split('\t');
            let (Some(k), Some(v)) = (it.next(), it.next()) else {
                return Err(CommonError::Parse(format!(
                    "--ref-gene-map {} 第 {} 行不是两列 TSV",
                    mp.display(),
                    ln + 1
                )));
            };
            gmap.insert(k.to_string(), v.to_string());
        }
    }

    let mut group_order: Vec<String> = Vec::new();
    let mut group_recs: FxHashMap<String, Vec<usize>> = FxHashMap::default();
    for i in 0..fa.len() {
        let acc = fa.accession(i);
        if fa.seq(i).is_empty() {
            continue;
        }
        let gkey = gmap.get(acc).cloned().unwrap_or_else(|| acc.to_string());
        if !group_recs.contains_key(&gkey) {
            group_order.push(gkey.clone());
        }
        group_recs.entry(gkey).or_default().push(i);
    }

    let mut loci = Vec::new();
    let mut used_ids: FxHashSet<String> = FxHashSet::default();
    for gkey in &group_order {
        let recs = &group_recs[gkey];
        let mut exonic_seq: Vec<u8> = Vec::new();
        let mut exon_ranges: Vec<(usize, usize)> = Vec::new();
        for &ri in recs {
            let s = fa.seq(ri);
            let lo = exonic_seq.len();
            exonic_seq.extend_from_slice(s);
            exon_ranges.push((lo, exonic_seq.len()));
        }
        let mut best_aa: Vec<u8> = Vec::new();
        let mut best_nt0 = 0usize;
        for (idx_in_grp, &ri) in recs.iter().enumerate() {
            if let Some((nt_rel, aa)) = longest_orf_on_seq(fa.seq(ri)) {
                if aa.len() > best_aa.len() {
                    best_nt0 = exon_ranges[idx_in_grp].0 + nt_rel;
                    best_aa = aa;
                }
            }
        }
        let (seg_aa, seg_nt0) = if best_aa.len() >= 2 {
            (vec![(0usize, best_aa.len())], vec![best_nt0])
        } else {
            (Vec::new(), Vec::new())
        };
        if best_aa.len() < 2 {
            best_aa.clear();
        }
        let id = unique_name(&sanitize_id(gkey), &mut used_ids);
        loci.push(RefLocus {
            id,
            exonic_seq,
            exon_ranges,
            ann_exon_adj: Vec::new(),
            junc_spans: Vec::new(),
            ref_protein: best_aa,
            protein_seg_aa: seg_aa,
            protein_seg_nt0: seg_nt0,
        });
    }

    if loci.is_empty() {
        return Err(CommonError::Parse(format!(
            "有参模式：参考序列 FASTA {} 中没有非空序列",
            fasta_path.display()
        )));
    }
    Ok(RefCatalog {
        loci,
        junc_arena: Vec::new(),
        is_genome: false,
    })
}

fn unique_name(base: &str, used: &mut FxHashSet<String>) -> String {
    if used.insert(base.to_string()) {
        return base.to_string();
    }
    let mut k = 2usize;
    loop {
        let cand = format!("{base}_{k}");
        if used.insert(cand.clone()) {
            return cand;
        }
        k += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;
    use std::fs;
    use std::sync::atomic::{AtomicU64, Ordering};

    fn tmpdir(tag: &str) -> PathBuf {
        static N: AtomicU64 = AtomicU64::new(0);
        let p = std::env::temp_dir().join(format!(
            "ohoutrans-ref-test-{}-{}-{}",
            tag,
            std::process::id(),
            N.fetch_add(1, Ordering::SeqCst)
        ));
        fs::create_dir_all(&p).unwrap();
        p
    }

    #[test]
    fn codon_table_standard_translation() {
        assert_eq!(AA_LETTERS[codon_aa_index(b"ATG")], b'M');
        assert_eq!(AA_LETTERS[codon_aa_index(b"TTT")], b'F');
        assert_eq!(AA_LETTERS[codon_aa_index(b"GGC")], b'G');
        assert!(codon_aa_index(b"TAA") >= 20);
        assert!(codon_aa_index(b"NNN") >= 20);
    }

    #[test]
    fn attrs_gff3_and_gtf() {
        let a1 = parse_attrs("ID=exon1;Parent=tx1,tx2;Name=\"abc\"");
        assert_eq!(a1["ID"], "exon1");
        assert_eq!(a1["Parent"], "tx1,tx2");
        assert_eq!(a1["Name"], "abc");
        let a2 = parse_attrs("gene_id \"G1\"; transcript_id \"T1\"; exon_number \"2\";");
        assert_eq!(a2["gene_id"], "G1");
        assert_eq!(a2["transcript_id"], "T1");
    }

    #[test]
    fn minus_strand_exons_and_split_codon_phase() {
        // minus 链基因，跨 exon 切分密码子（第二段 GFF phase=2），直接拼接完整区间翻译必须得到 MKW。
        let cds_forward_tx = b"ATGAAATGGTAA";
        let rc_tx = super::super::kmer2::revcomp(cds_forward_tx);
        let mut genome_seq = vec![b'N'; 400];
        genome_seq[200..212].copy_from_slice(&rc_tx);
        let d = tmpdir("minus");
        let fa_p = d.join("ref.fa");
        fs::write(&fa_p, format!(">chrM\n{}\n", String::from_utf8(genome_seq).unwrap())).unwrap();
        let gff_p = d.join("ann.gff3");
        // 0-based [205,212) = 1-based 206..212；0-based [200,205) = 1-based 201..205。
        let gff_text = "\
chrM\tt\tgene\t201\t212\t.\t-\t.\tID=g1;Name=GMinus\n\
chrM\tt\tmRNA\t201\t212\t.\t-\t.\tID=t1;Parent=g1\n\
chrM\tt\texon\t206\t212\t.\t-\t.\tID=e1;Parent=t1\n\
chrM\tt\texon\t201\t205\t.\t-\t.\tID=e2;Parent=t1\n\
chrM\tt\tCDS\t206\t212\t.\t-\t0\tID=c1;Parent=t1\n\
chrM\tt\tCDS\t201\t205\t.\t-\t2\tID=c2;Parent=t1\n";
        fs::write(&gff_p, gff_text).unwrap();
        let cat = build_catalog(&fa_p, Some(&gff_p), None, 21).unwrap();
        assert_eq!(cat.loci.len(), 1);
        let l = &cat.loci[0];
        assert_eq!(l.id, "GMinus");
        assert_eq!(l.exonic_seq, cds_forward_tx);
        assert_eq!(l.ref_protein, b"MKW");
        assert_eq!(l.locus_nt_of_aa(0), Some(0));
        assert_eq!(l.locus_nt_of_aa(1), Some(3));
        assert_eq!(l.locus_nt_of_aa(2), Some(6));
        assert!(!l.protein_seg_aa.is_empty());
        // exonic 坐标轴上第 3 个密码子（跨 exon 切分）仍连续位于 [6..9) 且就是 TGG
        assert_eq!(&l.exonic_seq[6..9], b"TGG");
        fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn plus_strand_utr_offset_protein_map_and_fasta_gene_map() {
        let mut chr = vec![b'C'; 500];
        let cds = b"ATGAAATGGTAA";
        chr[110..122].copy_from_slice(cds);
        let d = tmpdir("plus");
        let fa_p = d.join("r.fa");
        fs::write(&fa_p, format!(">c1\n{}\n", String::from_utf8(chr).unwrap())).unwrap();
        let gtf = "\
c1\tx\tgene\t101\t200\t.\t+\t.\tgene_id \"UG1\"; gene_name \"UGene\";\n\
c1\tx\ttranscript\t101\t200\t.\t+\t.\tgene_id \"UG1\"; transcript_id \"UT1\";\n\
c1\tx\texon\t101\t150\t.\t+\t.\tgene_id \"UG1\"; transcript_id \"UT1\";\n\
c1\tx\texon\t151\t200\t.\t+\t.\tgene_id \"UG1\"; transcript_id \"UT1\";\n\
c1\tx\tCDS\t111\t122\t.\t+\t0\tgene_id \"UG1\"; transcript_id \"UT1\";\n";
        let gff_p = d.join("a.gtf");
        fs::write(&gff_p, gtf).unwrap();
        let cat = build_catalog(&fa_p, Some(&gff_p), None, 21).unwrap();
        assert_eq!(cat.loci.len(), 1);
        let l = &cat.loci[0];
        assert_eq!(l.id, "UGene");
        assert_eq!(l.ref_protein, b"MKW");
        assert_eq!(l.locus_nt_of_aa(0), Some(10));
        assert_eq!(l.locus_nt_of_aa(1), Some(13));
        assert_eq!(&l.exonic_seq[10..19], b"ATGAAATGG");

        let fa2 = d.join("tx.fa");
        fs::write(&fa2, format!(">t1\n{}\n>t2\n{}\n", "A".repeat(300), "C".repeat(300))).unwrap();
        let map_p = d.join("m.tsv");
        fs::write(&map_p, "t1\tFamA\nt2\tFamA\n").unwrap();
        let cat2 = build_catalog(&fa2, None, Some(&map_p), 21).unwrap();
        assert_eq!(cat2.loci.len(), 1);
        assert_eq!(cat2.loci[0].id, "FamA");
        assert_eq!(cat2.loci[0].exonic_len(), 600);
        assert_eq!(cat2.loci[0].exon_ranges.len(), 2);
        fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn seqid_mismatch_partial_warns_and_full_errors() {
        let d = tmpdir("seqid_mm");
        let genome = d.join("g.fa");
        fs::write(&genome, ">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n").unwrap();
        let gff_ok = d.join("ok.gff3");
        fs::write(
            &gff_ok,
            "##gff-version 3\nchr1\tx\tgene\t1\t20\t.\t+\t.\tID=g1\nchr1\tx\tmRNA\t1\t20\t.\t+\t.\tID=t1;Parent=g1\nchr1\tx\texon\t1\t20\t.\t+\t.\tID=e1;Parent=t1\nmissing_chr\tx\tgene\t1\t20\t.\t+\t.\tID=g2\nmissing_chr\tx\tmRNA\t1\t20\t.\t+\t.\tID=t2;Parent=g2\nmissing_chr\tx\texon\t1\t20\t.\t+\t.\tID=e2;Parent=t2\n",
        )
        .unwrap();
        let cat = build_genome_catalog(&genome, &gff_ok, 21).unwrap();
        assert_eq!(cat.loci.len(), 1);
        assert_eq!(cat.loci[0].id, "g1");

        let gff_bad = d.join("bad.gff3");
        fs::write(
            &gff_bad,
            "##gff-version 3\nwrong_chr\tx\tgene\t1\t20\t.\t+\t.\tID=g9\nwrong_chr\tx\tmRNA\t1\t20\t.\t+\t.\tID=t9;Parent=g9\nwrong_chr\tx\texon\t1\t20\t.\t+\t.\tID=e9;Parent=t9\n",
        )
        .unwrap();
        assert!(build_genome_catalog(&genome, &gff_bad, 21).is_err());
        fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn scan_gff_skips_comments_and_checks_bounds() {
        let d = tmpdir("scan");
        let p = d.join("s.gff3");
        fs::write(&p, "##gff-version 3\nchr1\ts\tgene\t10\t50\t.\t+\t.\tID=g10\nchr1\ts\texon\t10\t50\t.\t+\t.\tID=e1;Parent=g10\n").unwrap();
        let mut count = 0;
        scan_gff(&p, |ft, sq, s, e, m, _ph, a| {
            if ft == "gene" {
                count += 1;
                assert_eq!(sq, "chr1");
                assert_eq!((s, e, m), (9, 50, false));
                assert_eq!(a["ID"], "g10");
            }
            Ok(())
        })
        .unwrap();
        assert_eq!(count, 1);
        fs::remove_dir_all(d).unwrap();
    }

    #[test]
    fn stringtie_gtf_without_cds_uses_orf_fallback() {
        // 只含 gene/transcript/exon（无 CDS 行，模拟 StringTie GTF）→ ref_protein 自动由最长 ORF 填充且 locus_nt_of_aa 精确
        let d = tmpdir("nocds");
        let cds = b"ATGGCTGAATTTGGGTAA"; // 编码 M A E F G (15nt? 5*3=15 + stop = 18nt)
        let mut chr = vec![b'N'; 600];
        // 放在 [100..118) 内（18nt）
        chr[100..118].copy_from_slice(cds);
        let fa_p = d.join("g.fa");
        fs::write(&fa_p, format!(">chr1\n{}\n", String::from_utf8(chr).unwrap())).unwrap();
        let gtf = "chr1\ts\ttranscript\t101\t118\t.\t+\t.\tgene_id \"SG1\"; transcript_id \"ST1\";\n\
chr1\ts\texon\t101\t118\t.\t+\t.\tgene_id \"SG1\"; transcript_id \"ST1\"; exon_number \"1\";\n";
        let gff_p = d.join("sg.gtf");
        fs::write(&gff_p, gtf).unwrap();
        let cat = build_catalog(&fa_p, Some(&gff_p), None, 21).unwrap();
        assert_eq!(cat.loci.len(), 1);
        let l = &cat.loci[0];
        assert!(!l.ref_protein.is_empty(), "无 CDS 的 GTF 应回退最长 ORF 参考蛋白");
        assert_eq!(l.ref_protein, b"MAEFG");
        // AA 1 (A) 的首碱基在 exonic 轴位置 = 3
        assert_eq!(l.locus_nt_of_aa(1), Some(3));
        fs::remove_dir_all(d).unwrap();
    }
}
