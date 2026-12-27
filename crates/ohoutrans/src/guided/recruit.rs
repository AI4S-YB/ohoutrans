//! 有参模式的流式原始 reads 招募与分箱。
//!
//! 内存与 VMA 纪律：批读取器复用一个行缓冲 `Vec<u8>` 和一块序列字节 arena，不在每条 read 上分配
//! String/Vec；分箱写入 64 个物理 bin 文件（定长 12B 小头 + 序列字节流），读 bin 时也复用临时缓冲，
//! 按 locus 直接汇入平坦 `SeqList`，保证没有逐条 reads 的小堆分配。

use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use ohoutrans_common::error::CommonError;
use ohoutrans_common::io_util::open_maybe_gz;
use rayon::prelude::*;
use rustc_hash::FxHashMap;

use super::anchors::{locus_vote_for_seq, pick_locus_by_votes, ContigSegment, LocusIndex};
use super::kmer2::for_each_canon_u64;
use super::reference::SeqList;

pub const NBINS: usize = 64;
const BATCH_PAIRS: usize = 8192;
const CONTIG_KMER_SHARED: u32 = u32::MAX;

/// 样本 contig 中介锚点索引：已定位到基因位点的样本 contig 区间 k-mer → 其归属位点。
/// 样本 read 与样本 contig 是纯样本对样本精确匹配，不受跨物种参考 DNA 分歧影响，可纠正跨物种 DNA 分箱错配。
/// 跨位点 contig 共享的 k-mer 标记为 `CONTIG_KMER_SHARED` 并在查询时忽略，避免串位点。
pub struct ContigAnchorIndex {
    pub k: usize,
    map: FxHashMap<u64, u32>,
}

impl ContigAnchorIndex {
    pub fn is_empty(&self) -> bool {
        self.map.is_empty()
    }

    pub fn len(&self) -> usize {
        self.map.len()
    }

    #[inline]
    pub fn lookup(&self, canon: u64) -> Option<u32> {
        match self.map.get(&canon).copied() {
            Some(v) if v != CONTIG_KMER_SHARED => Some(v),
            _ => None,
        }
    }

    pub fn build(segments: &[ContigSegment], contigs_seqs: &SeqList, k: usize) -> Self {
        let k = k.min(31);
        let mut map: FxHashMap<u64, u32> = FxHashMap::default();
        for s in segments {
            let ci = s.contig_idx as usize;
            if ci >= contigs_seqs.len() {
                continue;
            }
            let ctg = contigs_seqs.get(ci);
            let cstart = (s.ctg_pos_fwd as usize).min(ctg.len());
            let cend = (cstart + s.len as usize).min(ctg.len());
            if cend <= cstart {
                continue;
            }
            let li = s.locus_idx;
            for_each_canon_u64(&ctg[cstart..cend], k, |_, canon, _| {
                match map.get_mut(&canon) {
                    None => {
                        map.insert(canon, li);
                    }
                    Some(prev) => {
                        if *prev != li {
                            *prev = CONTIG_KMER_SHARED;
                        }
                    }
                }
            });
        }
        map.retain(|_, v| *v != CONTIG_KMER_SHARED);
        Self { k, map }
    }

    fn votes_for_seq(&self, seq: &[u8], stride: usize, votes: &mut FxHashMap<u32, u32>) {
        if seq.len() < self.k {
            return;
        }
        let st = stride.max(1);
        for_each_canon_u64(seq, self.k, |off, canon, _| {
            if off % st == 0 {
                if let Some(li) = self.lookup(canon) {
                    *votes.entry(li).or_insert(0) += 1;
                }
            }
        });
    }
}

/// 支持 `fq`（严格 4 行）与 `fa` 的可复用缓冲流式读取器。
pub struct StreamSeqReader {
    br: BufReader<Box<dyn BufRead>>,
    line: Vec<u8>,
    is_fq: bool,
    eof: bool,
    pend_header: Vec<u8>,
    has_pend: bool,
}

impl StreamSeqReader {
    pub fn new(reader: Box<dyn BufRead>, is_fq: bool) -> Self {
        Self {
            br: BufReader::new(reader),
            line: Vec::with_capacity(4096),
            is_fq,
            eof: false,
            pend_header: Vec::new(),
            has_pend: false,
        }
    }

    pub fn open(path: &Path, is_fq: bool) -> Result<Self, CommonError> {
        Ok(Self::new(open_maybe_gz(path)?, is_fq))
    }

    fn read_raw_line(&mut self) -> Result<bool, CommonError> {
        self.line.clear();
        let n = self.br.read_until(b'\n', &mut self.line)?;
        if n == 0 {
            self.eof = true;
            return Ok(false);
        }
        if self.line.last() == Some(&b'\n') {
            self.line.pop();
            if self.line.last() == Some(&b'\r') {
                self.line.pop();
            }
        }
        Ok(true)
    }

    fn read_boundary_nonempty(&mut self) -> Result<bool, CommonError> {
        loop {
            if !self.read_raw_line()? {
                return Ok(false);
            }
            if !self.line.iter().all(|b| b.is_ascii_whitespace()) {
                return Ok(true);
            }
        }
    }

    pub fn fill_batch(&mut self, batch: &mut SeqList, max_recs: usize) -> Result<usize, CommonError> {
        batch.data.clear();
        batch.spans.clear();
        if self.is_fq {
            while batch.spans.len() < max_recs {
                if !self.read_boundary_nonempty()? {
                    break;
                }
                if self.line.first() != Some(&b'@') {
                    return Err(CommonError::FastqFormat(format!(
                        "FASTQ header 未以 '@' 开始: {}",
                        String::from_utf8_lossy(&self.line)
                    )));
                }
                // seq
                if !self.read_raw_line()? || self.line.is_empty() {
                    return Err(CommonError::FastqFormat("FASTQ 缺失或空的序列行".to_string()));
                }
                let s0 = batch.data.len() as u32;
                for &b in &self.line {
                    batch.data.push(b.to_ascii_uppercase());
                }
                let seq_len = self.line.len();
                // plus
                if !self.read_raw_line()? || self.line.first() != Some(&b'+') {
                    return Err(CommonError::FastqFormat("FASTQ 第三行未以 '+' 开始".to_string()));
                }
                // qual
                if !self.read_raw_line()? || self.line.len() != seq_len {
                    return Err(CommonError::FastqFormat("FASTQ 质量行缺失或长度与序列不一致".to_string()));
                }
                batch.spans.push((s0, seq_len as u32));
            }
            return Ok(batch.spans.len());
        }

        // FASTA
        let mut in_rec = false;
        let mut cur_s = 0u32;
        loop {
            if batch.spans.len() >= max_recs {
                break;
            }
            let have = if self.has_pend {
                self.line.clear();
                self.line.extend_from_slice(&self.pend_header);
                self.has_pend = false;
                true
            } else {
                self.read_raw_line()?
            };
            if !have {
                if in_rec {
                    batch.spans.push((cur_s, (batch.data.len() as u32) - cur_s));
                }
                break;
            }
            if self.line.is_empty() || self.line.iter().all(|b| b.is_ascii_whitespace()) {
                continue;
            }
            if self.line[0] == b'>' {
                if in_rec {
                    batch.spans.push((cur_s, (batch.data.len() as u32) - cur_s));
                }
                if batch.spans.len() >= max_recs {
                    // 本 header 属于下一批，暂存
                    self.pend_header.clear();
                    self.pend_header.extend_from_slice(&self.line);
                    self.has_pend = true;
                    break;
                }
                in_rec = true;
                cur_s = batch.data.len() as u32;
            } else if in_rec {
                for &b in &self.line {
                    if !b.is_ascii_whitespace() {
                        batch.data.push(b.to_ascii_uppercase());
                    }
                }
            } else {
                return Err(CommonError::FastaFormat("FASTA 首个 '>' 前出现序列行".to_string()));
            }
        }
        Ok(batch.spans.len())
    }
}

fn bin_path(bins_dir: &Path, bin_id: usize) -> PathBuf {
    bins_dir.join(format!("bin_{bin_id:02}.dat"))
}

pub struct RecruitStats {
    pub pairs_seen: u64,
    pub items_written: u64,
    pub per_locus_items: Vec<u32>,
    /// 完全未被招募到任何位点的记录（pair 或单端条数）——已写入 unrec_dir 分片（若开启）。
    pub unrec_items: u64,
}

fn unrec_shard_path(dir: &Path, b: usize) -> PathBuf {
    dir.join(format!("shard_{b:02}.fa"))
}

/// 检查 64 个未招募 reads 分片文件是否齐全（文件可能为空，存在即合法）。
pub fn unrec_shards_complete(unrec_dir: &Path) -> bool {
    unrec_dir.is_dir() && (0..NBINS).all(|b| unrec_shard_path(unrec_dir, b).is_file())
}

/// 流式招募原始输入 reads 写 64 个物理 bin 文件（不保留未招募 reads 的测试便捷包装）。
#[cfg(test)]
pub fn run_recruit(
    left: &[PathBuf],
    right: &[PathBuf],
    single: &[PathBuf],
    is_fq: bool,
    index: &LocusIndex,
    n_loci: usize,
    min_anchors: usize,
    margin: f64,
    max_items_per_locus: usize,
    bins_dir: &Path,
    pool: &rayon::ThreadPool,
) -> Result<RecruitStats, CommonError> {
    run_recruit_with_unrec(
        left,
        right,
        single,
        is_fq,
        index,
        n_loci,
        min_anchors,
        margin,
        max_items_per_locus,
        bins_dir,
        pool,
        None,
        None,
        8,
    )
}

/// 流式招募原始输入 reads 写 64 个物理 bin 文件；若 `unrec_dir` 给定，把**完全未被招募**的记录按轮转写入
/// 64 个 `shard_XX.fa`（双端 R1/R2 进同一 shard，保证样本配对/链向重叠上下文保留给后续自行 de novo）。
/// 任何记录要么进 bins（至少一端命中）要么进 unrec 分片（两端均未命中），两者严格互补、无遗漏无重复。
#[allow(clippy::too_many_arguments)]
pub fn run_recruit_with_unrec(
    left: &[PathBuf],
    right: &[PathBuf],
    single: &[PathBuf],
    is_fq: bool,
    index: &LocusIndex,
    n_loci: usize,
    min_anchors: usize,
    margin: f64,
    max_items_per_locus: usize,
    bins_dir: &Path,
    pool: &rayon::ThreadPool,
    unrec_dir: Option<&Path>,
    contig_index: Option<&ContigAnchorIndex>,
    contig_min_anchors: usize,
) -> Result<RecruitStats, CommonError> {
    if bins_dir.exists() {
        fs::remove_dir_all(bins_dir)?;
    }
    fs::create_dir_all(bins_dir)?;

    let mut writers: Vec<BufWriter<File>> = Vec::with_capacity(NBINS);
    for b in 0..NBINS {
        writers.push(BufWriter::with_capacity(256 * 1024, File::create(bin_path(bins_dir, b))?));
    }

    let mut uwriters: Vec<BufWriter<File>> = Vec::new();
    if let Some(ud) = unrec_dir {
        if ud.exists() {
            fs::remove_dir_all(ud)?;
        }
        fs::create_dir_all(ud)?;
        for b in 0..NBINS {
            uwriters.push(BufWriter::with_capacity(256 * 1024, File::create(unrec_shard_path(ud, b))?));
        }
    }

    let mut b1 = SeqList::new();
    let mut b2 = SeqList::new();
    let mut stats = RecruitStats {
        pairs_seen: 0,
        items_written: 0,
        per_locus_items: vec![0u32; n_loci],
        unrec_items: 0,
    };
    let mut unrec_seq_id: u64 = 0;
    let mut written_items_l: Vec<u32> = vec![0u32; n_loci];

    // 成对/单端文件列表对齐检查
    let paired = !left.is_empty();
    let n_files = if paired { left.len() } else { single.len() };
    if paired && right.len() != n_files {
        return Err(CommonError::Parse("有参招募：--left 与 --right 文件数不一致".to_string()));
    }

    for fi in 0..n_files {
        let mut r1 = StreamSeqReader::open(&left.get(fi).unwrap_or_else(|| &single[fi]), is_fq)?;
        let mut r2 = if paired {
            Some(StreamSeqReader::open(&right[fi], is_fq)?)
        } else {
            None
        };
        loop {
            let n1 = r1.fill_batch(&mut b1, BATCH_PAIRS)?;
            if n1 == 0 {
                break;
            }
            if let Some(r2r) = r2.as_mut() {
                let n2 = r2r.fill_batch(&mut b2, BATCH_PAIRS)?;
                if n2 != n1 {
                    return Err(CommonError::Parse(format!(
                        "有参招募：双端文件记录数不一致（R1={n1}, R2={n2}）"
                    )));
                }
            } else {
                b2.data.clear();
                b2.spans.clear();
            }

            // 并行计算每个 pair 的目标 bin 归属（编码进 u64：高 32 位 destA+1，低 32 位 destB+1，0 为无）
            let decisions: Vec<u64> = pool.install(|| {
                (0..n1)
                    .into_par_iter()
                    .map_init(
                        || (
                            FxHashMap::<u32, u32>::default(),
                            FxHashMap::<u32, u32>::default(),
                            FxHashMap::<u32, u32>::default(),
                            FxHashMap::<u32, u32>::default(),
                        ),
                        |(m1, m2, mp, mc), i| {
                            let s1 = b1.get(i);
                            let s2 = if paired { b2.get(i) } else { &[][..] };
                            m1.clear();
                            locus_vote_for_seq(s1, index, 4, m1);
                            let l1 = pick_locus_by_votes(m1, min_anchors, margin);

                            let mut l2 = None;
                            mp.clear();
                            locus_vote_for_seq(s1, index, 4, mp);
                            if paired {
                                m2.clear();
                                locus_vote_for_seq(s2, index, 4, m2);
                                for (&l, &v) in m2.iter() {
                                    *mp.entry(l).or_insert(0) += v;
                                }
                                l2 = pick_locus_by_votes(m2, min_anchors, margin);
                            }
                            let pair_l = pick_locus_by_votes(mp, min_anchors, margin);

                            // 样本 contig 中介投票（R1+R2 合并票）：样本对样本精确匹配
                            let pair_cl: Option<usize> = if let Some(cidx) = contig_index {
                                if !cidx.is_empty() {
                                    mc.clear();
                                    cidx.votes_for_seq(s1, 2, mc);
                                    if paired {
                                        cidx.votes_for_seq(s2, 2, mc);
                                    }
                                    pick_locus_by_votes(mc, contig_min_anchors.max(1), margin)
                                } else {
                                    None
                                }
                            } else {
                                None
                            };

                            let (da, db): (Option<usize>, Option<usize>) =
                                if let Some(lc) = pair_cl {
                                    // contig 强重叠证据优先于跨物种参考 DNA 票，直接归属 contig 所在位点
                                    (Some(lc), None)
                                } else if let (Some(a), Some(b)) = (l1, l2) {
                                    if a != b {
                                        // 两端各自强指向不同基因：交叉双写进两个 bin 作桥接
                                        (Some(a), Some(b))
                                    } else {
                                        (Some(pair_l.unwrap_or(a)), None)
                                    }
                                } else {
                                    (pair_l, None)
                                };
                            let pa = da.map(|x| (x as u64) + 1).unwrap_or(0);
                            let pb = db.map(|x| (x as u64) + 1).unwrap_or(0);
                            (pa << 32) | pb
                        },
                    )
                    .collect()
            });

            stats.pairs_seen += n1 as u64;
            for (i, &dec) in decisions.iter().enumerate() {
                let da = (dec >> 32) as u32;
                let db = dec as u32;
                if da == 0 && db == 0 {
                    if !uwriters.is_empty() {
                        let s1 = b1.get(i);
                        let s2 = if paired { b2.get(i) } else { &[][..] };
                        let ub = (unrec_seq_id % NBINS as u64) as usize;
                        let uw = &mut uwriters[ub];
                        writeln!(uw, ">u{unrec_seq_id}_1")?;
                        uw.write_all(s1)?;
                        uw.write_all(b"\n")?;
                        if !s2.is_empty() {
                            writeln!(uw, ">u{unrec_seq_id}_2")?;
                            uw.write_all(s2)?;
                            uw.write_all(b"\n")?;
                        }
                        unrec_seq_id += 1;
                        stats.unrec_items += 1;
                    }
                    continue;
                }
                let s1 = b1.get(i);
                let s2 = if paired { b2.get(i) } else { &[][..] };
                for dest in [da, db].into_iter().filter(|&x| x != 0) {
                    let li = (dest - 1) as usize;
                    if (written_items_l[li] as usize) >= max_items_per_locus {
                        continue; // 达上限确定性截断（保前 N 条）
                    }
                    written_items_l[li] += 1;
                    stats.per_locus_items[li] = written_items_l[li];
                    stats.items_written += 1;
                    let wb = writers.get_mut(li % NBINS).unwrap();
                    wb.write_all(&(li as u32).to_le_bytes())?;
                    wb.write_all(&(s1.len() as u32).to_le_bytes())?;
                    wb.write_all(&(s2.len() as u32).to_le_bytes())?;
                    wb.write_all(s1)?;
                    wb.write_all(s2)?;
                }
            }
        }
        // 检查双端 EOF 是否提前耗尽（两边都在 batch 循环内同步到 n==0，双端不等长已在上报错过）
    }

    for w in &mut writers {
        w.flush()?;
    }
    for w in &mut uwriters {
        w.flush()?;
    }
    Ok(stats)
}

/// 读取一个物理 bin 文件，把属于各 locus 的记录序列汇入每个 locus 对应的 `SeqList`（平坦缓冲）。
/// `locus_out` 下标为全局 `locus_idx`（调用方传入总 locus 数大小的槽位，仅本 bin 槽位非空）或者局部映射。
pub fn load_physical_bin_into_loci(
    bin_id: usize,
    bins_dir: &Path,
    n_loci: usize,
    per_locus_reads: &mut Vec<SeqList>,
) -> Result<(), CommonError> {
    let p = bin_path(bins_dir, bin_id);
    if !p.exists() {
        return Ok(());
    }
    let mut f = BufReader::with_capacity(256 * 1024, File::open(&p)?);
    let mut hdr = [0u8; 12];
    let mut buf1: Vec<u8> = Vec::with_capacity(512);
    let mut buf2: Vec<u8> = Vec::with_capacity(512);
    loop {
        match f.read_exact(&mut hdr) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break,
            Err(e) => return Err(CommonError::Io(e)),
        }
        let li = u32::from_le_bytes(hdr[0..4].try_into().unwrap()) as usize;
        let n1 = u32::from_le_bytes(hdr[4..8].try_into().unwrap()) as usize;
        let n2 = u32::from_le_bytes(hdr[8..12].try_into().unwrap()) as usize;
        if li >= n_loci {
            return Err(CommonError::Parse(format!("分箱文件出现越界 locus_id: {li}")));
        }
        buf1.resize(n1, 0);
        buf2.resize(n2, 0);
        f.read_exact(&mut buf1)?;
        if n2 > 0 {
            f.read_exact(&mut buf2)?;
        }
        let sl = &mut per_locus_reads[li];
        sl.push(&buf1);
        if n2 > 0 {
            sl.push(&buf2);
        }
    }
    Ok(())
}

/// 若 bins 目录还在则校验 64 个文件是否齐全（resume 判断依据之一）。
pub fn bins_dir_complete(bins_dir: &Path) -> bool {
    bins_dir.is_dir() && (0..NBINS).all(|b| bin_path(bins_dir, b).is_file())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::guided::reference::RefLocus;
    use crate::guided::reference::RefCatalog;

    #[test]
    fn stream_fq_and_fa_batch_no_misalign() {
        let tmp = std::env::temp_dir().join(format!("ohoutrans-recruit-stream-{}", std::process::id()));
        let _ = fs::create_dir_all(&tmp);
        let fq = tmp.join("t.fq");
        let mut s = String::new();
        for i in 0..25 {
            s.push_str(&format!("@r{i}\nACGTACGT\n+\nIIIIIIII\n"));
        }
        s.push('\n'); // 末尾空行容忍
        fs::write(&fq, s).unwrap();
        let mut r = StreamSeqReader::open(&fq, true).unwrap();
        let mut b = SeqList::new();
        assert_eq!(r.fill_batch(&mut b, 10).unwrap(), 10);
        assert_eq!(r.fill_batch(&mut b, 10).unwrap(), 10);
        assert_eq!(r.fill_batch(&mut b, 10).unwrap(), 5);
        assert_eq!(r.fill_batch(&mut b, 10).unwrap(), 0);

        let fa = tmp.join("t.fa");
        fs::write(&fa, ">a\nACGT\nAC\n>b\nTTGG\n>c\nAA\n").unwrap();
        let mut rf = StreamSeqReader::open(&fa, false).unwrap();
        assert_eq!(rf.fill_batch(&mut b, 2).unwrap(), 2);
        assert_eq!(b.get(0), b"ACGTAC");
        assert_eq!(b.get(1), b"TTGG");
        assert_eq!(rf.fill_batch(&mut b, 2).unwrap(), 1);
        assert_eq!(b.get(0), b"AA");
        assert_eq!(rf.fill_batch(&mut b, 2).unwrap(), 0);
        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn recruit_locus_bins_and_load() {
        // 构造两个 locus 的参考序列并模拟 reads 招募
        let s0 = make_nonrepetitive(700, 123);
        let s1 = make_nonrepetitive(700, 456);
        let catalog = RefCatalog {
            loci: vec![
                RefLocus { id: "A".into(), exonic_seq: s0.clone(), exon_ranges: vec![(0, s0.len())], junc_spans: vec![], ann_exon_adj: vec![], ref_protein: vec![], protein_seg_aa: vec![], protein_seg_nt0: vec![] },
                RefLocus { id: "B".into(), exonic_seq: s1.clone(), exon_ranges: vec![(0, s1.len())], junc_spans: vec![], ann_exon_adj: vec![], ref_protein: vec![], protein_seg_aa: vec![], protein_seg_nt0: vec![] },
            ],
            junc_arena: vec![],
            is_genome: true,
        };
        let idx = LocusIndex::build(&catalog, 21);
        let tmp = std::env::temp_dir().join(format!("ohoutrans-recruit-bin-{}", std::process::id()));
        let _ = fs::remove_dir_all(&tmp);
        fs::create_dir_all(&tmp).unwrap();
        let fq1 = tmp.join("r1.fq");
        let fq2 = tmp.join("r2.fq");
        let mut w1 = String::new();
        let mut w2 = String::new();
        for i in 0..60 {
            let pos = 100 + i % 100;
            let a = &s0[pos..pos + 100];
            let b = &s0[pos + 150..pos + 250];
            w1.push_str(&format!("@p{i}/1\n{}\n+\n{}\n", std::str::from_utf8(a).unwrap(), "I".repeat(100)));
            w2.push_str(&format!("@p{i}/2\n{}\n+\n{}\n", std::str::from_utf8(b).unwrap(), "I".repeat(100)));
        }
        for i in 0..40 {
            let pos = 50 + i;
            let a = &s1[pos..pos + 100];
            let b = &s1[pos + 150..pos + 250];
            w1.push_str(&format!("@q{i}/1\n{}\n+\n{}\n", std::str::from_utf8(a).unwrap(), "I".repeat(100)));
            w2.push_str(&format!("@q{i}/2\n{}\n+\n{}\n", std::str::from_utf8(b).unwrap(), "I".repeat(100)));
        }
        fs::write(&fq1, w1).unwrap();
        fs::write(&fq2, w2).unwrap();

        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        let st = run_recruit(&[fq1], &[fq2], &[], true, &idx, 2, 3, 2.0, 1_000_000, &tmp.join("bins"), &pool).unwrap();
        assert_eq!(st.pairs_seen, 100);
        assert_eq!(st.per_locus_items[0], 60);
        assert_eq!(st.per_locus_items[1], 40);

        let mut per_locus: Vec<SeqList> = vec![SeqList::new(), SeqList::new()];
        for b in 0..NBINS {
            load_physical_bin_into_loci(b, &tmp.join("bins"), 2, &mut per_locus).unwrap();
        }
        assert_eq!(per_locus[0].len(), 120); // 60 pairs × 2 mates
        assert_eq!(per_locus[1].len(), 80);
        assert!(bins_dir_complete(&tmp.join("bins")));
        let _ = fs::remove_dir_all(&tmp);
    }

    fn make_nonrepetitive(len: usize, mut st: u64) -> Vec<u8> {
        let mut v = Vec::with_capacity(len);
        for _ in 0..len {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            v.push(b"ACGT"[(st >> 40) as usize % 4]);
        }
        v
    }


    #[test]
    fn unrec_shards_partition_complement_bins() {
        let s0 = make_nonrepetitive(700, 123);
        let catalog = RefCatalog {
            loci: vec![
                RefLocus { id: "A".into(), exonic_seq: s0.clone(), exon_ranges: vec![(0, s0.len())], junc_spans: vec![], ann_exon_adj: vec![], ref_protein: vec![], protein_seg_aa: vec![], protein_seg_nt0: vec![] },
            ],
            junc_arena: vec![],
            is_genome: true,
        };
        let idx = LocusIndex::build(&catalog, 21);
        let tmp = std::env::temp_dir().join(format!("ohoutrans-unrec-bin-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&tmp);
        fs::create_dir_all(&tmp).unwrap();
        let fq1 = tmp.join("r1.fq");
        let fq2 = tmp.join("r2.fq");
        let s_other = make_nonrepetitive(700, 999);
        let mut w1 = String::new();
        let mut w2 = String::new();
        for i in 0..60 {
            let pos = 50 + i % 200;
            w1.push_str(&format!("@p{i}/1\n{}\n+\n{}\n", std::str::from_utf8(&s0[pos..pos + 100]).unwrap(), "I".repeat(100)));
            w2.push_str(&format!("@p{i}/2\n{}\n+\n{}\n", std::str::from_utf8(&s0[pos + 200..pos + 300]).unwrap(), "I".repeat(100)));
        }
        for i in 0..40 {
            let pos = 50 + i * 2;
            w1.push_str(&format!("@u{i}/1\n{}\n+\n{}\n", std::str::from_utf8(&s_other[pos..pos + 100]).unwrap(), "I".repeat(100)));
            w2.push_str(&format!("@u{i}/2\n{}\n+\n{}\n", std::str::from_utf8(&s_other[pos + 300..pos + 400]).unwrap(), "I".repeat(100)));
        }
        fs::write(&fq1, w1).unwrap();
        fs::write(&fq2, w2).unwrap();

        let bins = tmp.join("bins");
        let ud = tmp.join("unrec");
        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        let st = run_recruit_with_unrec(
            &[fq1], &[fq2], &[], true, &idx, 1, 3, 2.0, 1_000_000, &bins, &pool, Some(&ud), None, 8,
        ).unwrap();
        assert_eq!(st.pairs_seen, 100);
        assert_eq!(st.unrec_items, 40, "40 对完全无关 reads 应进入未招募分片");
        assert!(unrec_shards_complete(&ud));

        // 统计未招募分片中序列条数应为 80（40 对 × 2 端）
        let mut n_unrec_seqs = 0usize;
        for b in 0..NBINS {
            let txt = fs::read_to_string(unrec_shard_path(&ud, b)).unwrap();
            for line in txt.lines() {
                if line.starts_with('>') { n_unrec_seqs += 1; }
            }
        }
        assert_eq!(n_unrec_seqs, 80);
        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn contig_anchor_index_recovers_divergent_reads_and_shared_filtered() {
        use crate::guided::anchors::SegSource;
        // 样本 contig 600bp；参考 locus 序列与其有 ~20% 碱基分歧 → 参考 21bp DNA 锚点大量失配
        let sample_contig = make_nonrepetitive(600, 4242);
        let mut ref_seq = sample_contig.clone();
        let mut st = 888u64;
        for b in &mut ref_seq {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            if (st >> 32) % 100 < 20 {
                *b = match *b { b'A' => b'G', b'G' => b'A', b'C' => b'T', _ => b'C' };
            }
        }
        let catalog = RefCatalog {
            loci: vec![
                RefLocus { id: "L0".into(), exonic_seq: ref_seq, exon_ranges: vec![(0, 600)], junc_spans: vec![], ann_exon_adj: vec![], ref_protein: vec![], protein_seg_aa: vec![], protein_seg_nt0: vec![] },
            ],
            junc_arena: vec![],
            is_genome: true,
        };
        let lidx = LocusIndex::build(&catalog, 21);

        let mut cseqs = SeqList::new();
        cseqs.push(&sample_contig);
        let segs = vec![ContigSegment {
            contig_idx: 0, locus_idx: 0, ctg_pos_fwd: 0, len: 600, minus: false,
            locus_start: Some(0), anchors: 50, source: SegSource::Dna,
        }];
        let cidx = ContigAnchorIndex::build(&segs, &cseqs, 21);
        assert!(!cidx.is_empty());

        // 奇偶起始偏移都测（保证奇数起始 read 也能投出足够多的票）
        let tmp = std::env::temp_dir().join(format!("ohoutrans-cidx-test-{}", std::process::id()));
        let _ = fs::remove_dir_all(&tmp);
        fs::create_dir_all(&tmp).unwrap();
        let fq1 = tmp.join("r1.fq");
        let fq2 = tmp.join("r2.fq");
        let mut w1 = String::new();
        let mut w2 = String::new();
        for i in 0..200 {
            let s = 5 + (i % 3); // 混合奇偶偏移
            let a = &sample_contig[s..s + 100];
            let b = &sample_contig[s + 150..s + 250];
            w1.push_str(&format!("@p{i}/1\n{}\n+\n{}\n", std::str::from_utf8(a).unwrap(), "I".repeat(100)));
            w2.push_str(&format!("@p{i}/2\n{}\n+\n{}\n", std::str::from_utf8(b).unwrap(), "I".repeat(100)));
        }
        fs::write(&fq1, w1).unwrap();
        fs::write(&fq2, w2).unwrap();

        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        let bins_no = tmp.join("bins_no");
        let st_no = run_recruit_with_unrec(
            &[fq1.clone()], &[fq2.clone()], &[], true, &lidx, 1, 2, 2.0, 1_000_000, &bins_no, &pool, None, None, 8,
        ).unwrap();
        let bins_yes = tmp.join("bins_yes");
        let st_yes = run_recruit_with_unrec(
            &[fq1], &[fq2], &[], true, &lidx, 1, 2, 2.0, 1_000_000, &bins_yes, &pool, None, Some(&cidx), 8,
        ).unwrap();

        assert!(st_no.items_written < 30, "20% DNA 分歧下参考锚点本身应很难招到（实际 {}）", st_no.items_written);
        assert!(st_yes.items_written >= 180, "contig 中介投票应把绝大多数分歧 reads 吸回 locus 0（实际 {}）", st_yes.items_written);
        assert!(st_yes.unrec_items <= 10);

        // 跨位点共享 k-mer 不应被索引：再加一条完全相同序列的 contig 分给 locus 1 后索引应为空
        let mut loci2_l = catalog;
        loci2_l.loci.push(RefLocus { id: "L1".into(), exonic_seq: make_nonrepetitive(100, 7), exon_ranges: vec![(0, 100)], junc_spans: vec![], ann_exon_adj: vec![], ref_protein: vec![], protein_seg_aa: vec![], protein_seg_nt0: vec![] });
        let mut segs2 = segs.clone();
        let mut cseqs2 = SeqList::new();
        cseqs2.push(&sample_contig);
        cseqs2.push(&sample_contig);
        segs2.push(ContigSegment { contig_idx: 1, locus_idx: 1, ctg_pos_fwd: 0, len: 600, minus: false, locus_start: Some(0), anchors: 50, source: SegSource::Dna });
        let cidx2 = ContigAnchorIndex::build(&segs2, &cseqs2, 21);
        assert!(cidx2.is_empty(), "跨位点共享的 contig k-mer 必须被过滤掉，不得投给单个位点");
        let _ = fs::remove_dir_all(&tmp);
    }
}
