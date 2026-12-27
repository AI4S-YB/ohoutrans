//! 未招募 reads 救援通道：「自行 de novo → miniprot 参考蛋白拆解近参考路径」。
//!
//! 动机（本种与跨物种一致）：
//! - 原始 reads 招募只靠参考外显子 DNA locus-unique k-mer，跨物种分歧大时锚点断得多，没招募到的 reads
//!   里常含编码序列分歧较大、但氨基酸保守的区域；本种里也能补回 novel / 低锚点区 reads。
//! - 本通道把**完全未被招募**的 reads 分 64 shard 自行紧凑 de Bruijn unitig 组装成干净样本 contig，
//!   再交给 `miniprot` 把参考基因蛋白比对到 contig 核酸上，按 `cs:Z` 的密码子可信连续块（`aa_known`）
//!   沿参考蛋白 N→C / locus 外显子坐标顺序拼接 contig 切片：`~` 内含子已在 `cs_runs` 中跳过（自动剪接），
//!   密码子框断裂后的块被 `aa_known` 滤掉，最后得到的候选路径 **100% 碱基来自样本 de novo contig**，
//!   不使用任何未见证参考碱基；随后作为各基因候选并入 Stage 5 统一去重与命名。

use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use ohoutrans_common::error::CommonError;
use ohoutrans_common::io_util::open_maybe_gz;
use rayon::prelude::*;
use rustc_hash::FxHashMap;

use super::kmer2::{base_bits, decode_fwd, revcomp_val_u64};
use super::miniprot::{cs_runs, run_miniprot_with_extra, MiniprotParams, PafRec};
use super::recruit::NBINS;
use super::reference::{RefCatalog, SeqList};

const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

pub struct UnrecRescueParams {
    pub k: usize,            // guided_local_k（15..=31）
    pub min_cov: u32,        // guided_min_cov（unitig 节点最低 read k-mer 计数）
    pub min_contig: usize,   // unrec_min_contig（默认 120bp）
    pub min_path_len: usize, // min_contig_length（并入主输出基因候选的最短路径长度）
    pub min_block: usize,    // cs run 最小块长（bp，默认 24）
    pub keep_frac: f64,      // contig 间 best AS 得分保留比（默认 0.5）
    pub miniprot_bin: PathBuf,
    pub max_intron: i64,
    pub cpu: usize,
    pub no_cleanup: bool,
}

#[derive(Debug, Default, Clone, Copy)]
pub struct UnrecRescueStats {
    pub unrec_reads_loaded: usize,
    pub unitigs_raw: usize,
    pub unitigs_unique: usize,
    pub miniprot_target_contigs: usize,
    pub miniprot_paf_records: usize,
    pub paths_written: usize,
    pub loci_with_paths: usize,
    /// 拆出并写入 unrec_pieces.fa 喂给 Stage 5 局部组装的样本外显子块数（每 locus 去重封顶 64 块）。
    pub pieces_emitted: usize,
}

fn mask_k(k: usize) -> u64 {
    (1u64 << (2 * k)) - 1
}

fn roll_count_canon(seq: &[u8], k: usize, map: &mut FxHashMap<u64, u32>) {
    if seq.len() < k {
        return;
    }
    let m = mask_k(k);
    let sh = 2 * (k - 1);
    let mut f = 0u64;
    let mut r = 0u64;
    let mut v = 0usize;
    for &c in seq {
        let b = base_bits(c);
        if b == 0xFF {
            f = 0;
            r = 0;
            v = 0;
            continue;
        }
        f = ((f << 2) | u64::from(b)) & m;
        r = (r >> 2) | (u64::from(b ^ 3) << sh);
        v += 1;
        if v >= k {
            *map.entry(f.min(r)).or_insert(0) += 1;
        }
    }
}

fn find_node_val(nodes: &[(u64, u32)], val: u64) -> Option<usize> {
    let p = nodes.partition_point(|x| x.0 < val);
    if p < nodes.len() && nodes[p].0 == val {
        Some(p)
    } else {
        None
    }
}

/// 单 shard 紧凑 de Bruijn unitig 组装（无每基因 64 条截断——这里按 shard 全量保留达标 unitig）。
fn assemble_shard_unitigs(reads: &SeqList, k: usize, min_cov: u32, min_len: usize, out: &mut SeqList) {
    if reads.is_empty() {
        return;
    }
    let k = k.min(31);
    let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
    for i in 0..reads.len() {
        roll_count_canon(reads.get(i), k, &mut counts);
    }
    let mut nodes: Vec<(u64, u32)> = Vec::new();
    for (&key, &cnt) in &counts {
        if cnt >= min_cov {
            nodes.push((key, cnt));
            nodes.push((revcomp_val_u64(key, k), cnt));
        }
    }
    nodes.sort_unstable_by_key(|x| x.0);
    nodes.dedup_by_key(|x| x.0);
    let n = nodes.len();
    if n == 0 {
        return;
    }

    let mask = mask_k(k);
    let sh = 2 * (k - 1);
    let mut out_deg = vec![0u8; n];
    let mut out_next = vec![u32::MAX; n];
    let mut in_deg = vec![0u8; n];
    let mut in_pred = vec![u32::MAX; n];
    for i in 0..n {
        let val = nodes[i].0;
        let mut od = 0u8;
        let mut on = u32::MAX;
        let mut id = 0u8;
        let mut ip = u32::MAX;
        for b in 0..4u64 {
            let nv = ((val << 2) | b) & mask;
            if let Some(j) = find_node_val(&nodes, nv) {
                od += 1;
                on = j as u32;
            }
            let pv = ((val >> 2) | (b << sh)) & mask;
            if let Some(j) = find_node_val(&nodes, pv) {
                id += 1;
                ip = j as u32;
            }
        }
        out_deg[i] = od;
        out_next[i] = on;
        in_deg[i] = id;
        in_pred[i] = ip;
    }

    let mut visited = vec![false; n];
    let mut chain: Vec<u32> = Vec::new();
    let mut seq_buf: Vec<u8> = Vec::new();

    let emit_chain = |chain: &[u32], out: &mut SeqList, seq_buf: &mut Vec<u8>| {
        if chain.is_empty() {
            return;
        }
        seq_buf.clear();
        seq_buf.extend_from_slice(&decode_fwd(nodes[chain[0] as usize].0, k));
        for &iu in &chain[1..] {
            seq_buf.push(BASES[(nodes[iu as usize].0 & 3) as usize]);
        }
        if seq_buf.len() >= min_len {
            out.push(seq_buf);
        }
    };

    // 非环源点优先
    for i in 0..n {
        if visited[i] {
            continue;
        }
        let is_start = if in_deg[i] != 1 {
            true
        } else {
            out_deg[in_pred[i] as usize] != 1
        };
        if !is_start {
            continue;
        }
        chain.clear();
        visited[i] = true;
        chain.push(i as u32);
        let mut cur = i;
        while out_deg[cur] == 1 {
            let nxt = out_next[cur] as usize;
            if in_deg[nxt] != 1 || visited[nxt] {
                break;
            }
            visited[nxt] = true;
            chain.push(nxt as u32);
            cur = nxt;
        }
        emit_chain(&chain, out, &mut seq_buf);
    }
    // 环兜底
    for i in 0..n {
        if visited[i] {
            continue;
        }
        chain.clear();
        let mut cur = i;
        loop {
            if visited[cur] {
                break;
            }
            visited[cur] = true;
            chain.push(cur as u32);
            if out_deg[cur] != 1 {
                break;
            }
            let nxt = out_next[cur] as usize;
            if visited[nxt] {
                break;
            }
            cur = nxt;
        }
        emit_chain(&chain, out, &mut seq_buf);
    }
}

fn read_fasta_shard_into(path: &Path, sl: &mut SeqList) -> Result<(), CommonError> {
    let r = open_maybe_gz(path)?;
    let mut br = BufReader::with_capacity(256 * 1024, r);
    let mut line: Vec<u8> = Vec::with_capacity(512);
    let mut cur: Vec<u8> = Vec::with_capacity(256);
    loop {
        line.clear();
        let n = br.read_until(b'\n', &mut line)?;
        if n == 0 {
            break;
        }
        while line.last() == Some(&b'\n') || line.last() == Some(&b'\r') {
            line.pop();
        }
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if !cur.is_empty() {
                sl.push(&cur);
                cur.clear();
            }
        } else {
            cur.extend(line.iter().map(|b| b.to_ascii_uppercase()));
        }
    }
    if !cur.is_empty() {
        sl.push(&cur);
    }
    Ok(())
}

#[inline]
fn push_base_comp(b: u8, dst: &mut Vec<u8>) {
    let c = match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        other => other,
    };
    dst.push(c);
}

/// 从 miniprot PAF `cs` 拆解参考蛋白路径：
/// 对每条 contig 在每个基因 locus 选最佳 `AS` 记录（受 contig 最佳 `AS` 的 `keep_frac` 竞争约束），
/// 取其中 `aa_known && len >= min_block` 的 run 映射到 locus 外显子坐标的子片段，按 locus 坐标升序去重叠拼接。
/// 返回平坦 `out_seqs` 与平行 `out_loci`。
#[allow(clippy::too_many_arguments)]
pub(crate) fn build_reference_paths_from_paf(
    catalog: &RefCatalog,
    contigs: &SeqList,
    recs: &[PafRec],
    keep_frac: f64,
    min_block: usize,
    min_path_len: usize,
    out_seqs: &mut SeqList,
    out_loci: &mut Vec<u32>,
) {
    let mut best_as_c: FxHashMap<usize, i64> = FxHashMap::default();
    for r in recs {
        if let Some(ci) = r.tname.strip_prefix('N').and_then(|s| s.parse::<usize>().ok()) {
            if ci < contigs.len() {
                let e = best_as_c.entry(ci).or_insert(0);
                if r.score > *e {
                    *e = r.score;
                }
            }
        }
    }

    let mut best_pair: FxHashMap<(u32, u32), usize> = FxHashMap::default();
    for (ri, r) in recs.iter().enumerate() {
        let Some(li) = r.qname.strip_prefix('G').and_then(|s| s.parse::<usize>().ok()) else {
            continue;
        };
        let Some(ci) = r.tname.strip_prefix('N').and_then(|s| s.parse::<usize>().ok()) else {
            continue;
        };
        if li >= catalog.loci.len() || ci >= contigs.len() || r.tlen != contigs.get(ci).len() as i64 {
            continue;
        }
        let max_aa_q = catalog.loci[li]
            .protein_seg_aa
            .last()
            .map(|x| x.1)
            .unwrap_or(0);
        if r.qe as usize > max_aa_q {
            continue;
        }
        let best_c = best_as_c.get(&ci).copied().unwrap_or(r.score);
        if r.score > 0 && (r.score as f64) < (best_c as f64) * keep_frac {
            continue;
        }
        let key = (ci as u32, li as u32);
        match best_pair.get(&key) {
            None => {
                best_pair.insert(key, ri);
            }
            Some(&old_ri) => {
                if recs[ri].score > recs[old_ri].score {
                    best_pair.insert(key, ri);
                }
            }
        }
    }

    let mut pairs: Vec<((u32, u32), usize)> = best_pair.into_iter().collect();
    pairs.sort_by_key(|(k, _)| *k);

    let mut buf: Vec<u8> = Vec::new();
    let mut pieces: Vec<(i64, usize, i64)> = Vec::new(); // (locus_lo, len_bp, t0_contig_fwd)
    for (key, ri) in &pairs {
        let (ci_u, li_u) = *key;
        let r = &recs[*ri];
        let ci = ci_u as usize;
        let li = li_u as usize;
        let locus = &catalog.loci[li];
        let Some(cs) = r.cs.as_deref() else {
            continue;
        };
        let contig = contigs.get(ci);
        let clen = contig.len() as i64;
        let view0 = if r.minus {
            r.tlen - r.tend
        } else {
            r.tstart
        };
        pieces.clear();
        for run in cs_runs(cs, r.qs, view0) {
            if run.len < min_block as i64 || !run.aa_known || run.aa_end <= run.aa0 || run.aa0 < 0 {
                continue;
            }
            let (f_lo, f_hi) = if r.minus {
                (r.tlen - (run.view_lo + run.len), r.tlen - run.view_lo)
            } else {
                (run.view_lo, run.view_lo + run.len)
            };
            for (si, &(seg_a0, seg_a1)) in locus.protein_seg_aa.iter().enumerate() {
                let s0 = run.aa0.max(seg_a0 as i64);
                let s1 = run.aa_end.min(seg_a1 as i64);
                if s1 <= s0 {
                    continue;
                }
                let nt0 = locus.protein_seg_nt0[si];
                let locus_lo = nt0 as i64 + 3 * (s0 - seg_a0 as i64);
                let len = 3 * (s1 - s0);
                let t0 = if !r.minus {
                    f_lo + 3 * (s0 - run.aa0)
                } else {
                    f_hi - 3 * (s0 - run.aa0) - len
                };
                let t1 = t0 + len;
                if t0 < f_lo || t1 > f_hi || t0 < 0 || t1 > clen {
                    continue;
                }
                if locus_lo < 0 || locus_lo + len > locus.exonic_len() as i64 {
                    continue;
                }
                pieces.push((locus_lo, len as usize, t0));
            }
        }
        if pieces.is_empty() {
            continue;
        }
        pieces.sort_by_key(|p| (p.0, p.1));

        buf.clear();
        let mut last_l_end = i64::MIN;
        let mut locus_covered_bp = 0usize;
        for &(lo, len, t0) in &pieces {
            let end_l = lo + len as i64;
            if end_l <= last_l_end {
                continue;
            }
            let trim_bp = if lo >= last_l_end {
                0
            } else {
                (last_l_end - lo) as usize
            };
            let take_bp = len - trim_bp;
            // 在 contig 前向坐标中取对应片段，并按蛋白/转录方向写入 buf
            if !r.minus {
                let src_lo = t0 as usize + trim_bp;
                buf.extend_from_slice(&contig[src_lo..src_lo + take_bp]);
            } else {
                // 反链：locus 末端对应 contig 低端，跳过 oriented 头部 trim_bp 对应截去 contig 高端 trim_bp
                let src_lo = t0 as usize;
                let src_hi = (t0 + len as i64) as usize - trim_bp;
                for &b in contig[src_lo..src_hi].iter().rev() {
                    push_base_comp(b, &mut buf);
                }
            }
            locus_covered_bp += take_bp;
            last_l_end = end_l;
        }
        if buf.len() >= min_path_len && locus_covered_bp >= min_path_len / 2 {
            out_seqs.push(&buf);
            out_loci.push(li_u);
        }
    }
}

/// 执行完整「未招募分片 → 自 de novo unitig → miniprot 拆解近参考路径」流程，写出候选 FASTA（记录名 `>L{locus_idx}`）。
pub fn run_unrec_rescue(
    catalog: &RefCatalog,
    unrec_dir: &Path,
    out_fa: &Path,
    out_pieces_fa: &Path,
    mp_work_dir: &Path,
    p: &UnrecRescueParams,
    pool: &rayon::ThreadPool,
) -> Result<UnrecRescueStats, CommonError> {
    let shard_res: Vec<Result<(SeqList, usize), CommonError>> = pool.install(|| {
        (0..NBINS)
            .into_par_iter()
            .map(|b| {
                let path = unrec_dir.join(format!("shard_{b:02}.fa"));
                let mut sl = SeqList::new();
                if path.is_file() {
                    read_fasta_shard_into(&path, &mut sl)?;
                }
                let n_reads = sl.len();
                let mut u = SeqList::new();
                assemble_shard_unitigs(&sl, p.k, p.min_cov, p.min_contig, &mut u);
                Ok((u, n_reads))
            })
            .collect()
    });

    let mut unitigs_raw: SeqList = SeqList::new();
    let mut unrec_reads_loaded = 0usize;
    for r in shard_res {
        let (u, nr) = r?;
        unrec_reads_loaded += nr;
        for i in 0..u.len() {
            unitigs_raw.push(u.get(i));
        }
    }

    // 精确去完全重复（按字节切片排序 span，O(N log N)，不做 O(N^2) 包含扫描）
    let mut spans: Vec<(u32, u32)> = unitigs_raw.spans.clone();
    spans.sort_by(|&(a0, al), &(b0, bl)| {
        let sa = &unitigs_raw.data[a0 as usize..(a0 + al) as usize];
        let sb = &unitigs_raw.data[b0 as usize..(b0 + bl) as usize];
        sa.cmp(sb).then(al.cmp(&bl))
    });
    let mut unrec_contigs: SeqList = SeqList::new();
    let mut last_pushed: Option<(u32, u32)> = None;
    for sp in spans {
        if last_pushed == Some(sp) {
            continue;
        }
        // 不同偏移但同字节序列需比内容
        let is_dup = last_pushed
            .map(|(po, pl)| {
                if pl != sp.1 {
                    false
                } else {
                    let a = &unitigs_raw.data[po as usize..(po + pl) as usize];
                    let b = &unitigs_raw.data[sp.0 as usize..(sp.0 + sp.1) as usize];
                    a == b
                }
            })
            .unwrap_or(false);
        if is_dup {
            continue;
        }
        unrec_contigs.push(&unitigs_raw.data[sp.0 as usize..(sp.0 + sp.1) as usize]);
        last_pushed = Some(sp);
    }

    let mut stats = UnrecRescueStats {
        unrec_reads_loaded,
        unitigs_raw: unitigs_raw.len(),
        unitigs_unique: unrec_contigs.len(),
        ..UnrecRescueStats::default()
    };

    fs::create_dir_all(mp_work_dir)?;
    if unrec_contigs.is_empty() {
        fs::write(out_fa, b"")?;
        fs::write(out_pieces_fa, b"")?;
        return Ok(stats);
    }

    let mp_params = MiniprotParams {
        bin: p.miniprot_bin.clone(),
        cpu: p.cpu.max(1),
        min_contig: p.min_contig,
        min_block: p.min_block,
        max_intron: p.max_intron,
        keep_frac: p.keep_frac,
    };
    let placed_false = vec![false; unrec_contigs.len()];
    // 1) 长路径候选沿用严格 miniprot 参数（与 Stage 3 一致的 --outs 默认与次要比对抑制保持 v1 口径）：
    //    只产数千条高质量样本剪接长路径，避免宽松次级比对产生数万条弱旁系长串直接挤占候选名额。
    let (_strict_segs, strict_recs, strict_stats) = run_miniprot_with_extra(
        catalog,
        &unrec_contigs,
        &placed_false,
        &mp_params,
        &[],
        &mp_work_dir.join("strict"),
        p.no_cleanup,
    )?;
    // 2) 外显子块（喂给 Stage 5 局部 unitig 图当 contig 片段）需要看到同一蛋白的非最佳 contig 局部块：
    //    未招募/远缘片段大量是覆盖蛋白 20%~40% 的局部编码块，默认 --outs=0.99 会把它们压掉。
    //    这里单独用宽松次级输出（-p 0.2 -N 100 --outs=0.2 --outc=0.05）拆 cs 外显子块，只进局部图拼接、不直接进候选。
    let (pieces, _loose_recs, loose_stats) = run_miniprot_with_extra(
        catalog,
        &unrec_contigs,
        &placed_false,
        &mp_params,
        &["-p", "0.2", "-N", "100", "--outs=0.2", "--outc=0.05"],
        &mp_work_dir.join("loose"),
        p.no_cleanup,
    )?;
    stats.miniprot_target_contigs = strict_stats.n_target_contigs;
    stats.miniprot_paf_records = strict_stats.n_paf_records + loose_stats.n_paf_records;

    // 把 cs 拆出的有坐标样本外显子块按 locus 写出 unrec_pieces.fa，供 Stage 5 当 contig 片段进局部 unitig 图拼接。
    // 仅收长度 >= k（k-1 衔接且至少含 1 个图 k-mer 节点）的块；每 locus 内按字节去重且最多保留 64 个不同块防爆。
    let k_min_piece = p.k.clamp(15, 31);
    let mut piece_seqs: SeqList = SeqList::new();
    let mut piece_loci: Vec<u32> = Vec::new();
    let mut pbuf: Vec<u8> = Vec::new();
    for pc in &pieces {
        if (pc.len as usize) < k_min_piece {
            continue;
        }
        let ci = pc.contig_idx as usize;
        if ci >= unrec_contigs.len() {
            continue;
        }
        pbuf.clear();
        pc.append_oriented(unrec_contigs.get(ci), &mut pbuf);
        if pbuf.len() < k_min_piece {
            continue;
        }
        piece_seqs.push(&pbuf);
        piece_loci.push(pc.locus_idx);
    }
    // 按 (li, len desc, 原序号) 排序后每 locus 去重取前 64 块
    let mut p_ord: Vec<usize> = (0..piece_loci.len()).collect();
    p_ord.sort_by(|&a, &b| {
        piece_loci[a]
            .cmp(&piece_loci[b])
            .then(piece_seqs.spans[b].1.cmp(&piece_seqs.spans[a].1))
            .then(a.cmp(&b))
    });
    {
        let fp = File::create(out_pieces_fa)?;
        let mut w = BufWriter::new(fp);
        let mut cur_li: Option<u32> = None;
        let mut cur_cnt = 0usize;
        let mut fp_seen: rustc_hash::FxHashSet<u64> = rustc_hash::FxHashSet::default();
        for idx in p_ord {
            let li = piece_loci[idx];
            if cur_li != Some(li) {
                cur_li = Some(li);
                cur_cnt = 0;
                fp_seen.clear();
            }
            if cur_cnt >= 64 {
                continue;
            }
            let (s0, l0) = piece_seqs.spans[idx];
            let bytes = &piece_seqs.data[s0 as usize..(s0 + l0) as usize];
            let mut h: u64 = 0xcbf29ce484222325;
            for &x in bytes {
                h ^= u64::from(x);
                h = h.wrapping_mul(0x100000001b3);
            }
            if !fp_seen.insert(h) {
                continue;
            }
            cur_cnt += 1;
            stats.pieces_emitted += 1;
            writeln!(w, ">L{li}")?;
            for chunk in bytes.chunks(60) {
                w.write_all(chunk)?;
                w.write_all(b"\n")?;
            }
        }
        w.flush()?;
    }


    let mut path_seqs: SeqList = SeqList::new();
    let mut path_loci: Vec<u32> = Vec::new();
    build_reference_paths_from_paf(
        catalog,
        &unrec_contigs,
        &strict_recs,
        p.keep_frac,
        p.min_block,
        p.min_path_len,
        &mut path_seqs,
        &mut path_loci,
    );

    let mut order: Vec<usize> = (0..path_loci.len()).collect();
    order.sort_by(|&a, &b| {
        path_loci[a]
            .cmp(&path_loci[b])
            .then(path_seqs.spans[b].1.cmp(&path_seqs.spans[a].1))
            .then(a.cmp(&b))
    });
    // 每个 locus 内按序列精确去重
    let f = File::create(out_fa)?;
    let mut w = BufWriter::new(f);
    let mut last_locus: Option<u32> = None;
    let mut last_seq: Option<(u32, u32)> = None;
    for i in order {
        let li = path_loci[i];
        let (s0, l0) = path_seqs.spans[i];
        let bytes = &path_seqs.data[s0 as usize..(s0 + l0) as usize];
        if last_locus == Some(li) {
            if let Some((ps0, pl0)) = last_seq {
                if pl0 == l0 {
                    let pb = &path_seqs.data[ps0 as usize..(ps0 + pl0) as usize];
                    if pb == bytes {
                        continue;
                    }
                }
            }
        }
        if last_locus != Some(li) {
            stats.loci_with_paths += 1;
        }
        last_locus = Some(li);
        last_seq = Some((s0, l0));
        stats.paths_written += 1;
        writeln!(w, ">L{li}")?;
        for chunk in bytes.chunks(60) {
            w.write_all(chunk)?;
            w.write_all(b"\n")?;
        }
    }
    w.flush()?;
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::guided::miniprot::parse_paf;
    use crate::guided::reference::RefLocus;

    #[test]
    fn shard_unitig_assembly_recovers_template() {
        let mut st = 1234567u64;
        let tpl: Vec<u8> = (0..800)
            .map(|_| {
                st ^= st << 13;
                st ^= st >> 7;
                st ^= st << 17;
                b"ACGT"[(st >> 40) as usize % 4]
            })
            .collect();
        let mut reads = SeqList::new();
        for i in 0..4000usize {
            let s = (i * 37) % (tpl.len() - 100);
            reads.push(&tpl[s..s + 100]);
        }
        let mut out = SeqList::new();
        assemble_shard_unitigs(&reads, 25, 2, 120, &mut out);
        assert!(!out.is_empty(), "应有 unitig 产出");
        let max_l = (0..out.len()).map(|i| out.get(i).len()).max().unwrap_or(0);
        assert!(max_l >= 600, "应拼出长 unitig，最长只有 {max_l}");
        for i in 0..out.len() {
            assert!(out.get(i).iter().all(|&b| b"ACGT".contains(&b)));
        }
    }

    #[test]
    fn paf_path_builder_splices_intron_and_keeps_sample_bases() {
        // 构造参考 locus 外显子序列 300bp 非周期序列
        let mut st = 987654321u64;
        let ex: Vec<u8> = (0..300)
            .map(|_| {
                st ^= st << 13;
                st ^= st >> 7;
                st ^= st << 17;
                b"ACGT"[(st >> 40) as usize % 4]
            })
            .collect();
        // 样本 contig：ex[0..30] + 30bp 内含子（不是 ex 内容）+ ex[30..90] = 120bp
        // 用不含 N 的干扰序列避免 kmer2 跳过影响测试（cs 是手工给的不走 kmer 解析，但避免混淆）
        let intron = vec![b'A'; 30];
        let mut ctg = ex[0..30].to_vec();
        ctg.extend_from_slice(&intron);
        ctg.extend_from_slice(&ex[30..90]);
        assert_eq!(ctg.len(), 120);

        let locus = RefLocus {
            id: "G0".into(),
            exonic_seq: ex.clone(),
            exon_ranges: vec![(0, 300)],
            junc_spans: Vec::new(),
            ann_exon_adj: Vec::new(),
            ref_protein: vec![b'A'; 100],
            protein_seg_aa: vec![(0, 100)],
            protein_seg_nt0: vec![0],
        };
        let catalog = RefCatalog { loci: vec![locus], junc_arena: Vec::new(), is_genome: true };
        let mut contigs = SeqList::new();
        contigs.push(&ctg);

        // cs: :10~gt30ag:20 → run1 aa[0,10) target [0..30)，run2 aa[10,30) target view [60..120)
        // run2 对应 locus AA[10..30) = locus 坐标 [30..90)，其 contig 前向区间 [60..120) = ctg[60..120] = ex[30..90]
        let line = "G0\t100\t0\t30\t+\tN0\t120\t0\t120\t90\t90\t0\tAS:i:120\tcs:Z::10~gt30ag:20\n".to_string();
        let recs = parse_paf(&line).unwrap();
        let mut outs = SeqList::new();
        let mut oloci = Vec::new();
        build_reference_paths_from_paf(&catalog, &contigs, &recs, 0.5, 24, 50, &mut outs, &mut oloci);
        assert_eq!(outs.len(), 1, "应拆出 1 条参考路径候选");
        assert_eq!(oloci[0], 0);
        assert_eq!(outs.get(0), &ex[0..90], "拼接结果应恰好是外显子拼接样本序列，不含 30bp 内含子");
    }
}
