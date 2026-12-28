//! 位点局部 de Bruijn 图组装与多 isoform 路径追踪（纯 Rust，进程内）。
//!
//! 与 reseq2gene `localasm` 的关键区别（面向可变剪接多 isoform）：
//! - 不做 `chain_unitigs` 的 `used` 单次消费（共享外显子 unitig 可被多条 isoform 共同经过）；
//! - 不做 `cov_ratio>=2` 的 bubble 删除、不做等位 purge（isoform 表达量天然不同）；
//! - 参考只提供基因归属与**外显子轴单调软约束**（exonic 坐标向前允许跳跃=外显子跳跃），序列全部来自 unitig
//!   拼接（样本 reads/contig 碱基），不含 N、不含参考模板填充；
//! - 定位到该位点的 contig 片段以 `min_cov` 保底存在（不抬高 read 计数权重），图路径支持度优先取 read 计数。

use rustc_hash::{FxHashMap, FxHashSet};

use super::anchors::{locus_self_exact_map, map_exact_pos_lookup};
use super::kmer2::{decode_fwd, encode_fwd, for_each_canon_u64, revcomp, revcomp_val_u64};
use super::reference::SeqList;

const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

pub struct LocusGraphParams {
    pub k: usize,              // 15..=31
    pub min_cov: u32,          // >=1
    pub min_len: usize,        // >=100（args.min_contig_length）
    pub max_isoforms: usize,   // >=1
    pub map_k: usize,          // 覆盖/锚点投影 k（默认 21）
}

pub struct LocusAssemblyOut {
    pub seqs: SeqList, // 本基因候选 isoform 序列（已去完全重复、排序）
}

pub struct LocusScratch {
    counts: FxHashMap<u64, u32>,
    contig_keys: FxHashSet<u64>,
    nodes: Vec<(u64, u32)>, // (oriented val, supp)，按 val 排序
    out_deg: Vec<u8>,
    out_next: Vec<u32>,
    in_deg: Vec<u8>,
    in_pred: Vec<u32>,
    visited: Vec<bool>,
    chain: Vec<u32>,
    raw_u: SeqList,
    raw_supp: Vec<u32>,
    // 归一化到 locus 方向后的 unitig
    u_data: Vec<u8>,
    u_spans: Vec<(u32, u32)>,
    u_supp: Vec<u32>,
    u_proj: Vec<Option<(i64, i64)>>,
    // 边 CSR
    adj_off: Vec<usize>,
    adj_items: Vec<u32>,
    edge_rem: Vec<u32>,
    in_path: Vec<bool>,
    path: Vec<u32>,
    path_seq: Vec<u8>,
    // 候选结果
    cand_seq: Vec<Vec<u8>>,
    cand_score: Vec<u32>,
    // 微泡 Levenshtein 带状 DP 复用缓冲（避免逐对堆分配）
    ed_prev: Vec<u16>,
    ed_cur: Vec<u16>,
}

impl LocusScratch {
    pub fn new() -> Self {
        Self {
            counts: FxHashMap::default(),
            contig_keys: FxHashSet::default(),
            nodes: Vec::new(),
            out_deg: Vec::new(),
            out_next: Vec::new(),
            in_deg: Vec::new(),
            in_pred: Vec::new(),
            visited: Vec::new(),
            chain: Vec::new(),
            raw_u: SeqList::new(),
            raw_supp: Vec::new(),
            u_data: Vec::new(),
            u_spans: Vec::new(),
            u_supp: Vec::new(),
            u_proj: Vec::new(),
            adj_off: Vec::new(),
            adj_items: Vec::new(),
            edge_rem: Vec::new(),
            in_path: Vec::new(),
            path: Vec::new(),
            path_seq: Vec::new(),
            cand_seq: Vec::new(),
            cand_score: Vec::new(),
            ed_prev: Vec::new(),
            ed_cur: Vec::new(),
        }
    }

    fn clear(&mut self) {
        self.counts.clear();
        self.contig_keys.clear();
        self.nodes.clear();
        self.out_deg.clear();
        self.out_next.clear();
        self.in_deg.clear();
        self.in_pred.clear();
        self.visited.clear();
        self.chain.clear();
        self.raw_u.clear();
        self.raw_supp.clear();
        self.u_data.clear();
        self.u_spans.clear();
        self.u_supp.clear();
        self.u_proj.clear();
        self.adj_off.clear();
        self.adj_items.clear();
        self.edge_rem.clear();
        self.in_path.clear();
        self.path.clear();
        self.path_seq.clear();
        self.cand_seq.clear();
        self.cand_score.clear();
        self.ed_prev.clear();
        self.ed_cur.clear();
    }
}

fn roll_count_seq(seq: &[u8], k: usize, counts: &mut FxHashMap<u64, u32>, mut on_c: Option<&mut FxHashSet<u64>>) {
    if seq.len() < k {
        return;
    }
    let mask = (1u64 << (2 * k)) - 1;
    let shift_rc = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut valid = 0usize;
    for &c in seq.iter() {
        let b = super::kmer2::base_bits(c);
        if b == 0xFF {
            fwd = 0;
            rc = 0;
            valid = 0;
            continue;
        }
        fwd = ((fwd << 2) | u64::from(b)) & mask;
        rc = (rc >> 2) | (u64::from(b ^ 3) << shift_rc);
        valid += 1;
        if valid >= k {
            let key = fwd.min(rc);
            *counts.entry(key).or_insert(0) += 1;
            if let Some(ck) = on_c.as_deref_mut() {
                ck.insert(key);
            }
        }
    }
}
fn find_node(nodes: &[(u64, u32)], val: u64) -> Option<usize> {
    let p = nodes.partition_point(|&(v, _)| v < val);
    if p < nodes.len() && nodes[p].0 == val {
        Some(p)
    } else {
        None
    }
}

fn build_unitigs(scratch: &mut LocusScratch, k: usize) {
    let mask = (1u64 << (2 * k)) - 1;
    let shift_rc = 2 * (k - 1);
    let n = scratch.nodes.len();
    scratch.out_deg.resize(n, 0);
    scratch.out_next.resize(n, u32::MAX);
    scratch.in_deg.resize(n, 0);
    scratch.in_pred.resize(n, u32::MAX);

    for i in 0..n {
        let val = scratch.nodes[i].0;
        let mut od = 0u8;
        let mut onext = u32::MAX;
        for b in 0..4u64 {
            let nv = ((val << 2) | b) & mask;
            if let Some(j) = find_node(&scratch.nodes, nv) {
                od += 1;
                onext = j as u32;
            }
        }
        scratch.out_deg[i] = od;
        scratch.out_next[i] = onext;

        let mut id = 0u8;
        let mut ipred = u32::MAX;
        for b in 0..4u64 {
            let pv = ((val >> 2) | (b << shift_rc)) & mask;
            if let Some(j) = find_node(&scratch.nodes, pv) {
                id += 1;
                ipred = j as u32;
            }
        }
        scratch.in_deg[i] = id;
        scratch.in_pred[i] = ipred;
    }

    scratch.visited.clear();
    scratch.visited.resize(n, false);
    scratch.raw_u.clear();
    scratch.raw_supp.clear();

    let emit_chain = |chain: &mut Vec<u32>, out_u: &mut SeqList, out_supp: &mut Vec<u32>, nodes: &[(u64, u32)]| {
        if chain.is_empty() {
            return;
        }
        let first_v = nodes[chain[0] as usize].0;
        let mut seq = decode_fwd(first_v, k);
        let mut supp = nodes[chain[0] as usize].1;
        for &idx in &chain[1..] {
            let (v, s) = nodes[idx as usize];
            seq.push(BASES[(v & 3) as usize]);
            if s < supp {
                supp = s;
            }
        }
        out_u.push(&seq);
        out_supp.push(supp);
    };

    // 标准紧凑 dBG unitig：内部节点满足 in_deg==1 且前驱 out_deg==1 时才并入；分叉节点留给自身作起点，
    // 保证每个节点恰好属于一个 unitig，相邻 unitig 之间共享一个 k-1 重叠（连接边精确对应 k-1 重叠）。
    for i in 0..n {
        if scratch.visited[i] {
            continue;
        }
        let is_start = if scratch.in_deg[i] != 1 {
            true
        } else {
            let pred = scratch.in_pred[i] as usize;
            scratch.out_deg[pred] != 1
        };
        if !is_start {
            continue;
        }
        scratch.chain.clear();
        scratch.visited[i] = true;
        scratch.chain.push(i as u32);
        let mut cur = i;
        while scratch.out_deg[cur] == 1 {
            let nxt = scratch.out_next[cur] as usize;
            if scratch.in_deg[nxt] != 1 || scratch.visited[nxt] {
                break;
            }
            scratch.visited[nxt] = true;
            scratch.chain.push(nxt as u32);
            cur = nxt;
        }
        let nodes_ref = &scratch.nodes;
        emit_chain(&mut scratch.chain, &mut scratch.raw_u, &mut scratch.raw_supp, nodes_ref);
    }

    // 环兜底
    for i in 0..n {
        if scratch.visited[i] {
            continue;
        }
        scratch.chain.clear();
        let mut cur = i;
        loop {
            if scratch.visited[cur] {
                break;
            }
            scratch.visited[cur] = true;
            scratch.chain.push(cur as u32);
            if scratch.out_deg[cur] != 1 {
                break;
            }
            let nxt = scratch.out_next[cur] as usize;
            if scratch.visited[nxt] {
                break;
            }
            cur = nxt;
        }
        let nodes_ref = &scratch.nodes;
        emit_chain(&mut scratch.chain, &mut scratch.raw_u, &mut scratch.raw_supp, nodes_ref);
    }
}

/// 将 query 序列按精确 k-mer 投到参考 exonic 序列的匹配片段（返回 query 前向区间与 locus 区间）。
/// 用于 unitig 参考单调约束与最终覆盖度/identity 统计（只读，不改写 query 序列）。
pub struct ProjSeg {
    pub q_lo: usize, // query 前向坐标
    pub q_hi: usize,
    pub l_lo: usize,
    pub l_hi: usize,
    pub plus: bool, // query 前向是否与 locus 参考方向一致
}

/// 由首末 plus 投影切片外推 unitig 在参考 exonic 轴上的起止区间 [lo, hi)。
/// 恢复 edge_ok 的前提「[lo, hi) 宽度约等于 unitig 长度」：精确 map_k 锚点只覆盖 query 内部锚点区段
/// [q_min, q_max)，跨物种分歧时首末各有未锚定头尾（d_head、d_tail），不外推会让相邻样本重叠 unitig 的
/// vl - uh 产生 (d_head_v + d_tail_u) 的正偏差，触发 vl >= uh - k - 6 下界误杀真实重叠边。
/// 首端用首切片局部对角线往左外推、末端用末切片局部对角线往右外推，对跨 junction 桥接 unitig 不串外显子。
fn extrapolate_u_proj(s_len: usize, own_slices: &[ProjSeg], ref_len: usize) -> Option<(i64, i64)> {
    if own_slices.is_empty() || ref_len == 0 {
        return None;
    }
    let first = &own_slices[0];
    let last = &own_slices[own_slices.len() - 1];
    let ref_max = ref_len as i64;
    let lo_raw = first.l_lo as i64 - first.q_lo as i64;
    let hi_raw = last.l_hi as i64 + (s_len as i64 - last.q_hi as i64);
    let lo = lo_raw.clamp(0, ref_max - 1);
    let hi = hi_raw.clamp(lo + 1, ref_max);
    Some((lo, hi))
}

pub fn project_to_ref_map(
    ref_map: &FxHashMap<u64, (u32, bool)>,
    ref_len: usize,
    query: &[u8],
    map_k: usize,
) -> Vec<ProjSeg> {
    if query.len() < map_k {
        return Vec::new();
    }
    // 收集 (plus, q_off, ref_pos)
    let mut hits: Vec<(bool, u32, u32)> = Vec::new();
    for_each_canon_u64(query, map_k, |off, canon, q_fwd_canon| {
        if off % 2 != 0 {
            return;
        }
        if let Some((rp, r_fwd_canon)) = map_exact_pos_lookup(ref_map, canon) {
            hits.push((q_fwd_canon == r_fwd_canon, off as u32, rp));
        }
    });
    if hits.is_empty() {
        return Vec::new();
    }
    // 计算对角参数 param：plus → delta = ref - q；minus → M = ref + (k-1) + q（locus = M - x）
    let param_of = |plus: bool, q_off: u32, r_pos: u32| -> i64 {
        if plus {
            i64::from(r_pos) - i64::from(q_off)
        } else {
            i64::from(r_pos) + (map_k as i64) - 1 + i64::from(q_off)
        }
    };
    let mut order: Vec<usize> = (0..hits.len()).collect();
    order.sort_by_key(|&i| {
        let (p, q, r) = hits[i];
        (p, param_of(p, q, r))
    });
    let mut segs: Vec<ProjSeg> = Vec::new();
    let tol = 20i64;
    let mut i = 0usize;
    while i < order.len() {
        let plus = hits[order[i]].0;
        let mut j = i + 1;
        // 同 plus 且相邻 param 差 <= tol 聚合
        while j < order.len() && hits[order[j]].0 == plus {
            let prev_p = param_of(plus, hits[order[j - 1]].1, hits[order[j - 1]].2);
            let cur_p = param_of(plus, hits[order[j]].1, hits[order[j]].2);
            if cur_p - prev_p > tol {
                break;
            }
            j += 1;
        }
        let n_h = j - i;
        let mut q_min = usize::MAX;
        let mut q_max = 0usize;
        let mut params: Vec<i64> = Vec::with_capacity(n_h);
        for &idx in &order[i..j] {
            let (_, qo, rp) = hits[idx];
            q_min = q_min.min(qo as usize);
            q_max = q_max.max(qo as usize + map_k);
            params.push(param_of(plus, qo, rp));
        }
        params.sort_unstable();
        let med = params[n_h / 2];
        let q_lo = q_min.min(query.len());
        let q_hi = q_max.min(query.len());
        let (l_lo_raw, l_hi_raw) = if plus {
            (q_lo as i64 + med, q_hi as i64 + med)
        } else {
            // locus = med - x，x ∈ [q_lo, q_hi) → locus ∈ [med - q_hi + 1, med - q_lo + 1)
            (med - q_hi as i64 + 1, med - q_lo as i64 + 1)
        };
        let l_lo = l_lo_raw.max(0).min(ref_len as i64) as usize;
        let l_hi = l_hi_raw.max(0).min(ref_len as i64) as usize;
        if l_hi > l_lo && q_hi > q_lo {
            segs.push(ProjSeg {
                q_lo,
                q_hi,
                l_lo,
                l_hi,
                plus,
            });
        }
        i = j;
    }
    segs
}

/// 位点组装公开入口：先用 ohoutrans-inchworm（IRKE）不可变计数器非破坏贪心延伸把招募噪声 reads
/// 变成干净的局部 contig，再把这些干净 contig 与定位 contig 片段一起做 unitig 图异构体路径分解。
pub fn assemble_locus(
    locus_seq: &[u8],
    reads: &SeqList,
    contig_segments: &[&[u8]],
    p: &LocusGraphParams,
    scratch: &mut LocusScratch,
) -> LocusAssemblyOut {
    // Stage A：IRKE 非破坏贪心延伸产干净局部 contig
    let clean_contigs = irke_local_clean_contigs(reads, contig_segments, p.k, p.min_cov, p.min_len);
    // Stage B：干净 contig 集合（局部 IRKE contigs + 定位 contig 片段）进 unitig 图路径分解
    let mut merged_contigs = SeqList::new();
    for i in 0..clean_contigs.len() {
        merged_contigs.push(clean_contigs.get(i));
    }
    for cs in contig_segments {
        if cs.len() >= p.k {
            merged_contigs.push(cs);
        }
    }
    let all_clean_slices: Vec<&[u8]> = (0..merged_contigs.len()).map(|i| merged_contigs.get(i)).collect();
    assemble_locus_isoforms_v2(locus_seq, reads, &all_clean_slices, p, scratch)
}

/// 用 ohoutrans 自己的 IRKE 引擎对单位点招募 reads 做非破坏贪心延伸（每步选最高覆盖邻居，错误分支不被跟随）。
/// 所有被调函数均为 ohoutrans-inchworm / ohoutrans-kmer 现有 `pub` 接口，不新增外部依赖。
pub(crate) fn irke_local_clean_contigs(
    reads: &SeqList,
    trusted_contigs: &[&[u8]],
    k: usize,
    min_cov: u32,
    min_len: usize,
) -> SeqList {
    use ohoutrans_inchworm::glibc_rand::GlibcRand;
    use ohoutrans_inchworm::irke::{
        build_inchworm_contig_from_seed, collect_nonzero_seeds, is_good_seed_kmer, prune_some_kmers,
        reconstruct_path_sequence, IrkeParams,
    };
    use ohoutrans_inchworm::kmer_counter::KmerCounter;
    use ohoutrans_kmer::counter::{count_fasta_data_layered, inject_trusted_kmers};

    let mut out = SeqList::new();
    if reads.is_empty() && trusted_contigs.is_empty() {
        return out;
    }
    let k = k.min(31);
    let mut reads_fa = Vec::with_capacity(reads.data.len() + reads.len() * 8 + 64);
    for i in 0..reads.len() {
        reads_fa.extend_from_slice(format!(">r{}\n", i).as_bytes());
        reads_fa.extend_from_slice(reads.get(i));
        reads_fa.push(b'\n');
    }
    let mut trusted_fa = Vec::with_capacity(1024);
    for (i, tc) in trusted_contigs.iter().enumerate() {
        if tc.len() >= k {
            trusted_fa.extend_from_slice(format!(">t{}\n", i).as_bytes());
            trusted_fa.extend_from_slice(tc);
            trusted_fa.push(b'\n');
        }
    }

    let per_thread = 4096usize.min(reads_fa.len() / 4 + 256);
    let mut counts = if !reads_fa.is_empty() {
        count_fasta_data_layered(&reads_fa, k, true, per_thread)
    } else {
        ohoutrans_kmer::counter::CountMap::default()
    };
    if !trusted_fa.is_empty() {
        inject_trusted_kmers(&mut counts, &trusted_fa, k, true);
    }
    if counts.is_empty() {
        return out;
    }
    let mut counter = KmerCounter::from_count_map(counts, k, true);
    prune_some_kmers(&mut counter, min_cov, 1.0, false, 0.005);

    let params = IrkeParams {
        min_seed_coverage: min_cov.max(1),
        ..Default::default()
    };
    let mut seeds = collect_nonzero_seeds(&counter);
    seeds.sort_unstable_by(|&(ka, ca), &(kb, cb)| cb.cmp(&ca).then(kb.cmp(&ka)));

    // 静音标准 IRKE 单线程主循环（等价 compute_sequence_assemblies_from_seeds，去掉逐 locus 的 stderr 文案）：
    // 已走通的 contig 路径 k-mer 立即清零，后续重复种子 O(1) 跳过——快速且每条 contig 互不重复抢骨架。
    let mut rng = GlibcRand::new(1);
    let mut produced: Vec<Vec<u8>> = Vec::new();
    for &(kmer, _) in &seeds {
        let kc = counter.get_kmer_count(kmer);
        if !is_good_seed_kmer(&counter, kmer, kc, &params) {
            continue;
        }
        if let Ok((path, _tc)) = build_inchworm_contig_from_seed(kmer, &counter, &params, &mut rng) {
            let (seq_s, _covs) = reconstruct_path_sequence(&counter, &path);
            let bytes = seq_s.into_bytes();
            for &pk in &path {
                counter.clear_kmer(pk);
            }
            // 局部队列保留较短也可参与后续拼接的 contig（过滤极短噪声）
            let keep_floor = min_len.min(k * 3).max(k);
            if bytes.len() >= keep_floor {
                produced.push(bytes);
            }
        }
    }

    // 包含去重：按长度降序保留最长代表 contig，剔除被更长 contig 完全包含者（最多 64 条/基因）
    produced.sort_by(|a, b| b.len().cmp(&a.len()).then(a.cmp(b)));
    let mut kept: Vec<Vec<u8>> = Vec::new();
    for s in produced {
        let slice = s.as_slice();
        if kept.iter().any(|ks| ks.as_slice().windows(slice.len()).any(|w| w == slice)) {
            continue;
        }
        kept.push(s);
        if kept.len() >= 64 {
            break;
        }
    }
    for s in &kept {
        out.push(s);
    }
    out
}

// ============================================================================
// 位点 isoform 路径求解 v2（修复 v1 `rem_in` 流量守恒失真与下标顺序 fallback 造成的碎片洪水）
// 核心约束：
// - 节点仍只来自干净 contig（IRKE + 定位 contig 片段）并过 min_cov 保底；k-mer 建 unitig 沿用已验证的压缩；
// - 相邻 unitig 必须精确 k-1 序列重叠 **且参考外显子轴位置单调向前、衔接位置贴住当前 unitig 末端**
//   （防止 k-1 微同源假重叠边乱跳与倒流锯齿，也让 mapped 主干成为严格 DAG）；
// - 从合法源点（入度 0）做有预算 best-first，**只收走到无合法后继的极长路径**，绝不按 unitig 下标乱起；
// - 候选按「参考外显子覆盖并集 bp 降序 → 路径最低真实 read 支持降序 → 长度降序」排序，
//   去完全相同 + 去被包含片段 + 去近一致变体（长度差 <4% 且对齐一致度 ≥99.5%），保留真正的独立剪接异构体。
// ============================================================================

fn union_plus_bp(slices: &[ProjSeg], ref_len: usize) -> usize {
    let mut ivs: Vec<(usize, usize)> = slices
        .iter()
        .filter(|s| s.plus && s.l_hi > s.l_lo)
        .map(|s| (s.l_lo.min(ref_len), s.l_hi.min(ref_len)))
        .filter(|&(a, b)| b > a)
        .collect();
    if ivs.is_empty() {
        return 0;
    }
    ivs.sort_unstable();
    let mut tot = 0usize;
    let mut cs = ivs[0].0;
    let mut ce = ivs[0].1;
    for &(s, e) in &ivs[1..] {
        if s > ce {
            tot += ce - cs;
            cs = s;
            ce = e;
        } else if e > ce {
            ce = e;
        }
    }
    tot + (ce - cs)
}

struct IsoPathState {
    path: Vec<u32>,
    plen: usize, // 真实序列 bp 长度（用于 min_len 过滤）
    wsum: u64,   // 外显子进度权重累计（用于 best-first 优先级）
    min_rd: u32,
    score: f64,
}

impl PartialEq for IsoPathState {
    fn eq(&self, other: &Self) -> bool {
        self.score == other.score && self.path == other.path
    }
}
impl Eq for IsoPathState {}
impl PartialOrd for IsoPathState {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl std::cmp::Ord for IsoPathState {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.score
            .partial_cmp(&other.score)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(self.plen.cmp(&other.plen))
            .then(other.path.cmp(&self.path))
    }
}

/// 净外显子有效碱基分：候选序列在参考外显子轴上实际投影匹配的去重 query 碱基数，减去相邻块间
/// 「query 插入长度显著大于参考轴间距」的非外显子插入长度（未剪接内含子插入的典型特征）。
/// 只用于候选排序选优，绝不修改序列本身任何一个碱基。
fn clean_exon_score(s_len: usize, slices: &[ProjSeg], min_len_for_insert: usize) -> usize {
    let mut qs: Vec<(usize, usize, usize, usize)> = slices
        .iter()
        .filter(|s| s.plus && s.q_hi > s.q_lo && s.l_hi > s.l_lo)
        .map(|s| (s.q_lo, s.q_hi, s.l_lo, s.l_hi))
        .collect();
    if qs.is_empty() {
        return 0;
    }
    qs.sort_unstable_by_key(|x| x.0);
    // merge query-overlapping slices, tracking representative locus interval
    let mut merged: Vec<(usize, usize, usize, usize)> = Vec::with_capacity(qs.len());
    for b in qs {
        if let Some(last) = merged.last_mut() {
            if b.0 <= last.1 + 4 {
                if b.1 > last.1 {
                    last.1 = b.1;
                    last.3 = last.3.max(b.3);
                }
                continue;
            }
        }
        merged.push(b);
    }
    let mut q_bp = 0usize;
    let mut ins_pen = 0usize;
    for (i, &(q0, q1, l0, _l1)) in merged.iter().enumerate() {
        q_bp += q1 - q0;
        if i > 0 {
            let prev = merged[i - 1];
            if q0 > prev.1 {
                let gap_q = q0 - prev.1;
                let gap_l = l0.saturating_sub(prev.3);
                let excess = gap_q.saturating_sub(gap_l);
                if excess > min_len_for_insert {
                    ins_pen += excess;
                }
            }
        }
    }
    let _ = s_len;
    q_bp.saturating_sub(ins_pen)
}


/// 三条前向阅读框中最长无终止密码子连续片段的碱基数（纯样本序列内禀指标，用于微泡簇代表选优）。
/// 只统计前向三框：进入此处的候选已统一为 locus 转录方向。
pub(crate) fn longest_forward_orf_bp(s: &[u8]) -> usize {
    let n = s.len();
    let mut best = 0usize;
    for off in 0..3 {
        let mut run = 0usize;
        let mut i = off;
        while i + 3 <= n {
            let c0 = s[i].to_ascii_uppercase();
            let c1 = s[i + 1].to_ascii_uppercase();
            let c2 = s[i + 2].to_ascii_uppercase();
            let is_stop = (c0 == b'T' && c1 == b'A' && (c2 == b'A' || c2 == b'G'))
                || (c0 == b'T' && c1 == b'G' && c2 == b'A');
            if is_stop {
                if run > best {
                    best = run;
                }
                run = 0;
            } else {
                run += 3;
            }
            i += 3;
        }
        if run > best {
            best = run;
        }
    }
    best
}

/// 带状 Levenshtein（单位代价插入/删除/替换均为 1）在编辑预算 max_d 内是否可达。
/// 先去公共前后缀缩小窗口，行最小值超过预算提前退出；prev/cur 为调用方复用的平铺缓冲，零内层堆分配。
fn levenshtein_leq(a: &[u8], b: &[u8], max_d: usize, prev: &mut Vec<u16>, cur: &mut Vec<u16>) -> bool {
    if a.len().abs_diff(b.len()) > max_d {
        return false;
    }
    let la = a.len();
    let lb = b.len();
    let m = la.min(lb);
    let mut p = 0usize;
    while p < m && a[p] == b[p] {
        p += 1;
    }
    let mut q = 0usize;
    while q < m - p && a[la - 1 - q] == b[lb - 1 - q] {
        q += 1;
    }
    let aa = &a[p..la - q];
    let bb = &b[p..lb - q];
    let l = aa.len();
    let n = bb.len();
    if l.abs_diff(n) > max_d {
        return false;
    }
    if l == 0 || n == 0 {
        return l.max(n) <= max_d;
    }
    let inf = (max_d as u16) + 1;
    prev.clear();
    prev.resize(n + 1, inf);
    cur.clear();
    cur.resize(n + 1, inf);
    for (j, v) in prev.iter_mut().enumerate().take(max_d.min(n) + 1) {
        *v = j as u16;
    }
    for i in 1..=l {
        for v in cur.iter_mut() {
            *v = inf;
        }
        if i <= max_d {
            cur[0] = i as u16;
        }
        let j0 = i.saturating_sub(max_d).max(1);
        let j1 = (i + max_d).min(n);
        if j0 > j1 {
            return false;
        }
        let mut best = inf;
        for j in j0..=j1 {
            let cost: u16 = if aa[i - 1] == bb[j - 1] { 0 } else { 1 };
            let mut v = prev[j - 1] + cost;
            if prev[j] + 1 < v {
                v = prev[j] + 1;
            }
            if cur[j - 1] + 1 < v {
                v = cur[j - 1] + 1;
            }
            cur[j] = v;
            if v < best {
                best = v;
            }
        }
        if best > max_d as u16 {
            return false;
        }
        std::mem::swap(prev, cur);
    }
    prev[n] <= max_d as u16
}

/// 经典 1–2 bp 移码微泡判定（只认样本序列差异本身，不查参考、不看 BUSCO）：
/// - 长度差只接受 1 或 2 bp（纯单/双碱基插入缺失气泡；0 或 >=3 bp 长度差不按微泡合并——保护 NAGNAG 3 bp
///   框内剪接及所有 >=3 bp 的外显子/剪接差异）；
/// - Levenshtein 编辑距离 <=4（容许伴随 1–2 个相邻碱基替换的微泡），几十 bp 以上的真实外显子差异远超预算。
pub(crate) fn is_micro_bubble_pair(a: &[u8], b: &[u8], prev: &mut Vec<u16>, cur: &mut Vec<u16>) -> bool {
    let la = a.len();
    let lb = b.len();
    if la == 0 || lb == 0 {
        return false;
    }
    let dlen = la.abs_diff(lb);
    if dlen == 0 || dlen > 2 {
        return false;
    }
    levenshtein_leq(a, b, 4, prev, cur)
}

// 判断两条长度相近的序列是否只是微差变体（最佳无缺口偏移对齐一致度 >= 0.995 且重叠 >= 92% 较短长度）。
fn is_near_variant(a: &[u8], b: &[u8]) -> bool {
    let la = a.len() as i64;
    let lb = b.len() as i64;
    let lmin = la.min(lb) as usize;
    if lmin == 0 || (lmin as f64) < 0.96 * (la.max(lb) as f64) {
        return false;
    }
    let pk = 25usize.min(lmin);
    // 用几条均匀探针找候选偏移
    let mut offsets: Vec<i64> = Vec::new();
    for frac in [0usize, 1, 2, 3, 4] {
        let p0 = (b.len() - pk) * frac / 4;
        let probe = &b[p0..p0 + pk];
        for apos in a.windows(pk).enumerate().filter(|(_, w)| *w == probe).map(|(i, _)| i) {
            offsets.push(apos as i64 - p0 as i64);
        }
    }
    offsets.sort_unstable();
    offsets.dedup();
    for off in offsets {
        let lo = (0i64).max(-off) as usize;
        let hi = (la.min(lb - off)).max(0) as usize;
        if hi <= lo || ((hi - lo) as f64) < 0.92 * lmin as f64 {
            continue;
        }
        let mut mism = 0usize;
        for j in lo..hi {
            if a[j] != b[(j as i64 + off) as usize] {
                mism += 1;
            }
        }
        let max_mm = (0.005 * (hi - lo) as f64).max(2.0) as usize;
        if mism <= max_mm {
            return true;
        }
    }
    false
}

fn assemble_locus_isoforms_v2(
    locus_seq: &[u8],
    reads: &SeqList,
    clean_all: &[&[u8]],
    p: &LocusGraphParams,
    scratch: &mut LocusScratch,
) -> LocusAssemblyOut {
    scratch.clear();
    let k = p.k.min(31);
    let k1 = k - 1;
    let mut out = SeqList::new();
    if clean_all.is_empty() {
        return LocusAssemblyOut { seqs: out };
    }

    // 1. 原始 read k-mer 真实计数（仅作 unitig 支持度，不直接作为节点来源）
    let mut rcounts: FxHashMap<u64, u32> = FxHashMap::default();
    for i in 0..reads.len() {
        roll_count_seq(reads.get(i), k, &mut rcounts, None);
    }
    for &cs in clean_all {
        roll_count_seq(cs, k, &mut scratch.counts, Some(&mut scratch.contig_keys));
    }
    if scratch.counts.is_empty() {
        return LocusAssemblyOut { seqs: out };
    }
    for (&key, &cnt) in &scratch.counts {
        if cnt < p.min_cov && !scratch.contig_keys.contains(&key) {
            continue;
        }
        let supp = rcounts.get(&key).copied().unwrap_or(p.min_cov).max(1);
        scratch.nodes.push((key, supp));
        scratch.nodes.push((revcomp_val_u64(key, k), supp));
    }
    scratch.nodes.sort_unstable_by_key(|x| x.0);
    scratch.nodes.dedup_by_key(|x| x.0);
    build_unitigs(scratch, k);
    if scratch.raw_u.is_empty() {
        return LocusAssemblyOut { seqs: out };
    }

    // 2. unitig 方向对齐到 locus 轴并精确去重
    let ref_map = locus_self_exact_map(locus_seq, p.map_k);
    let mut oriented: Vec<Vec<u8>> = Vec::with_capacity(scratch.raw_u.len());
    for ui in 0..scratch.raw_u.len() {
        let s = scratch.raw_u.get(ui);
        if s.len() < k {
            continue;
        }
        let sf = project_to_ref_map(&ref_map, locus_seq.len(), s, p.map_k);
        let fb: usize = sf.iter().filter(|x| x.plus).map(|x| x.q_hi - x.q_lo).sum();
        let s_rc = revcomp(s);
        let sr = project_to_ref_map(&ref_map, locus_seq.len(), &s_rc, p.map_k);
        let rb: usize = sr.iter().filter(|x| x.plus).map(|x| x.q_hi - x.q_lo).sum();
        if rb > fb {
            oriented.push(s_rc);
        } else {
            oriented.push(s.to_vec());
        }
    }
    oriented.sort();
    oriented.dedup();
    if oriented.is_empty() {
        return LocusAssemblyOut { seqs: out };
    }

    // 3. 组织到局部平铺缓冲：序列、真实 read 中位深度、参考区间投影（10%-90% 分位抗离群锚点）
    let nu = oriented.len();
    let mut u_data: Vec<u8> = Vec::new();
    let mut u_spans: Vec<(usize, usize)> = Vec::with_capacity(nu);
    let mut u_rdepth: Vec<u32> = Vec::with_capacity(nu);
    let mut u_proj: Vec<Option<(i64, i64)>> = Vec::with_capacity(nu);
    let mut u_refbp: Vec<u64> = Vec::with_capacity(nu);
    for s in &oriented {
        let st = u_data.len();
        u_data.extend_from_slice(s);
        u_spans.push((st, s.len()));

        // read 中位深度（步长 4 采样 k-mer 计数，真实表达支持度）
        let mut rvals: Vec<u32> = Vec::with_capacity(s.len() / 4 + 1);
        let mut idx = 0usize;
        for_each_canon_u64(s, k, |_, canon, _| {
            if idx & 3 == 0 {
                rvals.push(rcounts.get(&canon).copied().unwrap_or(0));
            }
            idx += 1;
        });
        let rdepth = if rvals.is_empty() {
            p.min_cov.max(1)
        } else {
            rvals.sort_unstable();
            rvals[rvals.len() / 2].max(1)
        };
        u_rdepth.push(rdepth);

        // 参考区间投影：直接用 query 首段/末段 plus 投影切片的参考起止位置。
        // 对跨 junction 的桥接 unitig（前半在 E1、后半在 E3），末端必须取末段在 E3 的 l_hi，不能用 lo+unitig_len！
        let mut own_slices: Vec<ProjSeg> = project_to_ref_map(&ref_map, locus_seq.len(), s, p.map_k)
            .into_iter()
            .filter(|x| x.plus && x.q_hi > x.q_lo)
            .collect();
        own_slices.sort_by_key(|x| x.q_lo);
        if let Some((lo, hi)) = extrapolate_u_proj(s.len(), &own_slices, locus_seq.len()) {
            u_proj.push(Some((lo, hi)));
            u_refbp.push(union_plus_bp(&own_slices, locus_seq.len()) as u64);
        } else {
            u_proj.push(None);
            u_refbp.push(0);
        }
    }

    // 4. 单调位置约束邻接（精确 k-1 重叠 + 参考位置贴尾前进）
    let edge_ok = |u: usize, v: usize| -> bool {
        match (u_proj[u], u_proj[v]) {
            (Some((_, uh)), Some((vl, vh))) => {
                // u 区间 [ul, uh] 宽度等于 unitig 长度，相邻 unitig 在参考轴上的真实关系为 v 起点 = uh - (k-1)。
                // 允许 k-1 重叠附近的小容差（±6~12bp 兼容 indel），末端严格向前推进。
                vh > uh && vl >= uh - (k as i64) - 6 && vl <= uh + 12
            }
            _ => true,
        }
    };

    let mut pref: Vec<(u64, u32)> = Vec::with_capacity(nu);
    for (u, &(s, l)) in u_spans.iter().enumerate() {
        let seq = &u_data[s..s + l];
        pref.push((encode_fwd(&seq[..k1]).unwrap_or(0), u as u32));
    }
    pref.sort_unstable_by_key(|x| x.0);

    let mut adj_off: Vec<usize> = Vec::with_capacity(nu + 1);
    let mut adj_items: Vec<u32> = Vec::new();
    let mut in_deg: Vec<usize> = vec![0; nu];
    adj_off.push(0);
    for (u, &(s, l)) in u_spans.iter().enumerate() {
        let seq = &u_data[s..s + l];
        let sk = encode_fwd(&seq[l - k1..]).unwrap_or(0);
        let lo = pref.partition_point(|x| x.0 < sk);
        let hi = pref.partition_point(|x| x.0 <= sk);
        for &(_, vu) in &pref[lo..hi] {
            let v = vu as usize;
            if v == u {
                continue;
            }
            if edge_ok(u, v) {
                adj_items.push(v as u32);
                in_deg[v] += 1;
            }
        }
        adj_off.push(adj_items.len());
    }

    // 真实 unitig 序列长度（拼接重叠与 min_len 判断必须用它，不能减 k-1 时溢出）
    let ulens: Vec<u64> = (0..nu).map(|u| u_spans[u].1 as u64).collect();
    // 外显子进度权重：参考外显子覆盖 bp（未锚定片段只给 20% 权重，防止钻进未剪接内含子靠 raw bp 虚增进度）
    let wprog: Vec<u64> = (0..nu)
        .map(|u| u_refbp[u].max((u_spans[u].1 as u64) / 5).max(1))
        .collect();
    let mut best_w = vec![0u64; nu];
    let mut state = vec![0u8; nu];
    fn comp_w(
        u: usize,
        adj_off: &[usize],
        adj_items: &[u32],
        ulens: &[u64],
        best_w: &mut [u64],
        state: &mut [u8],
    ) -> u64 {
        if state[u] == 2 {
            return best_w[u];
        }
        if state[u] == 1 {
            return 0;
        }
        state[u] = 1;
        let mut mx = 0u64;
        for ei in adj_off[u]..adj_off[u + 1] {
            let v = adj_items[ei] as usize;
            let w = comp_w(v, adj_off, adj_items, ulens, best_w, state);
            if w > mx {
                mx = w;
            }
        }
        state[u] = 2;
        best_w[u] = ulens[u] + mx;
        best_w[u]
    }
    for u in 0..nu {
        comp_w(u, &adj_off, &adj_items, &wprog, &mut best_w, &mut state);
    }

    // 5. 从静态真源点（in_deg==0，按下游可达长度 best_w 挑前 24 个）做 best-first：
    //    图与边全程不扣流、静态共享，收集预算内所有到达无合法后继终点的极长路径。
    let mut heap: std::collections::BinaryHeap<IsoPathState> = std::collections::BinaryHeap::new();
    let mut starts: Vec<usize> = (0..nu).filter(|&u| in_deg[u] == 0).collect();
    starts.sort_by_key(|&u| (std::cmp::Reverse(best_w[u]), std::cmp::Reverse(u_rdepth[u]), u));
    starts.truncate(24);
    if starts.is_empty() {
        let mut order_s: Vec<usize> = (0..nu).collect();
        order_s.sort_by_key(|&u| (std::cmp::Reverse(best_w[u]), std::cmp::Reverse(u_rdepth[u]), u));
        starts.extend(order_s.into_iter().take(8));
    }

    for &u in &starts {
        let ul = ulens[u] as usize;
        let wu = wprog[u];
        let rd = u_rdepth[u];
        heap.push(IsoPathState {
            path: vec![u as u32],
            plen: ul,
            wsum: wu,
            min_rd: rd,
            score: wu as f64 + 30.0 * (rd as f64).ln(),
        });
    }

    let max_pops = 3000usize;
    let max_heap = 12000usize;
    let mut pops = 0usize;
    let mut term_paths: Vec<Vec<u32>> = Vec::new();

    while let Some(st) = heap.pop() {
        pops += 1;
        if pops > max_pops {
            break;
        }
        let u = *st.path.last().unwrap() as usize;
        let mut nxt_n = 0usize;
        for &vu in &adj_items[adj_off[u]..adj_off[u + 1]] {
            let v = vu as usize;
            if st.path.contains(&(v as u32)) {
                continue;
            }
            nxt_n += 1;
            if heap.len() >= max_heap {
                continue;
            }
            let mut np = st.path.clone();
            np.push(v as u32);
            let nplen = st.plen + (ulens[v] as usize) - k1;
            let nwsum = st.wsum + wprog[v];
            let nrd = st.min_rd.min(u_rdepth[v]);
            heap.push(IsoPathState {
                path: np,
                plen: nplen,
                wsum: nwsum,
                min_rd: nrd,
                score: nwsum as f64 + 30.0 * (nrd as f64).ln(),
            });
        }
        if nxt_n == 0 && st.plen >= p.min_len {
            term_paths.push(st.path);
        }
    }
    // 若预算耗尽堆中仍残留长路径，把最长的前 64 条也补充为候选，避免漏掉深分支
    if pops > max_pops && !heap.is_empty() {
        let mut rest: Vec<IsoPathState> = heap.into_vec();
        rest.sort_by(|a, b| b.plen.cmp(&a.plen).then(a.score.partial_cmp(&b.score).unwrap_or(std::cmp::Ordering::Equal)));
        for st in rest.into_iter().take(64) {
            term_paths.push(st.path);
        }
    }

    let mut cand_seqs: Vec<Vec<u8>> = Vec::new();
    let mut cand_exscore: Vec<usize> = Vec::new();
    let mut cand_minrd: Vec<u32> = Vec::new();
    let mut seen_fp: FxHashSet<u64> = FxHashSet::default();

    let add_cand = |path: &[u32], cand_seqs: &mut Vec<Vec<u8>>, cand_exscore: &mut Vec<usize>, cand_minrd: &mut Vec<u32>, seen_fp: &mut FxHashSet<u64>| {
        let mut s: Vec<u8> = Vec::new();
        let mut mrd = u32::MAX;
        for &uid in path {
            let u = uid as usize;
            let (o, l) = u_spans[u];
            let us = &u_data[o..o + l];
            if s.is_empty() {
                s.extend_from_slice(us);
            } else {
                s.extend_from_slice(&us[k1..]);
            }
            if u_rdepth[u] < mrd {
                mrd = u_rdepth[u];
            }
        }
        if s.len() < p.min_len {
            return;
        }
        let mut h: u64 = 0xcbf29ce484222325;
        for &x in &s {
            h ^= u64::from(x);
            h = h.wrapping_mul(0x100000001b3);
        }
        if !seen_fp.insert(h) {
            return;
        }
        let slices = project_to_ref_map(&ref_map, locus_seq.len(), &s, p.map_k);
        let exscore = clean_exon_score(s.len(), &slices, 60);
        cand_seqs.push(s);
        cand_exscore.push(exscore);
        cand_minrd.push(if mrd == u32::MAX { 1 } else { mrd });
    };

    for tp in &term_paths {
        add_cand(tp, &mut cand_seqs, &mut cand_exscore, &mut cand_minrd, &mut seen_fp);
    }
    // 直接加入干净的输入 contig 序列本身（IRKE 干净 contig + 定位 contig 片段）：
    // 避免把本来干净的完整样本 contig 拆成 k-mer 后在微分支里重组变形。
    for &cs_raw in clean_all {
        if cs_raw.len() < p.min_len {
            continue;
        }
        // IRKE 干净 contig 可能处于反向互补链向，先按参考外显子轴定向再入候选
        let sf = project_to_ref_map(&ref_map, locus_seq.len(), cs_raw, p.map_k);
        let plus_bp: usize = sf.iter().filter(|x| x.plus).map(|x| x.q_hi - x.q_lo).sum();
        let minus_bp: usize = sf.iter().filter(|x| !x.plus).map(|x| x.q_hi - x.q_lo).sum();
        let cs_owned: Vec<u8>;
        let cs: &[u8] = if minus_bp > plus_bp {
            cs_owned = revcomp(cs_raw);
            &cs_owned
        } else {
            cs_raw
        };
        let mut h: u64 = 0xcbf29ce484222325;
        for &x in cs {
            h ^= u64::from(x);
            h = h.wrapping_mul(0x100000001b3);
        }
        if !seen_fp.insert(h) {
            continue;
        }
        let slices = project_to_ref_map(&ref_map, locus_seq.len(), cs, p.map_k);
        let exscore = clean_exon_score(cs.len(), &slices, 60);
        let mut rvals: Vec<u32> = Vec::new();
        let mut idx = 0usize;
        for_each_canon_u64(cs, k, |_, canon, _| {
            if idx & 3 == 0 {
                rvals.push(rcounts.get(&canon).copied().unwrap_or(0));
            }
            idx += 1;
        });
        rvals.sort_unstable();
        let mrd = if rvals.is_empty() { p.min_cov.max(1) } else { rvals[rvals.len() / 2].max(1) };
        cand_seqs.push(cs.to_vec());
        cand_exscore.push(exscore);
        cand_minrd.push(mrd);
    }

    let mut order: Vec<usize> = (0..cand_seqs.len()).collect();
    order.sort_by(|&a, &b| {
        cand_exscore[b]
            .cmp(&cand_exscore[a])
            .then(cand_seqs[b].len().cmp(&cand_seqs[a].len()))
            .then(cand_minrd[b].cmp(&cand_minrd[a]))
            .then(cand_seqs[a].cmp(&cand_seqs[b]))
    });

    // 在 max_isoforms 截断前合并移码微泡近重复：簇内代表取连续阅读框更长者（原位替换），
    // 避免 1 bp 插入/缺失气泡占满名额；非气泡候选仍按原净外显子有效分顺序入位。
    let cand_orf: Vec<usize> = cand_seqs.iter().map(|s| longest_forward_orf_bp(s)).collect();
    let mut kept_idx: Vec<usize> = Vec::new();
    for &ci in &order {
        let s = cand_seqs[ci].as_slice();
        let mut bubble_slot: Option<usize> = None;
        let mut plain_dup = false;
        for (slot, &kj) in kept_idx.iter().enumerate() {
            let ks = cand_seqs[kj].as_slice();
            if contains_subslice(ks, s) || is_near_variant(ks, s) {
                plain_dup = true;
                break;
            }
            if is_micro_bubble_pair(ks, s, &mut scratch.ed_prev, &mut scratch.ed_cur) {
                bubble_slot = Some(slot);
                break;
            }
        }
        if plain_dup {
            continue;
        }
        if let Some(slot) = bubble_slot {
            if cand_orf[ci] > cand_orf[kept_idx[slot]] {
                kept_idx[slot] = ci;
            }
            continue;
        }
        if kept_idx.len() < p.max_isoforms {
            kept_idx.push(ci);
            if kept_idx.len() >= p.max_isoforms {
                break;
            }
        }
    }
    let mut kept: Vec<Vec<u8>> = kept_idx.into_iter().map(|i| cand_seqs[i].clone()).collect();

    if kept.is_empty() {
        // 兜底：取长度达标的独立 unitig（按长度降序，去包含）
        let mut uidx: Vec<usize> = (0..nu).collect();
        uidx.sort_by_key(|&u| (std::cmp::Reverse(u_spans[u].1), u));
        for u in uidx {
            let (o, l) = u_spans[u];
            if l < p.min_len {
                continue;
            }
            let s = &u_data[o..o + l];
            if kept.iter().any(|ks| contains_subslice(ks, s)) {
                continue;
            }
            kept.push(s.to_vec());
            if kept.len() >= p.max_isoforms.min(3) {
                break;
            }
        }
    }

    for s in &kept {
        out.push(s);
    }
    LocusAssemblyOut { seqs: out }
}

pub struct LocusCoverage {
    pub ref_exonic_len: usize,
    pub covered_bp: usize,
    pub identity: f64,
}

/// 统计该基因一组输出转录本在参考 exonic 序列上的并集覆盖与碱基一致性（不改写任何转录本序列）。
pub fn coverage_on_locus(locus_seq: &[u8], transcripts: &[&[u8]], map_k: usize) -> LocusCoverage {
    let len = locus_seq.len();
    if len == 0 {
        return LocusCoverage {
            ref_exonic_len: 0,
            covered_bp: 0,
            identity: 0.0,
        };
    }
    let ref_map = locus_self_exact_map(locus_seq, map_k);
    let mut covered_bits = vec![0u64; len.div_ceil(64)];
    let mut ident_num = 0u64;
    let mut ident_den = 0u64;

    for tx in transcripts {
        let slices = project_to_ref_map(&ref_map, len, tx, map_k);
        for sl in &slices {
            // 覆盖位图只标记 locus 区间（不论方向区间都是位置集合）
            for p in sl.l_lo..sl.l_hi {
                covered_bits[p >> 6] |= 1u64 << (p & 63);
            }
            // identity：对 plus 片段逐碱基比对（查询碱基按对应方向取）
            if sl.plus {
                let span = (sl.q_hi - sl.q_lo).min(sl.l_hi - sl.l_lo);
                for j in 0..span {
                    let qb = tx[sl.q_lo + j];
                    let rb = locus_seq[sl.l_lo + j];
                    if rb.is_ascii_alphabetic() && qb.is_ascii_alphabetic() {
                        ident_den += 1;
                        if qb.eq_ignore_ascii_case(&rb) {
                            ident_num += 1;
                        }
                    }
                }
            } else {
                // minus 片段：query 前向 x 对应 locus 坐标 l_hi-1 - (x - q_lo)
                let span = (sl.q_hi - sl.q_lo).min(sl.l_hi - sl.l_lo);
                for j in 0..span {
                    let qb = super::kmer2::comp_base(tx[sl.q_lo + j]);
                    let rb = locus_seq[sl.l_hi - 1 - j];
                    if rb.is_ascii_alphabetic() && qb.is_ascii_alphabetic() {
                        ident_den += 1;
                        if qb.eq_ignore_ascii_case(&rb) {
                            ident_num += 1;
                        }
                    }
                }
            }
        }
    }

    let mut covered_bp = 0usize;
    for w in covered_bits {
        covered_bp += w.count_ones() as usize;
    }
    covered_bp = covered_bp.min(len);
    let identity = if ident_den > 0 { ident_num as f64 / ident_den as f64 } else { 0.0 };
    LocusCoverage {
        ref_exonic_len: len,
        covered_bp,
        identity,
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn levenshtein_leq_matches_exact_dp_randomized() {
        fn exact(a: &[u8], b: &[u8]) -> usize {
            let mut prev: Vec<usize> = (0..=b.len()).collect();
            let mut cur = vec![0usize; b.len() + 1];
            for i in 1..=a.len() {
                cur[0] = i;
                for j in 1..=b.len() {
                    let c = if a[i - 1] == b[j - 1] { 0 } else { 1 };
                    cur[j] = (prev[j - 1] + c).min(prev[j] + 1).min(cur[j - 1] + 1);
                }
                std::mem::swap(&mut prev, &mut cur);
            }
            prev[b.len()]
        }
        let mut state: u64 = 0x9E3779B97F4A7C15;
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let mut pv = Vec::new();
        let mut cv = Vec::new();
        for _ in 0..300 {
            let la = 15 + (next() % 70) as usize;
            let mut a: Vec<u8> = (0..la).map(|_| b"ACGT"[(next() % 4) as usize]).collect();
            let mut b = a.clone();
            let nmut = (next() % 9) as usize;
            for _ in 0..nmut {
                let pos = (next() as usize) % (b.len() + 1);
                match next() % 3 {
                    0 => b.insert(pos, b"ACGT"[(next() % 4) as usize]),
                    1 if pos < b.len() => { b.remove(pos); },
                    _ if pos < b.len() => { b[pos] = b"ACGT"[(next() % 4) as usize]; },
                    _ => {}
                }
            }
            let d = exact(&a, &b);
            for md in 0..=7usize {
                assert_eq!(levenshtein_leq(&a, &b, md, &mut pv, &mut cv), d <= md, "len {} vs {} exact d={} md={}", a.len(), b.len(), d, md);
            }
            a.clear();
        }
    }

    #[test]
    fn micro_bubble_pair_protects_nagnag_and_exon_insertion() {
        let base: Vec<u8> = (0..600).map(|i| b"ACGT"[((i * 7 + i / 11) % 4) as usize]).collect();
        let mut one_ins = base[..250].to_vec();
        one_ins.push(b'G');
        one_ins.extend_from_slice(&base[250..]);
        let mut three_ins = base[..250].to_vec();
        three_ins.extend_from_slice(b"GTA");
        three_ins.extend_from_slice(&base[250..]);
        let mut exon_ins = base[..250].to_vec();
        for i in 0..60 { exon_ins.push(b"ACGT"[(i % 4) as usize]); }
        exon_ins.extend_from_slice(&base[250..]);

        let mut pv = Vec::new();
        let mut cv = Vec::new();
        let mut two_ins = base[..250].to_vec();
        two_ins.extend_from_slice(b"AC");
        two_ins.extend_from_slice(&base[250..]);
        let mut four_ins = base[..250].to_vec();
        four_ins.extend_from_slice(b"ACGT");
        four_ins.extend_from_slice(&base[250..]);
        assert!(is_micro_bubble_pair(&base, &one_ins, &mut pv, &mut cv), "1bp indel bubble must merge");
        assert!(is_micro_bubble_pair(&base, &two_ins, &mut pv, &mut cv), "2bp indel bubble must merge");
        assert!(!is_micro_bubble_pair(&base, &four_ins, &mut pv, &mut cv), "4bp insertion must NOT merge");
        assert!(!is_micro_bubble_pair(&base, &three_ins, &mut pv, &mut cv), "3bp NAGNAG indel must NOT merge");
        assert!(!is_micro_bubble_pair(&base, &exon_ins, &mut pv, &mut cv), "60bp exon insertion must NOT merge");
    }

    #[test]
    fn longest_forward_orf_bp_counts_max_stop_free_codon_span() {
        // 期望值已用独立 Python 三框脚本核对
        assert_eq!(longest_forward_orf_bp(b"ATGAAAGCCTGA"), 9);
        assert_eq!(longest_forward_orf_bp(b"ATGTAATAATGA"), 9);
        assert_eq!(longest_forward_orf_bp(b""), 0);
        assert_eq!(longest_forward_orf_bp(b"AT"), 0);
    }

    #[test]
    fn extrapolate_u_proj_recovers_divergent_tails() {
        // 构造 600bp 参考，query 前 260bp 与参考一致、末 40bp 全突变（模拟跨物种分歧末端）
        let mut rseq = Vec::with_capacity(600);
        for i in 0..600 {
            rseq.push(b"ACGT"[(i * 7 + i / 13) % 4]);
        }
        // 打散周期确保无重复 21-mer 歧义：用确定性伪随机序列
        let mut x: u64 = 123456789;
        for b in rseq.iter_mut() {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            *b = b"ACGT"[(x % 4) as usize];
        }
        let mut q = rseq[..300].to_vec();
        for i in 260..300 {
            q[i] = match q[i] {
                b'A' => b'C',
                _ => b'A',
            };
        }
        let rmap = locus_self_exact_map(&rseq, 21);
        let mut slices: Vec<ProjSeg> = project_to_ref_map(&rmap, rseq.len(), &q, 21)
            .into_iter()
            .filter(|x| x.plus)
            .collect();
        slices.sort_by_key(|x| x.q_lo);
        assert!(!slices.is_empty());
        let (_, raw_hi) = (slices[0].l_lo as i64, slices.last().unwrap().l_hi as i64);
        let (lo, hi) = extrapolate_u_proj(q.len(), &slices, rseq.len()).unwrap();
        assert!(lo <= 2, "lo={lo} 应接近 0");
        assert!(hi >= 296 && hi <= 300, "外推 hi={hi} 应接近真实末端 300（未外推 raw_hi={raw_hi}）");
    }

    #[test]
    fn extrapolate_u_proj_bridge_junction_safe() {
        // 桥接 unitig：query[0..50] 对应 ref[150..200]（E1 尾），query[50..100] 对应 ref[1000..1050]（E2 头）
        let mut slices = vec![
            ProjSeg { q_lo: 0, q_hi: 50, l_lo: 150, l_hi: 200, plus: true },
            ProjSeg { q_lo: 50, q_hi: 100, l_lo: 1000, l_hi: 1050, plus: true },
        ];
        slices.sort_by_key(|x| x.q_lo);
        let (lo, hi) = extrapolate_u_proj(100, &slices, 1200).unwrap();
        assert_eq!((lo, hi), (150, 1050));
        // 手工留未锚定头尾：query[0..100] 实际对应 E1[140..150]+... 简化：首切片 q_lo=10、末切片 q_hi=90
        let s2 = vec![
            ProjSeg { q_lo: 10, q_hi: 50, l_lo: 160, l_hi: 200, plus: true },
            ProjSeg { q_lo: 50, q_hi: 90, l_lo: 1000, l_hi: 1040, plus: true },
        ];
        let (lo2, hi2) = extrapolate_u_proj(100, &s2, 1200).unwrap();
        assert_eq!((lo2, hi2), (150, 1050));
    }

    use super::*;

    fn rand_dna(len: usize, mut st: u64) -> Vec<u8> {
        let mut v = Vec::with_capacity(len);
        for _ in 0..len {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            v.push(b"ACGT"[(st >> 40) as usize % 4]);
        }
        v
    }

    fn sim_reads_from_templates(templates: &[&[u8]], n_reads: usize, rlen: usize) -> SeqList {
        let mut out = SeqList::new();
        let mut st = 99u64;
        for i in 0..n_reads {
            st = st.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let (t, s) = if i < templates.len() * 2 {
                let tt = templates[i / 2];
                let ms = tt.len().saturating_sub(rlen);
                (tt, if i % 2 == 0 { 0 } else { ms })
            } else {
                let tt = templates[(st as usize) % templates.len()];
                let ms = tt.len().saturating_sub(rlen);
                let s = if ms == 0 { 0 } else { (st >> 32) as usize % (ms + 1) };
                (tt, s)
            };
            out.push(&t[s..(s + rlen).min(t.len())]);
        }
        out
    }

    #[test]
    fn v2_linear_template_no_fragment_flood() {
        let tpl = rand_dna(1200, 777);
        let reads = sim_reads_from_templates(&[&tpl], 600, 100);
        let clean = vec![tpl.as_slice()];
        let mut sc = LocusScratch::new();
        let p = LocusGraphParams { k: 25, min_cov: 2, min_len: 200, max_isoforms: 10, map_k: 21 };
        let locus_len = tpl.len();
        let out = assemble_locus(&tpl, &reads, &clean, &p, &mut sc);
        let n = out.seqs.len();
        assert!(n >= 1, "应有输出");
        assert!(out.seqs.get(0).len() >= locus_len * 8 / 10, "top1 应接近全长，实际 {} vs {}", out.seqs.get(0).len(), locus_len);
        // 不应把一堆短内部片段塞满 10 个名额：输出条数应远小于 10 或每条都很长/有独立结构
        let short_cnt = (0..out.seqs.len()).filter(|&i| out.seqs.get(i).len() < locus_len / 2).count();
        assert_eq!(short_cnt, 0, "线性单模板不应混入短内部碎片: {:?}", (0..out.seqs.len()).map(|i| out.seqs.get(i).len()).collect::<Vec<_>>());
        let _ = &clean;
        let _ = n;
    }

    #[test]
    fn exon_skipping_two_isoforms_recovered() {
        let ex_a = rand_dna(320, 11);
        let ex_b = rand_dna(250, 22); // cassette exon
        let ex_c = rand_dna(320, 33);
        let mut exonic = Vec::new();
        exonic.extend_from_slice(&ex_a);
        exonic.extend_from_slice(&ex_b);
        exonic.extend_from_slice(&ex_c);
        let iso_full: Vec<u8> = exonic.clone();
        let mut iso_skip = ex_a.clone();
        iso_skip.extend_from_slice(&ex_c);

        let reads = sim_reads_from_templates(&[&iso_full, &iso_skip], 4000, 150);
        let p = LocusGraphParams { k: 31, min_cov: 2, min_len: 200, max_isoforms: 10, map_k: 21 };
        let mut sc = LocusScratch::new();
        let r = assemble_locus(&exonic, &reads, &[], &p, &mut sc);
        eprintln!("isoforms out: {}", r.seqs.len());
        assert!(r.seqs.len() >= 2, "应至少产出 full 和 exon-skip 两条 isoform");
        assert!(r.seqs.spans.iter().enumerate().any(|(i, _)| r.seqs.get(i) == iso_full.as_slice()),
            "应找回完整的 iso_full 序列");
        assert!(r.seqs.spans.iter().enumerate().any(|(i, _)| r.seqs.get(i) == iso_skip.as_slice()),
            "应找回 exon-skipping 的 iso_skip 序列");

        // coverage：参考 exonic 被 full 完全覆盖 → full 且 identity=1.0
        let tx_refs: Vec<&[u8]> = (0..r.seqs.len()).map(|i| r.seqs.get(i)).collect();
        let cov = coverage_on_locus(&exonic, &tx_refs, 21);
        assert!(cov.covered_bp * 10 >= cov.ref_exonic_len * 9, "covered_bp={} len={}", cov.covered_bp, cov.ref_exonic_len);
        assert!(cov.identity > 0.99, "identity={}", cov.identity);
    }

    #[test]
    fn sample_snp_preserved_not_reference_base() {
        let ref_s = rand_dna(900, 777);
        let mut sample_s = ref_s.clone();
        for pos in (40..860).step_by(37) {
            sample_s[pos] = match ref_s[pos] {
                b'A' => b'G',
                b'G' => b'A',
                b'C' => b'T',
                _ => b'C',
            };
        }
        assert_ne!(ref_s, sample_s);
        let reads = sim_reads_from_templates(&[&sample_s], 2000, 150);
        // 给一段 contig 片段保底但 contig 里故意混入参考碱基？不给 contig，纯 reads 测 sample 碱基来源
        let p = LocusGraphParams { k: 31, min_cov: 2, min_len: 200, max_isoforms: 5, map_k: 21 };
        let mut sc = LocusScratch::new();
        let r = assemble_locus(&ref_s, &reads, &[], &p, &mut sc);
        // 边缘 1bp 的 k-mer 深度为 1 可能被 min_cov=2 正常剪掉，允许末端少量 bp 差异；
        // 检验主体序列以 >=99.5% 一致度等于样本序列（含样本 SNP），且不等于参考序列。
        let best = r.seqs.spans.iter().enumerate().map(|(i, _)| {
            let s = r.seqs.get(i);
            let mut best_m = 0usize;
            for st in 0..sample_s.len() {
                let span = s.len().min(sample_s.len() - st);
                if span == 0 { continue; }
                let m = (0..span).filter(|&j| s[j] == sample_s[st + j]).count();
                if m > best_m { best_m = m; }
            }
            (best_m, s.len())
        }).max();
        let (bm, blen) = best.expect("应有非空候选序列");
        assert!(blen >= 850 && bm * 1000 >= blen * 995, "最佳样本匹配 ({blen}bp 中 {bm} 碱基一致) 未达标");
        assert!(!r.seqs.spans.iter().enumerate().any(|(i, _)| r.seqs.get(i) == ref_s.as_slice()));
        // 样本序列投回参考计算 identity 应略低于 1（反映 SNP）但覆盖为 full
        let cov = coverage_on_locus(&ref_s, &[&sample_s], 21);
        assert!(cov.covered_bp * 10 >= cov.ref_exonic_len * 9);
        assert!(cov.identity < 1.0 && cov.identity > 0.8);
    }

    #[test]
    fn partial_and_missing_status() {
        let r = rand_dna(600, 42);
        let cov_miss = coverage_on_locus(&r, &[], 21);
        assert_eq!(cov_miss.covered_bp, 0);
        let cov_part = coverage_on_locus(&r, &[&r[50..320]], 21);
        assert!(cov_part.covered_bp > 0 && cov_part.covered_bp < r.len());
    }

    #[test]
    fn g1_like_contigs_plus_erroneous_reads_two_isoforms() {
        let ex_a = rand_dna(340, 101);
        let ex_b = rand_dna(240, 202);
        let ex_c = rand_dna(340, 303);
        let mut exonic = Vec::new();
        exonic.extend_from_slice(&ex_a);
        exonic.extend_from_slice(&ex_b);
        exonic.extend_from_slice(&ex_c);
        let mut sample_full = exonic.clone();
        for p in [100usize, 290, 610, 880] {
            sample_full[p] = match sample_full[p] { b'A' => b'G', b'G' => b'A', _ => b'A' };
        }
        let mut sample_skip = ex_a.clone();
        sample_skip.extend_from_slice(&ex_c);

        // 模拟 0.3% 错误的 PE reads（两条 isoform 混合）
        let mut rng_state = 777u64;
        let mut next_u = || { rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17; rng_state };
        let mut reads = SeqList::new();
        for i in 0..24000usize {
            let t: &[u8] = if i % 10 < 5 { &sample_full } else { &sample_skip };
            let maxs = t.len() - 160;
            let s = (next_u() as usize) % (maxs + 1);
            let mut r1: Vec<u8> = t[s..s + 100].to_vec();
            let mut r2: Vec<u8> = super::super::kmer2::revcomp(&t[s + 60..s + 160]);
            for r in [&mut r1, &mut r2] {
                for b in r.iter_mut() {
                    if next_u() % 1000 < 3 {
                        *b = b"ACGT"[(next_u() % 4) as usize];
                    }
                }
            }
            reads.push(&r1);
            reads.push(&r2);
        }
        let c1 = &sample_full[..];
        let c2 = &sample_skip[..];
        let csegs = vec![c1, c2];
        let p = LocusGraphParams { k: 31, min_cov: 2, min_len: 200, max_isoforms: 10, map_k: 21 };
        let mut sc = LocusScratch::new();
        let r = assemble_locus(&exonic, &reads, &csegs, &p, &mut sc);
        let best_full = (0..r.seqs.len()).map(|i| match_seq_ratio(r.seqs.get(i), &sample_full)).fold(0.0f64, f64::max);
        let best_skip = (0..r.seqs.len()).map(|i| match_seq_ratio(r.seqs.get(i), &sample_skip)).fold(0.0f64, f64::max);
        eprintln!("test g1-like: n_out={} best_full={best_full} best_skip={best_skip} lens={:?}", r.seqs.len(), (0..r.seqs.len()).map(|i| r.seqs.get(i).len()).collect::<Vec<_>>());
        assert!(best_full > 0.97, "full isoform 应找回: {best_full}");
        assert!(best_skip > 0.97, "skip isoform 应找回: {best_skip}");
    }

    fn match_seq_ratio(s: &[u8], target: &[u8]) -> f64 {
        // 允许端部差异：把 s 与 target 按 25-mer 种子找偏移后统计覆盖率 × 一致度
        let pk = 25usize.min(s.len()).min(target.len());
        let mut best = 0.0f64;
        if s.len() < pk || target.len() < pk { return 0.0; }
        let probe = &s[s.len() / 3..s.len() / 3 + pk];
        for i in 0..=target.len() - pk {
            if &target[i..i + pk] != probe { continue; }
            let off = i as i64 - (s.len() / 3) as i64;
            let lo = (-off).max(0) as usize;
            let hi = (target.len() as i64 - off).min(s.len() as i64).max(0) as usize;
            if hi <= lo { continue; }
            let m = (lo..hi).filter(|&j| s[j] == target[(j as i64 + off) as usize]).count();
            let f = m as f64 / (s.len().max(target.len()) as f64);
            if f > best { best = f; }
        }
        best
    }

}

#[inline]
fn contains_subslice(hay: &[u8], needle: &[u8]) -> bool {
    if needle.is_empty() {
        return true;
    }
    if needle.len() > hay.len() {
        return false;
    }
    hay.windows(needle.len()).any(|w| w == needle)
}

#[cfg(test)]
mod exact_isoform_verify_tests {
    use super::*;

    #[test]
    fn exact_error_free_two_isoforms() {
        let ex_a = gen(340, 11);
        let ex_b = gen(240, 22);
        let ex_c = gen(340, 33);
        let mut exonic = Vec::new();
        exonic.extend_from_slice(&ex_a);
        exonic.extend_from_slice(&ex_b);
        exonic.extend_from_slice(&ex_c);
        let full = exonic.clone();
        let mut skip = ex_a.clone();
        skip.extend_from_slice(&ex_c);
        let mut reads = SeqList::new();
        for s in 0..=full.len() - 150 {
            reads.push(&full[s..s + 150]);
            if s + 150 <= skip.len() {
                reads.push(&skip[s..s + 150]);
            }
        }
        let p = LocusGraphParams { k: 31, min_cov: 2, min_len: 200, max_isoforms: 10, map_k: 21 };
        let mut sc = LocusScratch::new();
        let r = assemble_locus(&exonic, &reads, &[], &p, &mut sc);
        assert!(r.seqs.len() == 2, "期望恰好 2 条异构体，实际 {} 条 lens={:?}", r.seqs.len(), (0..r.seqs.len()).map(|i| r.seqs.get(i).len()).collect::<Vec<_>>());
        assert!((0..r.seqs.len()).any(|i| r.seqs.get(i) == full.as_slice()));
        assert!((0..r.seqs.len()).any(|i| r.seqs.get(i) == skip.as_slice()));
    }

    fn gen(len: usize, mut st: u64) -> Vec<u8> {
        let mut v = Vec::with_capacity(len);
        for _ in 0..len {
            st ^= st << 13; st ^= st >> 7; st ^= st << 17;
            v.push(b"ACGT"[(st >> 40) as usize % 4]);
        }
        v
    }
}
