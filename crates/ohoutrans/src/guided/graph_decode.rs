//! `graph` 位点解图引擎：参考骨架直接进图 + 双证据加权 best-first 解图 + 样本见证门控切分。
//!
//! 与 `bin` 后置分箱流程的核心区别（参考在四处进图）：
//! 1. **建图节点集合**：样本干净 contig k-mer（IRKE 局部延伸 contigs ∪ 定位 contig 片段）∪ 参考外显子与
//!    注释 junction 骨架 k-mer；原始未过滤 read k-mer 只作「支持度/见证」查询表，**不作为节点来源**——
//!    随机错误 k-mer 成不了图节点，从结构上杜绝错误泡沫。
//! 2. **参考连通骨架**：低覆盖处即使没进样本 contig，参考外显子/注释 junction k-mer 仍作为 `hint` 节点保留
//!    在图里维持拓扑连通；缺样本见证的 unitig 在输出序列时被切断剔除，**不输出其参考碱基**。
//! 3. **边参考先验**：注释外显子邻接（`ann_exon_adj`）先验 `1.0`、同外显子 `0.3`、向前 novel 外显子组合 `0.2`、
//!    无精确外显子归属 `0.1`、倒退跨外显子直接禁边——参考直接给图边打解图分。
//! 4. **双证据加权多路径解图**：`w(u→v) = ln(1 + sample_supp) + β · ref_prior`（β = `--guided-ref-weight`），
//!    有预算 best-first 枚举完整源→汇路径，随后按样本见证切出连续片段输出（碱基 100% 来自样本见证 k-mer）。

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use rustc_hash::{FxHashMap, FxHashSet};

use super::anchors::locus_self_exact_map;
use super::kmer2::{decode_fwd, revcomp, revcomp_val_u64};
use super::local_graph::{irke_local_clean_contigs, project_to_ref_map};
use super::reference::{RefLocus, SeqList};

const BASES: [u8; 4] = [b'A', b'C', b'G', b'T'];

pub struct GraphDecodeParams {
    pub k: usize,            // guided_local_k（15..=31）
    pub min_cov: u32,        // guided_min_cov（IRKE 剪枝 min_kmer_count）
    pub witness_cov: u32,    // 样本见证最低 read 计数（--guided-witness-cov，默认 2）
    pub ref_weight: f64,     // 参考先验权重 β（--guided-ref-weight，默认 1.0；0 = 纯样本解图对照）
    pub min_len: usize,      // 最短输出转录本长度（args.min_contig_length）
    pub max_isoforms: usize, // 每基因最大候选数
    pub map_k: usize,        // 参考投影 k-mer 大小（min(21, seed_k)）
}

#[derive(Clone, Copy)]
struct GNode {
    val: u64,
    supp: u32,
    witness: bool,
}

pub(crate) struct GScratch {
    read_counts: FxHashMap<u64, u32>,
    contig_keys: FxHashSet<u64>,
    canon_nodes: FxHashMap<u64, bool>, // canon -> in_clean_contig（来自 IRKE 干净 contig，已过 min_cov 剪枝）
    nodes: Vec<GNode>,
    out_deg: Vec<u8>,
    out_next: Vec<u32>,
    in_deg: Vec<u8>,
    in_pred: Vec<u32>,
    visited: Vec<bool>,
    chain: Vec<u32>,
    raw_seqs: SeqList,
    raw_supp: Vec<u32>,
    raw_node_wit: Vec<u8>,
    raw_node_off: Vec<usize>,

    u_seqs: SeqList,
    u_supp: Vec<u32>,
    u_node_wit: Vec<u8>,
    u_node_off: Vec<usize>,
    u_ex: Vec<Option<u32>>,
    u_proj: Vec<Option<(i64, i64)>>,

    adj_off: Vec<usize>,
    adj_items: Vec<u32>,
    adj_w: Vec<f64>,
    adj_indeg: Vec<usize>,
    deltas_buf: Vec<i64>,
}

impl GScratch {
    pub(crate) fn new() -> Self {
        Self {
            read_counts: FxHashMap::default(),
            contig_keys: FxHashSet::default(),
            canon_nodes: FxHashMap::default(),
            nodes: Vec::new(),
            out_deg: Vec::new(),
            out_next: Vec::new(),
            in_deg: Vec::new(),
            in_pred: Vec::new(),
            visited: Vec::new(),
            chain: Vec::new(),
            raw_seqs: SeqList::new(),
            raw_supp: Vec::new(),
            raw_node_wit: Vec::new(),
            raw_node_off: Vec::new(),
            u_seqs: SeqList::new(),
            u_supp: Vec::new(),
            u_node_wit: Vec::new(),
            u_node_off: Vec::new(),
            u_ex: Vec::new(),
            u_proj: Vec::new(),
            adj_off: Vec::new(),
            adj_items: Vec::new(),
            adj_w: Vec::new(),
            adj_indeg: Vec::new(),
            deltas_buf: Vec::new(),
        }
    }

    fn clear(&mut self) {
        self.read_counts.clear();
        self.contig_keys.clear();
        self.canon_nodes.clear();
        self.nodes.clear();
        self.out_deg.clear();
        self.out_next.clear();
        self.in_deg.clear();
        self.in_pred.clear();
        self.visited.clear();
        self.chain.clear();
        self.raw_seqs.clear();
        self.raw_supp.clear();
        self.raw_node_wit.clear();
        self.raw_node_off.clear();
        self.u_seqs.clear();
        self.u_supp.clear();
        self.u_node_wit.clear();
        self.u_node_off.clear();
        self.u_ex.clear();
        self.u_proj.clear();
        self.adj_off.clear();
        self.adj_items.clear();
        self.adj_w.clear();
        self.adj_indeg.clear();
        self.deltas_buf.clear();
    }
}

#[inline]
fn mask_k(k: usize) -> u64 {
    (1u64 << (2 * k)) - 1
}

fn roll_canon_into(seq: &[u8], k: usize, map: &mut FxHashMap<u64, u32>) {
    if seq.len() < k {
        return;
    }
    let m = mask_k(k);
    let sh = 2 * (k - 1);
    let mut f = 0u64;
    let mut r = 0u64;
    let mut v = 0usize;
    for &c in seq {
        let b = super::kmer2::base_bits(c);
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

/// 收集序列的 canonical k-mer 进 `canon_nodes`（is_clean_contig = 是否属于 IRKE 干净 contig；
/// 原始前端 contig 片段只贡献节点连通，不直接洗白 witness，须由 read_count >= witness_cov 支撑）。
fn collect_canon_nodes(seq: &[u8], k: usize, is_clean_contig: bool, sc: &mut GScratch) {
    if seq.len() < k {
        return;
    }
    let m = mask_k(k);
    let sh = 2 * (k - 1);
    let mut f = 0u64;
    let mut r = 0u64;
    let mut v = 0usize;
    for &c in seq {
        let b = super::kmer2::base_bits(c);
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
            let key = f.min(r);
            match sc.canon_nodes.get_mut(&key) {
                None => {
                    sc.canon_nodes.insert(key, is_clean_contig);
                }
                Some(prev) => {
                    *prev = *prev || is_clean_contig;
                }
            }
        }
    }
}

fn find_node(nodes: &[GNode], val: u64) -> Option<usize> {
    let p = nodes.partition_point(|n| n.val < val);
    if p < nodes.len() && nodes[p].val == val {
        Some(p)
    } else {
        None
    }
}

fn compact_unitigs(k: usize, sc: &mut GScratch) {
    let n = sc.nodes.len();
    sc.out_deg.clear();
    sc.out_deg.resize(n, 0);
    sc.out_next.clear();
    sc.out_next.resize(n, u32::MAX);
    sc.in_deg.clear();
    sc.in_deg.resize(n, 0);
    sc.in_pred.clear();
    sc.in_pred.resize(n, u32::MAX);
    let mask = mask_k(k);
    let sh = 2 * (k - 1);

    for i in 0..n {
        let val = sc.nodes[i].val;
        let mut od = 0u8;
        let mut onext = u32::MAX;
        let mut id = 0u8;
        let mut ipred = u32::MAX;
        for b in 0..4u64 {
            let nv = ((val << 2) | b) & mask;
            if let Some(j) = find_node(&sc.nodes, nv) {
                od += 1;
                onext = j as u32;
            }
            let pv = ((val >> 2) | (b << sh)) & mask;
            if let Some(j) = find_node(&sc.nodes, pv) {
                id += 1;
                ipred = j as u32;
            }
        }
        sc.out_deg[i] = od;
        sc.out_next[i] = onext;
        sc.in_deg[i] = id;
        sc.in_pred[i] = ipred;
    }

    sc.visited.clear();
    sc.visited.resize(n, false);
    sc.raw_seqs.clear();
    sc.raw_supp.clear();
    sc.raw_node_wit.clear();
    sc.raw_node_off.clear();

    let emit_chain = |chain: &[u32], sc: &mut GScratch| {
        if chain.is_empty() {
            return;
        }
        sc.raw_node_off.push(sc.raw_node_wit.len());
        let first_v = sc.nodes[chain[0] as usize].val;
        let mut seq = decode_fwd(first_v, k);
        let mut supp = sc.nodes[chain[0] as usize].supp;
        sc.raw_node_wit.push(if sc.nodes[chain[0] as usize].witness { 1 } else { 0 });
        for &idx_u in &chain[1..] {
            let nd = sc.nodes[idx_u as usize];
            seq.push(BASES[(nd.val & 3) as usize]);
            if nd.supp < supp {
                supp = nd.supp;
            }
            sc.raw_node_wit.push(if nd.witness { 1 } else { 0 });
        }
        sc.raw_seqs.push(&seq);
        sc.raw_supp.push(supp);
    };

    for i in 0..n {
        if sc.visited[i] {
            continue;
        }
        let is_start = if sc.in_deg[i] != 1 {
            true
        } else {
            let pred = sc.in_pred[i] as usize;
            sc.out_deg[pred] != 1
        };
        if !is_start {
            continue;
        }
        sc.chain.clear();
        sc.visited[i] = true;
        sc.chain.push(i as u32);
        let mut cur = i;
        while sc.out_deg[cur] == 1 {
            let nxt = sc.out_next[cur] as usize;
            if sc.in_deg[nxt] != 1 || sc.visited[nxt] {
                break;
            }
            sc.visited[nxt] = true;
            sc.chain.push(nxt as u32);
            cur = nxt;
        }
        let ch = sc.chain.clone();
        emit_chain(&ch, sc);
    }

    // 环兜底
    for i in 0..n {
        if sc.visited[i] {
            continue;
        }
        sc.chain.clear();
        sc.visited[i] = true;
        sc.chain.push(i as u32);
        let mut cur = i;
        while sc.out_deg[cur] == 1 {
            let nxt = sc.out_next[cur] as usize;
            if sc.visited[nxt] {
                break;
            }
            sc.visited[nxt] = true;
            sc.chain.push(nxt as u32);
            cur = nxt;
        }
        let ch = sc.chain.clone();
        emit_chain(&ch, sc);
    }
    sc.raw_node_off.push(sc.raw_node_wit.len());
}

struct CandOut {
    seq: Vec<u8>,
    run_score: f64,
}

#[cfg(test)]
pub fn decode_locus_graph(
    locus: &RefLocus,
    junc_slices: &[&[u8]],
    reads: &SeqList,
    contig_segs_oriented: &[&[u8]],
    p: &GraphDecodeParams,
) -> SeqList {
    let mut sc = GScratch::new();
    decode_with_scratch(locus, junc_slices, reads, contig_segs_oriented, p, &mut sc)
}

pub(crate) fn decode_with_scratch(
    locus: &RefLocus,
    junc_slices: &[&[u8]],
    reads: &SeqList,
    contig_segs_oriented: &[&[u8]],
    p: &GraphDecodeParams,
    sc: &mut GScratch,
) -> SeqList {
    sc.clear();
    let mut out = SeqList::new();
    let k = p.k.min(31);
    let locus_len = locus.exonic_seq.len();

    // ---- 1. 原始 read k-mer 计数（只作权重/见证查询表，不产生图节点） ----
    for i in 0..reads.len() {
        roll_canon_into(reads.get(i), k, &mut sc.read_counts);
    }

    // ---- 2. 节点并集：IRKE 局部干净 contigs + 定位 contig 片段 + 参考外显子/junction 骨架 ----
    let irke_contigs = irke_local_clean_contigs(reads, contig_segs_oriented, k, p.min_cov, p.min_len);
    for i in 0..irke_contigs.len() {
        collect_canon_nodes(irke_contigs.get(i), k, true, sc);
    }
    for &cs in contig_segs_oriented {
        collect_canon_nodes(cs, k, false, sc);
    }
    if locus_seq_nonempty(locus) {
        collect_canon_nodes(&locus.exonic_seq, k, false, sc);
    }
    for &js in junc_slices {
        collect_canon_nodes(js, k, false, sc);
    }
    if sc.canon_nodes.is_empty() {
        return out;
    }

    // 展开为正向 + 反向两个有向 GNode（按 val 排序去重，palindrome 合并）
    for (&canon, &in_clean) in &sc.canon_nodes {
        let rcnt = sc.read_counts.get(&canon).copied().unwrap_or(0);
        let witness = in_clean || rcnt >= p.witness_cov;
        let supp = rcnt.max(1);
        sc.nodes.push(GNode {
            val: canon,
            supp,
            witness,
        });
        sc.nodes.push(GNode {
            val: revcomp_val_u64(canon, k),
            supp,
            witness,
        });
    }
    sc.nodes.sort_unstable_by_key(|n| n.val);
    sc.nodes.dedup_by_key(|n| n.val);

    compact_unitigs(k, sc);
    if sc.raw_seqs.is_empty() {
        return out;
    }

    // ---- 3. unitig 方向归一到 locus 外显子轴、去同序列，并提取样本支持/见证/exon 区间 ----
    let ref_map = locus_self_exact_map(&locus.exonic_seq, p.map_k);
    let n_raw = sc.raw_seqs.len();
    let mut oriented: Vec<(Vec<u8>, u32, Vec<u8>)> = Vec::with_capacity(n_raw);
    for ui in 0..n_raw {
        let s = sc.raw_seqs.get(ui);
        let wslice = &sc.raw_node_wit[sc.raw_node_off[ui]..sc.raw_node_off[ui + 1]];
        let sf = project_to_ref_map(&ref_map, locus_len, s, p.map_k);
        let fwd_bp: usize = sf.iter().filter(|x| x.plus).map(|x| x.q_hi - x.q_lo).sum();
        let s_rc = revcomp(s);
        let sr = project_to_ref_map(&ref_map, locus_len, &s_rc, p.map_k);
        let rc_bp: usize = sr.iter().filter(|x| x.plus).map(|x| x.q_hi - x.q_lo).sum();
        let (chosen, wv) = if rc_bp > fwd_bp {
            (s_rc, wslice.iter().rev().copied().collect::<Vec<u8>>())
        } else {
            (s.to_vec(), wslice.to_vec())
        };
        oriented.push((chosen, sc.raw_supp[ui], wv));
    }
    oriented.sort_by(|a, b| a.0.cmp(&b.0));

    let mut last_kept: Option<Vec<u8>> = None;
    for (seq, supp, wv) in oriented {
        if last_kept.as_deref() == Some(seq.as_slice()) {
            continue;
        }
        // exon 区间与主外显子：用投影 widest plus slice 中点找 exon 下标，并用中位锚点得区间（抗外包络拉伸）
        let slices = project_to_ref_map(&ref_map, locus_len, &seq, p.map_k);
        let mut best_plus: Option<(usize, usize, usize)> = None; // (bp_len, l_lo, l_hi)
        for sl in &slices {
            if sl.plus {
                let bl = sl.l_hi - sl.l_lo;
                if best_plus.map(|b| bl > b.0).unwrap_or(true) {
                    best_plus = Some((bl, sl.l_lo, sl.l_hi));
                }
            }
        }
        let (ex_id, rpos) = if let Some((_, l_lo, l_hi)) = best_plus {
            let mid = (l_lo + l_hi) / 2;
            (locus.exon_index_at(mid), Some((l_lo as i64, l_hi as i64)))
        } else {
            (None, None)
        };

        sc.u_node_off.push(sc.u_node_wit.len());
        sc.u_node_wit.extend_from_slice(&wv);
        sc.u_seqs.push(&seq);
        sc.u_supp.push(supp);
        sc.u_ex.push(ex_id);
        sc.u_proj.push(rpos);
        last_kept = Some(seq);
    }
    sc.u_node_off.push(sc.u_node_wit.len()); // 哨兵总长，令 u_node_off 长度 = nu + 1

    let nu = sc.u_seqs.len();
    if nu == 0 {
        return out;
    }

    // ---- 4. CSR 邻接 + 双证据边分（只把合法非倒退边放入 CSR） ----
    let k1 = k - 1;
    let mut pref: Vec<(u64, u32)> = Vec::with_capacity(nu);
    for u in 0..nu {
        let (s, l) = sc.u_spans_at(u);
        let seq = &sc.u_seqs.data[s as usize..(s + l) as usize];
        let pk = super::kmer2::encode_fwd(&seq[..k1]).unwrap_or(0);
        pref.push((pk, u as u32));
    }
    pref.sort_unstable_by_key(|x| x.0);

    sc.adj_off.push(0);
    sc.adj_indeg.resize(nu, 0);
    for u in 0..nu {
        let (s, l) = sc.u_spans_at(u);
        let seq = &sc.u_seqs.data[s as usize..(s + l) as usize];
        let sk = super::kmer2::encode_fwd(&seq[seq.len() - k1..]).unwrap_or(0);
        let lo = pref.partition_point(|x| x.0 < sk);
        let hi = pref.partition_point(|x| x.0 <= sk);
        for &(_, v_u) in &pref[lo..hi] {
            let v = v_u as usize;
            if v == u {
                continue;
            }
            // 禁止「未锚定 → 未锚定」连续中转：无锚 unitig 不能串成任意拼接枢纽链，
            // 只允许锚定 exon 经至多一个未锚定 novel 桥跨接到后续外显子。
            if sc.u_ex[u].is_none() && sc.u_ex[v].is_none() {
                continue;
            }
            // 参考位置单调约束（外显子下标或投影区间起点显著倒退都禁边，防马赛克倒序拼接）
            const BACK_TOL: i64 = 90;
            if let (Some((ul, _)), Some((vl, _))) = (sc.u_proj[u], sc.u_proj[v]) {
                if vl + BACK_TOL < ul {
                    continue;
                }
            }
            let prior = match (sc.u_ex[u], sc.u_ex[v]) {
                (Some(eu), Some(ev)) => {
                    if eu == ev {
                        0.3
                    } else if locus.has_ann_adj(eu, ev) {
                        1.0
                    } else if eu < ev {
                        0.2
                    } else {
                        continue; // 倒退外显子直接禁边
                    }
                }
                // 未锚定段只允许从上游外显子向更高位置或无位置段单步跨接，且不给高分
                (None, Some(ev)) => {
                    let _ = ev;
                    0.05
                }
                (Some(eu), None) => {
                    let ok = sc.u_proj[v].map(|(vl, _)| {
                        sc.u_proj[u].map(|(_, ur)| vl >= ur - BACK_TOL).unwrap_or(true)
                    }).unwrap_or(true);
                    if !ok {
                        continue;
                    }
                    let _ = eu;
                    0.05
                }
                (None, None) => unreachable!(),
            };
            let min_sup = sc.u_supp[u].min(sc.u_supp[v]).max(1) as f64;
            let sample_score = (1.0 + min_sup).ln();
            let w = sample_score + p.ref_weight * prior;
            sc.adj_items.push(v as u32);
            sc.adj_w.push(w);
            sc.adj_indeg[v] += 1;
        }
        sc.adj_off.push(sc.adj_items.len());
    }

    // ---- 5. best-first 有预算多路径搜索 + 样本见证切分 ----
    let mut heap: BinaryHeap<SearchState> = BinaryHeap::new();
    let mut starts: Vec<usize> = (0..nu).filter(|&u| sc.adj_indeg[u] == 0).collect();
    if starts.is_empty() {
        let mut by_supp: Vec<usize> = (0..nu).collect();
        by_supp.sort_by_key(|&u| (std::cmp::Reverse(sc.u_supp[u]), u));
        starts.extend(by_supp.into_iter().take(16));
    }
    starts.sort_unstable();
    for &u in &starts {
        let (s, l) = sc.u_spans_at(u);
        heap.push(SearchState {
            path: vec![u as u32],
            score: 0.0,
            len: l as usize,
        });
        let _ = s;
    }

    let max_pops = 3000usize;
    let max_heap = 20000usize;
    let mut cands: Vec<CandOut> = Vec::new();
    let mut pops = 0usize;

    while let Some(st) = heap.pop() {
        pops += 1;
        if pops > max_pops {
            break;
        }
        let u = *st.path.last().unwrap() as usize;
        // 收集合法未访问后继
        let mut nxt_count = 0usize;
        for ei in sc.adj_off[u]..sc.adj_off[u + 1] {
            let v = sc.adj_items[ei] as usize;
            if st.path.contains(&(v as u32)) {
                continue;
            }
            nxt_count += 1;
            if heap.len() >= max_heap {
                continue;
            }
            let mut np = st.path.clone();
            np.push(v as u32);
            let (_, vl) = sc.u_spans_at(v);
            let nlen = st.len + (vl as usize) - k1;
            heap.push(SearchState {
                path: np,
                score: st.score + sc.adj_w[ei],
                len: nlen,
            });
        }
        if nxt_count == 0 {
            // 极长路径终点：沿样本见证 unitig 切出连续片段
            emit_witness_runs(locus, &st.path, st.score, k, p.min_len, sc, &mut cands);
        }
    }
    // 若预算耗尽前还有堆内长路径未终止，把当前最长前 32 条也拿出来切分（不浪费已探索的长路径）
    if pops > max_pops && !heap.is_empty() {
        let mut rest: Vec<SearchState> = heap.into_vec();
        rest.sort_by(|a, b| b.len.cmp(&a.len).then(a.score.partial_cmp(&b.score).unwrap_or(Ordering::Equal)));
        for st in rest.into_iter().take(32) {
            if st.len >= p.min_len {
                emit_witness_runs(locus, &st.path, st.score, k, p.min_len, sc, &mut cands);
            }
        }
    }
    {
        // 兜底补充：把各 unitig 自身的样本见证连续段也并入候选（单 unitig 无极长后继时也能被覆盖）
        let mut single_wit = Vec::new();
        for u in 0..nu {
            extract_unitig_wit_runs(u, k, p.min_len, sc, &mut single_wit);
        }
        single_wit.sort_by(|a, b| b.len().cmp(&a.len()).then(a.cmp(b)));
        for seq in single_wit {
            if !cands.iter().any(|c| c.seq == seq) {
                let score = seq.len() as f64;
                cands.push(CandOut { seq, run_score: score });
            }
        }
    }

    // 排序：长度降序 → 参考加权路径分降序 → 字典序；去完全相同与被包含片段，取前 max_isoforms
    cands.sort_by(|a, b| {
        b.seq
            .len()
            .cmp(&a.seq.len())
            .then(b.run_score.partial_cmp(&a.run_score).unwrap_or(Ordering::Equal))
            .then(a.seq.cmp(&b.seq))
    });
    let mut kept: Vec<Vec<u8>> = Vec::new();
    for c in cands {
        let s = c.seq.as_slice();
        if kept.iter().any(|ks| contains_sub(ks.as_slice(), s)) {
            continue;
        }
        kept.push(c.seq);
        if kept.len() >= p.max_isoforms {
            break;
        }
    }
    for s in &kept {
        out.push(s);
    }
    out
}

#[inline]
fn locus_seq_nonempty(l: &RefLocus) -> bool {
    !l.exonic_seq.is_empty()
}

impl GScratch {
    #[inline]
    fn u_spans_at(&self, u: usize) -> (u32, u32) {
        self.u_seqs.spans[u]
    }
}

/// 沿整条候选路径按「逐碱基所属 k-mer 节点的 witness 标志」切出连续样本见证片段。
/// 节点 i（0 起）在 unitig 中贡献碱基下标 i+k-1（i=0 额外贡献 [1..k) 共 k 个首碱基）；
/// 后续 unitig 跳过与前一条重叠的 k-1 碱基（下标 0..k-1），从下标 k-1 起逐个节点追加 1 个碱基。
/// 因此切出的连续片段里每个 k-mer 都恰好对应链上的一个 witness 节点——严格无参考未见证碱基泄漏。
fn emit_witness_runs(
    _locus: &RefLocus,
    path: &[u32],
    path_score: f64,
    k: usize,
    min_len: usize,
    sc: &GScratch,
    out: &mut Vec<CandOut>,
) {
    let mut seq_buf: Vec<u8> = Vec::new();
    let mut wit_buf: Vec<u8> = Vec::new();
    for (pi, &uid) in path.iter().enumerate() {
        let u = uid as usize;
        let (s, l) = sc.u_spans_at(u);
        let us = &sc.u_seqs.data[s as usize..(s + l) as usize];
        let ws = &sc.u_node_wit[sc.u_node_off[u]..sc.u_node_off[u + 1]];
        for (ni, &w) in ws.iter().enumerate() {
            if pi == 0 && ni == 0 {
                seq_buf.extend_from_slice(&us[..k]);
                for _ in 0..k {
                    wit_buf.push(w);
                }
            } else {
                let pos = ni + k - 1;
                seq_buf.push(us[pos]);
                wit_buf.push(w);
            }
        }
    }

    let mut i = 0usize;
    while i < wit_buf.len() {
        while i < wit_buf.len() && wit_buf[i] == 0 {
            i += 1;
        }
        let start = i;
        while i < wit_buf.len() && wit_buf[i] != 0 {
            i += 1;
        }
        if i - start >= min_len {
            out.push(CandOut {
                seq: seq_buf[start..i].to_vec(),
                run_score: path_score,
            });
        }
    }
}

fn extract_unitig_wit_runs(u: usize, k: usize, min_len: usize, sc: &GScratch, out: &mut Vec<Vec<u8>>) {
    let (s, l) = sc.u_spans_at(u);
    let us = &sc.u_seqs.data[s as usize..(s + l) as usize];
    let ws = &sc.u_node_wit[sc.u_node_off[u]..sc.u_node_off[u + 1]];
    let mut wbase = vec![0u8; us.len()];
    for (ni, &w) in ws.iter().enumerate() {
        if ni == 0 {
            for b in wbase[..k].iter_mut() {
                *b = w;
            }
        } else {
            wbase[ni + k - 1] = w;
        }
    }
    let mut i = 0usize;
    while i < wbase.len() {
        while i < wbase.len() && wbase[i] == 0 {
            i += 1;
        }
        let start = i;
        while i < wbase.len() && wbase[i] != 0 {
            i += 1;
        }
        if i - start >= min_len {
            out.push(us[start..i].to_vec());
        }
    }
}

#[inline]
fn contains_sub(hay: &[u8], needle: &[u8]) -> bool {
    if needle.is_empty() {
        return true;
    }
    if needle.len() > hay.len() {
        return false;
    }
    hay.windows(needle.len()).any(|w| w == needle)
}

struct SearchState {
    path: Vec<u32>,
    score: f64,
    len: usize,
}

impl PartialEq for SearchState {
    fn eq(&self, other: &Self) -> bool {
        self.score == other.score && self.path == other.path
    }
}

impl Eq for SearchState {}

impl PartialOrd for SearchState {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for SearchState {
    fn cmp(&self, other: &Self) -> Ordering {
        self.score
            .partial_cmp(&other.score)
            .unwrap_or(Ordering::Equal)
            .then(self.path.len().cmp(&other.path.len()))
            .then(other.path.cmp(&self.path))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::guided::kmer2::canonical_of_slice;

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

    fn make_locus(parts: &[&[u8]], adj: Vec<(u32, u32)>) -> RefLocus {
        let mut exonic_seq = Vec::new();
        let mut exon_ranges = Vec::new();
        for p in parts {
            let lo = exonic_seq.len();
            exonic_seq.extend_from_slice(p);
            exon_ranges.push((lo, exonic_seq.len()));
        }
        RefLocus {
            id: "L".into(),
            exonic_seq,
            exon_ranges,
            ann_exon_adj: adj,
            junc_spans: Vec::new(),
            ref_protein: Vec::new(),
            protein_seg_aa: Vec::new(),
            protein_seg_nt0: Vec::new(),
        }
    }

    #[test]
    fn pure_ref_scaffold_without_sample_witness_emits_zero() {
        let a = rand_dna(260, 11);
        let b = rand_dna(260, 22);
        let l = make_locus(&[&a, &b], vec![(0, 1)]);
        let reads = SeqList::new();
        let p = GraphDecodeParams {
            k: 25, min_cov: 2, witness_cov: 2, ref_weight: 1.0, min_len: 100, max_isoforms: 5, map_k: 21,
        };
        let out = decode_locus_graph(&l, &[], &reads, &[], &p);
        assert_eq!(out.len(), 0, "无任何样本见证时纯参考骨架必须输出 0 条转录本");
    }

    #[test]
    fn witness_gate_never_outputs_unexpressed_exon_bases() {
        let a = rand_dna(280, 101);
        let b = rand_dna(280, 202);
        let c = rand_dna(280, 303);
        let l = make_locus(&[&a, &b, &c], vec![(0, 1), (1, 2)]);
        // 样本只在 A 有高深度 reads（B、C read_count = 0 → witness=false）
        let mut reads = SeqList::new();
        for s in 0..=a.len() - 120 {
            for _ in 0..3 {
                reads.push(&a[s..s + 120]);
            }
        }
        let p = GraphDecodeParams {
            k: 25, min_cov: 2, witness_cov: 2, ref_weight: 1.0, min_len: 100, max_isoforms: 5, map_k: 21,
        };
        let out = decode_locus_graph(&l, &[], &reads, &[], &p);
        assert!(!out.is_empty(), "A 有充足样本见证应有输出");
        // 严格检查：输出的每个 25-mer 窗口必须都能在 A 中找到（说明绝无 B/C 参考碱基混入）！
        for i in 0..out.len() {
            let s = out.get(i);
            for w in s.windows(p.k) {
                assert!(a.windows(p.k).any(|x| x == w), "输出中发现了非样本外显子 A 的 k-mer！");
            }
        }
    }

    #[test]
    fn beta_ref_weight_steers_branch_choice() {
        // exon 0 = E0，exon 1 = EP（P 支），exon 2 = EQ（Q 支）
        let e0 = rand_dna(240, 501);
        let ep = rand_dna(240, 502);
        let eq = rand_dna(240, 503);
        // ann 只含 (0,1)（E0→EP 是注释分支），E0→EQ 是 novel 分支（ex 下标 2）
        let l = make_locus(&[&e0, &ep, &eq], vec![(0, 1)]);
        // 两个干净 contig：CP = E0+EP，CQ = E0+EQ
        let mut cp = e0.clone(); cp.extend_from_slice(&ep);
        let mut cq = e0.clone(); cq.extend_from_slice(&eq);
        let contigs: Vec<&[u8]> = vec![&cp, &cq];

        // reads：EP 支 read 支持少（约 40 次），EQ 支 read 支持高（约 400 次），E0 共同区给中等支持
        let mut reads = SeqList::new();
        for s in 0..=cp.len() - 120 {
            for _ in 0..4 { reads.push(&cp[s..s + 120]); }
        }
        for s in 0..=cq.len() - 120 {
            for _ in 0..60 { reads.push(&cq[s..s + 120]); }
        }

        let mk_p = |beta: f64| GraphDecodeParams {
            k: 25, min_cov: 2, witness_cov: 2, ref_weight: beta, min_len: 150, max_isoforms: 5, map_k: 21,
        };
        let p0 = decode_locus_graph(&l, &[], &reads, &contigs, &mk_p(0.0));
        let p20 = decode_locus_graph(&l, &[], &reads, &contigs, &mk_p(20.0));
        assert!(!p0.is_empty() && !p20.is_empty(), "两种 β 下都应有输出");
        let top0 = p0.get(0);
        let top20 = p20.get(0);
        let cq_probe = &eq[50..75]; // EQ 特有片段
        let cp_probe = &ep[50..75]; // EP 特有片段
        let has = |s: &[u8], probe: &[u8]| s.windows(probe.len()).any(|w| w == probe);
        // β=0（纯样本）优先选样本支持高的 Q 分支；β=20（强参考先验）优先选注释邻接的 P 分支
        assert!(has(top0, cq_probe), "β=0 时 top1 应是样本支持高的 Q 分支");
        assert!(!has(top20, cq_probe) || has(top20, cp_probe), "β=20 时 top1 应转向注释分支 P");
        assert!(has(top20, cp_probe), "β=20 时 top1 应含 P 分支（注释邻接 0→1）");
    }

    #[test]
    fn novel_junction_allowed_in_graph_engine() {
        // 注释只有 (0,1)，样本 contig 走 (0,2) novel exon skipping
        let e0 = rand_dna(240, 801);
        let e1 = rand_dna(240, 802);
        let e2 = rand_dna(240, 803);
        let l = make_locus(&[&e0, &e1, &e2], vec![(0, 1)]);
        let mut sample_skip = e0.clone();
        sample_skip.extend_from_slice(&e2);
        let contigs = vec![sample_skip.as_slice()];
        let mut reads = SeqList::new();
        for s in 0..=sample_skip.len() - 120 {
            for _ in 0..8 { reads.push(&sample_skip[s..s + 120]); }
        }
        let p = GraphDecodeParams {
            k: 25, min_cov: 2, witness_cov: 2, ref_weight: 1.0, min_len: 150, max_isoforms: 5, map_k: 21,
        };
        let out = decode_locus_graph(&l, &[], &reads, &contigs, &p);
        assert!(!out.is_empty(), "novel 分支不应被参考排他禁掉");
        let jprobe = &sample_skip[220..270]; // 跨 E0→E2 junction 的 50bp
        assert!(out.spans.iter().enumerate().any(|(i, _)| {
            let s = out.get(i);
            s.windows(jprobe.len()).any(|w| w == jprobe)
        }), "输出应包含样本 novel junction 片段: {:?}", (0..out.len()).map(|i| out.get(i).len()).collect::<Vec<_>>());
        let _ = canonical_of_slice;
    }

    #[test]
    fn every_output_kmer_is_sample_witnessed_canonically() {
        // 同时含样本 contig 和原始 reads（部分区域只给 reads 不给 contig），验证所有输出 k-mer
        // 都属于「样本 contig k-mer 集合 ∪ 计数 >= witness_cov 的 read canonical k-mer 集合」。
        let a = rand_dna(420, 901);
        let b = rand_dna(420, 902);
        let c = rand_dna(420, 903);
        let mut full = a.clone();
        full.extend_from_slice(&b);
        full.extend_from_slice(&c);
        let l = make_locus(&[&a, &b, &c], vec![(0, 1), (1, 2)]);
        // contig 只给覆盖 A+B 的片段（含链起点 offset=0），C 只给 reads 覆盖（深度 5 >= witness_cov 3）
        let c1: Vec<u8> = full[..600].to_vec();
        let contigs = vec![c1.as_slice()];
        let mut reads = SeqList::new();
        for s in (0..=full.len() - 110).step_by(3) {
            for _ in 0..4 {
                reads.push(&full[s..s + 110]);
            }
        }
        let k = 25usize;
        let wit_cov = 3u32;
        // 预建 canonical 计数与样本 contig canonical 集合（用 kmer2 独立实现交叉验证）
        let mut rc: FxHashMap<u64, u32> = FxHashMap::default();
        for i in 0..reads.len() {
            let mut v = Vec::new();
            super::super::kmer2::for_each_canon_u64(reads.get(i), k, |_, cv, _| v.push(cv));
            for cv in v { *rc.entry(cv).or_insert(0) += 1; }
        }
        let mut cset: FxHashSet<u64> = FxHashSet::default();
        for cs in &contigs {
            super::super::kmer2::for_each_canon_u64(cs, k, |_, cv, _| { cset.insert(cv); });
        }
        let p = GraphDecodeParams {
            k, min_cov: 2, witness_cov: wit_cov, ref_weight: 1.0, min_len: 120, max_isoforms: 5, map_k: 21,
        };
        let out = decode_locus_graph(&l, &[], &reads, &contigs, &p);
        assert!(!out.is_empty());
        for i in 0..out.len() {
            let mut ok = true;
            super::super::kmer2::for_each_canon_u64(out.get(i), k, |_, cv, _| {
                let w = cset.contains(&cv) || rc.get(&cv).copied().unwrap_or(0) >= wit_cov;
                ok = ok && w;
            });
            assert!(ok, "输出序列含未被样本见证的 k-mer（第 {} 条）", i);
        }
    }
}
