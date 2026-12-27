//! 参考锚点索引与 contig 双通道定位（DNA locus-unique k-mer + 纯 Rust 6 帧蛋白 AA k-mer）。
//!
//! 设计要点：
//! - `LocusIndex` 采用**基因位点级唯一**：同一 locus 内部（含其多 isoform）共享的 k-mer 合法投该 locus 票，
//!   跨不同 locus 共享的 k-mer 不进查询表（防旁系抢锚）。同一 locus 内不同位置出现多次的 k-mer 保留基因票但
//!   标 `NO_POS`（只投票不给精确 offset）。
//! - 坐标统一在 **locus 转录方向的 `q` 坐标**（locus-oriented contig 坐标，即 `q` 从 0 到 contig 长度）下做
//!   `delta = locus_exonic_pos - q_off` 对角聚类与线性投影，正反向 contig 共用同一公式：
//!   - contig 前向坐标 `x` 与 `q` 的关系：`plus` 时 `x = q`；`minus` 时 `x = L - 1 - q`。
//!   - locus-oriented 片段 `[q_a, q_b)` 映射回 contig 前向切片起点：`plus` → `q_a`；`minus` → `L - q_b`。
//! - 输出序列碱基全部取自 contig（按方向取用或 revcomp），绝不使用参考碱基。

use rayon::prelude::*;
use rustc_hash::FxHashMap;

use super::kmer2::{for_each_canon_u64, revcomp_into};
use super::reference::{codon_aa_index, RefCatalog, AA_LETTERS};

pub const NSHARD: usize = 64;
const EMPTY_KEY: u64 = u64::MAX;

// val 低 32 位布局：bit31=has_exact_pos；bit30=locus_exonic_fwd_is_canon；bit0..=29=exonic pos
const VAL_EXACT_BIT: u32 = 1 << 31;
const VAL_FWD_BIT: u32 = 1 << 30;
const POS_MASK: u32 = 0x3FFF_FFFF;
const NO_EX_POS: u32 = u32::MAX;

const SHARED_LOCUS: u32 = u32::MAX;

#[derive(Clone, Copy)]
struct Slot {
    key: u64,
    val: u64,
}

struct Shard {
    slots: Vec<Slot>,
    mask: usize,
}

pub struct LocusIndex {
    k: usize,
    shards: Vec<Shard>,
    n_keys: usize,
}

#[derive(Debug, Clone, Copy)]
pub struct LookupVal {
    pub locus_idx: usize,
    /// Some((exonic_pos, locus_fwd_is_canon)) 表示有精确 exonic 坐标；None 表示只可用于 locus 投票。
    pub exact: Option<(u32, bool)>,
}

#[inline]
fn hash_key(key: u64) -> u64 {
    let mut x = key;
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    x ^ (x >> 33)
}

#[inline]
fn shard_idx(key: u64) -> usize {
    ((key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 58) as usize) & (NSHARD - 1)
}

fn pow2_cap(n: usize) -> usize {
    ((n * 10 / 7).max(16) + 1).next_power_of_two()
}

#[derive(Clone, Copy)]
struct StatAcc {
    locus: u32,
    votes_occ: u32,
    ex_pos: u32, // NO_EX_POS 表示尚未记录精确位置
    ex_multi: bool,
    ref_fwd_canon: bool,
}

impl StatAcc {
    fn record_exact(&mut self, p: u32, fwd_canon: bool) {
        if self.ex_pos == NO_EX_POS && !self.ex_multi {
            self.ex_pos = p;
            self.ref_fwd_canon = fwd_canon;
        } else if self.ex_pos != p {
            self.ex_multi = true;
        }
    }

    fn merge(self, o: Self) -> Self {
        let locus = if self.locus == o.locus { self.locus } else { SHARED_LOCUS };
        let votes_occ = self.votes_occ.saturating_add(o.votes_occ).min(1_000_000_000);
        let mut out = StatAcc {
            locus,
            votes_occ,
            ex_pos: NO_EX_POS,
            ex_multi: self.ex_multi || o.ex_multi,
            ref_fwd_canon: self.ref_fwd_canon,
        };
        let p1 = if self.ex_multi { NO_EX_POS } else { self.ex_pos };
        let p2 = if o.ex_multi { NO_EX_POS } else { o.ex_pos };
        match (p1 != NO_EX_POS, p2 != NO_EX_POS) {
            (false, false) => {}
            (true, false) => {
                out.ex_pos = p1;
                out.ref_fwd_canon = self.ref_fwd_canon;
            }
            (false, true) => {
                out.ex_pos = p2;
                out.ref_fwd_canon = o.ref_fwd_canon;
            }
            (true, true) => {
                if p1 == p2 {
                    out.ex_pos = p1;
                } else {
                    out.ex_multi = true;
                }
            }
        }
        out
    }
}

impl LocusIndex {
    pub fn k(&self) -> usize {
        self.k
    }

    pub fn len(&self) -> usize {
        self.n_keys
    }

    pub fn is_empty(&self) -> bool {
        self.n_keys == 0
    }

    pub fn lookup(&self, canon: u64) -> Option<LookupVal> {
        let s = &self.shards[shard_idx(canon)];
        if s.slots.is_empty() {
            return None;
        }
        let mut i = (hash_key(canon) as usize) & s.mask;
        loop {
            let slot = &s.slots[i];
            if slot.key == canon {
                let locus_idx = (slot.val >> 32) as u32 as usize;
                let low = slot.val as u32;
                let exact = if low & VAL_EXACT_BIT != 0 {
                    Some((low & POS_MASK, low & VAL_FWD_BIT != 0))
                } else {
                    None
                };
                return Some(LookupVal {
                    locus_idx,
                    exact,
                });
            }
            if slot.key == EMPTY_KEY {
                return None;
            }
            i = (i + 1) & s.mask;
        }
    }

    pub fn build(catalog: &RefCatalog, k: usize) -> Self {
        let segs = catalog.index_segments();
        let raw: Vec<(&[u8], usize, Option<usize>)> = segs
            .iter()
            .map(|s| (s.bytes, s.locus_idx, s.exonic_base))
            .collect();
        Self::build_from_slices(&raw, k)
    }

    /// `segs` 中每项为 `(bytes, locus_idx, exonic_base)`：`exonic_base = Some(base)` 时第 `pos` 个 k-mer 的
    /// 精确 exonic 坐标为 `base + pos`；`None` 表示该段只贡献 locus 投票、不贡献精确坐标。
    /// 切分任务块采用**不重叠**切分（k-1 接缝窗口忽略，占比 <0.01%），保证计数绝不因块重叠重复累计。
    pub fn build_from_slices(segs: &[(&[u8], usize, Option<usize>)], k: usize) -> Self {
        assert!((1..=31).contains(&k));
        const CHUNK: usize = 1 << 18;
        let mut tasks: Vec<(&[u8], usize, Option<usize>)> = Vec::new();
        for &(bytes, li, eb) in segs {
            if bytes.len() < k {
                continue;
            }
            let mut s = 0usize;
            while s < bytes.len() {
                let e = (s + CHUNK).min(bytes.len());
                if e - s >= k {
                    let sub_eb = eb.map(|b| b + s);
                    tasks.push((&bytes[s..e], li, sub_eb));
                }
                s = e;
            }
        }

        let local_maps: Vec<FxHashMap<u64, StatAcc>> = tasks
            .par_iter()
            .map(|&(bytes, li, eb)| {
                let mut m: FxHashMap<u64, StatAcc> = FxHashMap::default();
                for_each_canon_u64(bytes, k, |pos, canon, fwd_is_canon| {
                    let st = m.entry(canon).or_insert(StatAcc {
                        locus: li as u32,
                        votes_occ: 0,
                        ex_pos: NO_EX_POS,
                        ex_multi: false,
                        ref_fwd_canon: fwd_is_canon,
                    });
                    st.votes_occ = st.votes_occ.saturating_add(1).min(1_000_000_000);
                    if st.locus != li as u32 {
                        st.locus = SHARED_LOCUS;
                    }
                    if let Some(base) = eb {
                        st.record_exact((base + pos) as u32, fwd_is_canon);
                    }
                });
                m
            })
            .collect();

        let parts_per_local: Vec<Vec<Vec<(u64, StatAcc)>>> = local_maps
            .into_par_iter()
            .map(|m| {
                let mut buckets: Vec<Vec<(u64, StatAcc)>> = (0..NSHARD).map(|_| Vec::new()).collect();
                for (key, st) in m {
                    buckets[shard_idx(key)].push((key, st));
                }
                buckets
            })
            .collect();

        let mut shard_inputs: Vec<Vec<(u64, StatAcc)>> = (0..NSHARD).map(|_| Vec::new()).collect();
        for mut buckets in parts_per_local {
            for (s, b) in buckets.drain(..).enumerate() {
                shard_inputs[s].extend(b);
            }
        }

        let shards: Vec<Shard> = shard_inputs
            .into_par_iter()
            .map(|items| {
                let mut merged: FxHashMap<u64, StatAcc> =
                    FxHashMap::with_capacity_and_hasher(items.len() / 2 + 16, Default::default());
                for (key, st) in items {
                    match merged.get_mut(&key) {
                        Some(prev) => *prev = prev.merge(st),
                        None => {
                            merged.insert(key, st);
                        }
                    }
                }
                let mut flat: Vec<(u64, u64)> = Vec::with_capacity(merged.len());
                for (key, st) in merged {
                    if st.locus == SHARED_LOCUS || st.votes_occ == 0 {
                        continue;
                    }
                    let mut low = 0u32;
                    if !st.ex_multi && st.ex_pos != NO_EX_POS {
                        low |= VAL_EXACT_BIT;
                        low |= st.ex_pos & POS_MASK;
                        if st.ref_fwd_canon {
                            low |= VAL_FWD_BIT;
                        }
                    }
                    flat.push((key, ((st.locus as u64) << 32) | u64::from(low)));
                }
                let cap = pow2_cap(flat.len());
                let mask = cap - 1;
                let mut slots = vec![Slot { key: EMPTY_KEY, val: 0 }; cap];
                for (key, val) in flat {
                    let mut i = (hash_key(key) as usize) & mask;
                    loop {
                        if slots[i].key == EMPTY_KEY {
                            slots[i] = Slot { key, val };
                            break;
                        }
                        i = (i + 1) & mask;
                    }
                }
                Shard { slots, mask }
            })
            .collect();

        let n_keys = shards
            .par_iter()
            .map(|s| s.slots.iter().filter(|x| x.key != EMPTY_KEY).count())
            .sum();
        LocusIndex { k, shards, n_keys }
    }
}

// ---------------------------------------------------------------------------
// 共享片段类型
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SegSource {
    Dna,
    Protein,
    Miniprot,
}

impl SegSource {
    pub fn label(self) -> &'static str {
        match self {
            SegSource::Dna => "dna",
            SegSource::Protein => "protein",
            SegSource::Miniprot => "miniprot",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "dna" => Some(Self::Dna),
            "protein" => Some(Self::Protein),
            "miniprot" => Some(Self::Miniprot),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct ContigSegment {
    pub contig_idx: u32,
    pub locus_idx: u32,
    /// 片段在 contig 前向序列中的左端坐标（0-based）与长度（bp）。
    pub ctg_pos_fwd: u32,
    pub len: u32,
    /// true = 片段在 locus 转录方向需取 `revcomp(contig[ctg_pos_fwd..ctg_pos_fwd+len])`。
    pub minus: bool,
    /// 片段在 locus exonic 坐标轴上的起始位置（protein 粗定位无精确坐标时为 None）。
    pub locus_start: Option<u32>,
    pub anchors: u32,
    pub source: SegSource,
}

impl ContigSegment {
    pub fn append_oriented(&self, contig_fwd: &[u8], dst: &mut Vec<u8>) {
        let s = self.ctg_pos_fwd as usize;
        let e = s + self.len as usize;
        if !self.minus {
            dst.extend(contig_fwd[s..e].iter().map(|b| b.to_ascii_uppercase()));
        } else {
            revcomp_into(&contig_fwd[s..e], dst);
        }
    }

    #[cfg(test)]
    pub fn oriented_bytes(&self, contig_fwd: &[u8]) -> Vec<u8> {
        let mut v = Vec::with_capacity(self.len as usize);
        self.append_oriented(contig_fwd, &mut v);
        v
    }
}

#[inline]
pub fn locus_q_to_ctg_fwd(contig_len: usize, q_lo: usize, q_hi: usize, minus: bool) -> u32 {
    if !minus {
        q_lo as u32
    } else {
        (contig_len - q_hi) as u32
    }
}

// ---------------------------------------------------------------------------
// DNA contig 定位与分段投影
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct RawHit {
    locus: u32,
    ref_pos: u32,
    q_off: u32, // locus-oriented contig 上该 k-mer 的起点
    plus: bool,
}

pub struct AnchorScratch {
    hits: Vec<RawHit>,
    cluster_keys: Vec<(u64, i64)>, // (group_key, delta)
    clusters: Vec<ClusterSummary>,
    deltas: Vec<i64>,
    pts: Vec<(u32, u32, i64)>,
}

#[derive(Clone, Copy)]
struct ClusterSummary {
    key: u64, // (locus << 1) | plus
    count: usize,
    med_delta: i64,
}

impl AnchorScratch {
    pub fn new() -> Self {
        Self {
            hits: Vec::new(),
            cluster_keys: Vec::new(),
            clusters: Vec::new(),
            deltas: Vec::new(),
            pts: Vec::new(),
        }
    }

    fn clear(&mut self) {
        self.hits.clear();
        self.cluster_keys.clear();
        self.clusters.clear();
        self.deltas.clear();
        self.pts.clear();
    }
}

fn group_key(locus: u32, plus: bool) -> u64 {
    ((u64::from(locus)) << 1) | u64::from(plus)
}

/// 由 `cluster_keys`（已按 `(key, delta)` 排序）切对角簇并汇总。
fn summarize_clusters(scratch: &mut AnchorScratch, tol: i64) {
    scratch.clusters.clear();
    scratch.deltas.clear();
    let mut i = 0usize;
    while i < scratch.cluster_keys.len() {
        let key = scratch.cluster_keys[i].0;
        let mut j = i;
        while j < scratch.cluster_keys.len() && scratch.cluster_keys[j].0 == key {
            j += 1;
        }
        let mut s = i;
        while s < j {
            let mut e = s + 1;
            while e < j && scratch.cluster_keys[e].1 - scratch.cluster_keys[e - 1].1 <= tol {
                e += 1;
            }
            scratch.deltas.clear();
            for k in s..e {
                scratch.deltas.push(scratch.cluster_keys[k].1);
            }
            let med = scratch.deltas[scratch.deltas.len() / 2];
            scratch.clusters.push(ClusterSummary {
                key,
                count: e - s,
                med_delta: med,
            });
            s = e;
        }
        i = j;
    }
    scratch.deltas.clear();
}

/// 对单条 contig 跑 DNA locus-unique 锚点定位；定位成功返回切分好的片段列表（可能 1..N 段）。
pub fn dna_place_contig(
    contig_idx: usize,
    contig: &[u8],
    index: &LocusIndex,
    min_anchors: usize,
    margin: f64,
    cluster_tol: i64,
    scratch: &mut AnchorScratch,
) -> Vec<ContigSegment> {
    scratch.clear();
    let k = index.k();
    let l = contig.len();
    if l < k {
        return Vec::new();
    }
    // stride=2 保证短 contig 也有足够锚点，又省一半查询
    let stride = 2usize;
    for_each_canon_u64(contig, k, |off, canon, c_fwd_is_canon| {
        if off % stride != 0 {
            return;
        }
        let Some(lv) = index.lookup(canon) else { return };
        let Some((ref_pos, ref_fwd_canon)) = lv.exact else { return };
        let plus = c_fwd_is_canon == ref_fwd_canon;
        // locus-oriented contig 坐标 q 下的该 k-mer 起点
        let q_off = if plus { off } else { l - (off + k) };
        scratch.hits.push(RawHit {
            locus: lv.locus_idx as u32,
            ref_pos,
            q_off: q_off as u32,
            plus,
        });
    });

    if scratch.hits.is_empty() {
        return Vec::new();
    }
    for h in &scratch.hits {
        scratch
            .cluster_keys
            .push((group_key(h.locus, h.plus), i64::from(h.ref_pos) - i64::from(h.q_off)));
    }
    scratch.cluster_keys.sort_unstable();
    summarize_clusters(scratch, cluster_tol);

    // 原地一趟找第一名与第二名簇（零 clone 零排序；平局按 key 升序保持确定性）
    let mut c1: Option<ClusterSummary> = None;
    let mut c2: Option<ClusterSummary> = None;
    let better = |a: ClusterSummary, b: ClusterSummary| a.count > b.count || (a.count == b.count && a.key < b.key);
    for &cl in &scratch.clusters {
        match c1 {
            None => { c1 = Some(cl); }
            Some(cur1) if better(cl, cur1) => {
                c2 = Some(cur1);
                c1 = Some(cl);
            }
            Some(_) => {
                if c2.map(|cur2| better(cl, cur2)).unwrap_or(true) {
                    c2 = Some(cl);
                }
            }
        }
    }
    let best = c1.unwrap();
    let second = c2.map(|c| c.count).unwrap_or(0);
    let best_count = best.count;
    let second_f = (margin * second as f64).ceil();
    if best_count < min_anchors || (best_count as f64) < second_f {
        return Vec::new();
    }
    let best_locus = (best.key >> 1) as usize;
    let best_plus = best.key & 1 != 0;

    project_segments_for_group(
        contig_idx,
        l,
        best_locus,
        best_plus,
        best.med_delta,
        cluster_tol,
        index.k(),
        scratch,
    )
}

/// 在给定 `(locus, plus)` 和簇参考对角 `med_delta` 下，按相邻 hit 的 q 间距与 offset 跳变切分段。
/// 返回 locus 转录方向的片段列表。
fn project_segments_for_group(
    contig_idx: usize,
    contig_len: usize,
    locus_idx: usize,
    plus: bool,
    med_delta: i64,
    cluster_tol: i64,
    index_k: usize,
    scratch: &mut AnchorScratch,
) -> Vec<ContigSegment> {
    scratch.pts.clear();
    for h in &scratch.hits {
        if h.locus as usize == locus_idx && h.plus == plus {
            let d = i64::from(h.ref_pos) - i64::from(h.q_off);
            if (d - med_delta).abs() <= cluster_tol.max(8) {
                scratch.pts.push((h.q_off, h.ref_pos, d));
            }
        }
    }
    if scratch.pts.is_empty() {
        return Vec::new();
    }
    scratch.pts.sort_unstable_by_key(|p| p.0);
    let pts = std::mem::take(&mut scratch.pts);

    let max_q_gap: i64 = 150; // contig 上相邻锚点间隔超过 150bp 则断开成新片段
    let max_d_jump: i64 = 20; // 相邻锚点 offset 突变超过 20bp 视为新段（大 indel/结构差异）
    let mut segs: Vec<ContigSegment> = Vec::new();
    let mut i = 0usize;
    while i < pts.len() {
        let mut j = i + 1;
        while j < pts.len() {
            let dq = i64::from(pts[j].0) - i64::from(pts[j - 1].0);
            let dd = (pts[j].2 - pts[j - 1].2).abs();
            if dq > max_q_gap || dd > max_d_jump {
                break;
            }
            j += 1;
        }
        // [i, j) 为一个连续段
        let q_lo = pts[i].0 as usize;
        let q_hi = (pts[j - 1].0 as usize + index_k).min(contig_len);
        if q_hi > q_lo {
            scratch.deltas.clear();
            for p in i..j {
                scratch.deltas.push(pts[p].2);
            }
            scratch.deltas.sort_unstable();
            let d_med = scratch.deltas[scratch.deltas.len() / 2];
            let l_lo_raw = q_lo as i64 + d_med;
            let l_hi_raw = q_hi as i64 + d_med;
            let l_lo = l_lo_raw.max(0) as usize;
            let l_hi = l_hi_raw.max(0) as usize;
            if l_hi > l_lo {
                let len = (q_hi - q_lo) as u32;
                let ctg_pos_fwd = locus_q_to_ctg_fwd(contig_len, q_lo, q_hi, !plus);
                segs.push(ContigSegment {
                    contig_idx: contig_idx as u32,
                    locus_idx: locus_idx as u32,
                    ctg_pos_fwd,
                    len,
                    minus: !plus,
                    locus_start: Some(l_lo as u32),
                    anchors: (j - i) as u32,
                    source: SegSource::Dna,
                });
            }
        }
        i = j;
    }
    scratch.pts = pts;
    segs
}

/// 只按 locus-unique 命中做基因归属投票（用于 read 招募；`map` 由调用方复用，调用后清空重填）。
pub fn locus_vote_for_seq(
    seq: &[u8],
    index: &LocusIndex,
    stride: usize,
    map: &mut FxHashMap<u32, u32>,
) {
    let k = index.k();
    if seq.len() < k {
        return;
    }
    for_each_canon_u64(seq, k, |off, canon, _| {
        if off % stride != 0 {
            return;
        }
        if let Some(lv) = index.lookup(canon) {
            *map.entry(lv.locus_idx as u32).or_insert(0) += 1;
        }
    });
}

/// 从投票 map 取 `(best_locus, v1, v2)`，满足阈值返回 `Some(best_locus)`。
pub fn pick_locus_by_votes(
    map: &FxHashMap<u32, u32>,
    min_votes: usize,
    margin: f64,
) -> Option<usize> {
    let mut best_l: u32 = u32::MAX;
    let mut v1 = 0u32;
    let mut v2 = 0u32;
    for (&l, &v) in map {
        if v > v1 || (v == v1 && l < best_l) {
            v2 = v1;
            v1 = v;
            best_l = l;
        } else if v > v2 {
            v2 = v;
        }
    }
    if v1 == 0 || (v1 as usize) < min_votes {
        return None;
    }
    if (v1 as f64) < margin * (v2 as f64) {
        return None;
    }
    Some(best_l as usize)
}

// ---------------------------------------------------------------------------
// 纯 Rust 6 帧蛋白锚点定位（AA k-mer 5-bit 编码，CSR 平铺排序表，二分查询零 per-key Vec）
// ---------------------------------------------------------------------------

const MAX_PROTEIN_HITS: usize = 256;

pub struct ProteinIndex {
    pub k: usize,
    /// 已按 `(code, payload)` 排序，只保留总出现次数 <= MAX_PROTEIN_HITS 的 AA k-mer
    entries: Vec<(u64, u64)>,
}

#[inline]
fn aa_letter_code(b: u8) -> u8 {
    match AA_LETTERS.iter().position(|&x| x == b) {
        Some(i) => i as u8,
        None => 31,
    }
}

impl ProteinIndex {
    pub fn build(catalog: &RefCatalog, k: usize) -> Self {
        assert!((2..=12).contains(&k));
        let mut counts: FxHashMap<u64, u32> = FxHashMap::default();
        for l in &catalog.loci {
            let aa: Vec<u8> = l.ref_protein.iter().map(|&b| aa_letter_code(b)).collect();
            let mut pos = 0usize;
            let mut run: u64 = 0;
            let mut valid = 0usize;
            let mask = (1u64 << (5 * k)) - 1;
            while pos < aa.len() {
                let a = aa[pos];
                if a >= 20 {
                    run = 0;
                    valid = 0;
                } else {
                    run = ((run << 5) | u64::from(a)) & mask;
                    valid += 1;
                    if valid >= k {
                        *counts.entry(run).or_insert(0) += 1;
                    }
                }
                pos += 1;
            }
        }
        let mut entries: Vec<(u64, u64)> = Vec::new();
        for (li, l) in catalog.loci.iter().enumerate() {
            let aa: Vec<u8> = l.ref_protein.iter().map(|&b| aa_letter_code(b)).collect();
            let mask = (1u64 << (5 * k)) - 1;
            let mut run: u64 = 0;
            let mut valid = 0usize;
            let mut aa_idx = 0usize;
            for &a in &aa {
                if a >= 20 {
                    run = 0;
                    valid = 0;
                } else {
                    run = ((run << 5) | u64::from(a)) & mask;
                    valid += 1;
                    if valid >= k {
                        if let Some(&c) = counts.get(&run) {
                            if (c as usize) <= MAX_PROTEIN_HITS {
                                let start_aa = aa_idx + 1 - k;
                                let payload = ((li as u64) << 32) | (start_aa as u64);
                                entries.push((run, payload));
                            }
                        }
                    }
                }
                aa_idx += 1;
            }
        }
        entries.sort_unstable();
        Self { k, entries }
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn query_range(&self, code: u64) -> &[(u64, u64)] {
        let lo = self.entries.partition_point(|x| x.0 < code);
        let hi = self.entries.partition_point(|x| x.0 <= code);
        &self.entries[lo..hi]
    }

    /// 6 帧蛋白锚点定位（只给 locus 粗归属与方向，不产出参考位置拉伸）。
    pub fn place_contig(
        &self,
        contig: &[u8],
        catalog: &RefCatalog,
        min_anchors_base: usize,
        margin: f64,
        scratch: &mut ProteinScratch,
    ) -> Option<(usize, bool, usize)> {
        if self.is_empty() || contig.len() < 3 * self.k {
            return None;
        }
        scratch.clear();
        scratch.rc.clear();
        revcomp_into(contig, &mut scratch.rc);
        let k = self.k;
        let clen = contig.len();

        for frame_idx in 0..6usize {
            let rev = frame_idx >= 3;
            let frame = frame_idx % 3;
            let dna: &[u8] = if rev { &scratch.rc } else { contig };
            // 逐帧收集 AA codes 与该 AA 首碱基在 dna 中的下标 o0（locus-oriented contig 的 q_off！）
            scratch.frame_codes.clear();
            scratch.frame_q0.clear();
            let mut pos = frame;
            while pos + 3 <= dna.len() {
                let a = codon_aa_index(&dna[pos..pos + 3]);
                // o0 在 rc 视图（rev=true）时：q_off 就是 o0（q = rc 下标）；
                // 正向（rev=false）时 q_off 也是 o0（plus 时 q = contig 下标）。统一为 o0！
                scratch.frame_codes.push(a as u8);
                scratch.frame_q0.push(pos as u32);
                pos += 3;
            }
            let n_codons = scratch.frame_codes.len();
            let mask = (1u64 << (5 * k)) - 1;
            let mut run: u64 = 0;
            let mut valid = 0usize;
            for ci in 0..n_codons {
                let a = scratch.frame_codes[ci];
                if a >= 20 {
                    run = 0;
                    valid = 0;
                    continue;
                }
                run = ((run << 5) | u64::from(a)) & mask;
                valid += 1;
                if valid >= k {
                    let o0 = scratch.frame_q0[ci + 1 - k];
                    for &(_, payload) in self.query_range(run) {
                        let locus_idx = (payload >> 32) as usize;
                        let aa_start_ref = (payload & 0xFFFF_FFFF) as usize;
                        if let Some(ref_lx) = catalog.loci[locus_idx].locus_nt_of_aa(aa_start_ref) {
                            let delta = i64::from(ref_lx as i64) - i64::from(o0);
                            let key = group_key(locus_idx as u32, !rev);
                            scratch.keys.push((key, delta));
                        }
                    }
                }
            }
            let _ = clen;
        }

        if scratch.keys.is_empty() {
            return None;
        }
        scratch.keys.sort_unstable();
        scratch.clusters.clear();
        let tol = 45i64;
        let mut i = 0usize;
        while i < scratch.keys.len() {
            let key = scratch.keys[i].0;
            let mut j = i;
            while j < scratch.keys.len() && scratch.keys[j].0 == key {
                j += 1;
            }
            let mut s = i;
            while s < j {
                let mut e = s + 1;
                while e < j && scratch.keys[e].1 - scratch.keys[e - 1].1 <= tol {
                    e += 1;
                }
                scratch.clusters.push((key, e - s));
                s = e;
            }
            i = j;
        }
        scratch.clusters.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
        let best = scratch.clusters[0];
        let second = scratch.clusters.get(1).map(|c| c.1).unwrap_or(0);
        let min_need = min_anchors_base.max(self.k + 3);
        if best.1 < min_need || (best.1 as f64) < margin * (second as f64) {
            return None;
        }
        let locus_idx = (best.0 >> 1) as usize;
        let minus = best.0 & 1 == 0; // key 中存的 plus = !rev → bit=1 表示 plus
        Some((locus_idx, minus, best.1))
    }
}

pub struct ProteinScratch {
    rc: Vec<u8>,
    frame_codes: Vec<u8>,
    frame_q0: Vec<u32>,
    keys: Vec<(u64, i64)>,
    clusters: Vec<(u64, usize)>,
}

impl ProteinScratch {
    pub fn new() -> Self {
        Self {
            rc: Vec::new(),
            frame_codes: Vec::new(),
            frame_q0: Vec::new(),
            keys: Vec::new(),
            clusters: Vec::new(),
        }
    }

    fn clear(&mut self) {
        self.keys.clear();
        self.clusters.clear();
    }
}

// 供覆盖/identity 统计使用的小工具：将序列投到指定 locus 的外显子序列上（locus 内唯一精确 k-mer 表）。
pub fn locus_self_exact_map(locus_seq: &[u8], k: usize) -> FxHashMap<u64, (u32, bool)> {
    // 单 locus 内 k-mer → (pos, fwd_is_canon)，同 locus 内重复位置标记为不可用（pos = u32::MAX）
    let mut m: FxHashMap<u64, (u32, bool)> = FxHashMap::default();
    for_each_canon_u64(locus_seq, k, |pos, canon, fwd| match m.get_mut(&canon) {
        None => {
            m.insert(canon, (pos as u32, fwd));
        }
        Some(v) => {
            if v.0 != pos as u32 {
                v.0 = u32::MAX;
            }
        }
    });
    m
}

pub fn map_exact_pos_lookup(m: &FxHashMap<u64, (u32, bool)>, canon: u64) -> Option<(u32, bool)> {
    m.get(&canon).and_then(|&(p, f)| if p != u32::MAX { Some((p, f)) } else { None })
}


#[cfg(test)]
mod tests {
    use super::*;
    use crate::guided::kmer2::{canonical_of_slice, revcomp};
    use crate::guided::reference::{RefCatalog, RefLocus};

    fn rand_dna(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let mut out = Vec::with_capacity(len);
        for _ in 0..len {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            out.push(b"ACGT"[(x >> 32) as usize % 4]);
        }
        out
    }

    #[test]
    fn locus_index_three_states() {
        let k = 21;
        let base_a = rand_dna(k, 11);
        let base_b = rand_dna(k, 22);
        let base_s = rand_dna(k, 33);

        // locus0: A 两次（中间隔 10 个 N），B 一次，S 一次；locus1: S 一次
        let mut l0 = Vec::new();
        l0.extend_from_slice(&base_a);
        l0.extend_from_slice(b"NNNNNNNNNN");
        l0.extend_from_slice(&base_a);
        l0.extend_from_slice(b"NNNNNNNNNN");
        l0.extend_from_slice(&base_b);
        l0.extend_from_slice(b"NNNNNNNNNN");
        l0.extend_from_slice(&base_s);

        let mut l1 = Vec::new();
        l1.extend_from_slice(&base_s);

        let segs: Vec<(&[u8], usize, Option<usize>)> = vec![(&l0, 0, Some(0)), (&l1, 1, Some(0))];
        let idx = LocusIndex::build_from_slices(&segs, k);

        // A 在 locus0 内出现两次 → 投 locus0 票，但无精确坐标
        let va = idx.lookup(canonical_of_slice(&base_a).unwrap()).unwrap();
        assert_eq!(va.locus_idx, 0);
        assert!(va.exact.is_none());

        // B 只出现一次 → 精确位置 62 (21 + 10 + 21 + 10 = 62)
        let vb = idx.lookup(canonical_of_slice(&base_b).unwrap()).unwrap();
        assert_eq!(vb.locus_idx, 0);
        assert_eq!(vb.exact.map(|x| x.0), Some(62));

        // S 跨两个 locus → 不入唯一索引
        assert!(idx.lookup(canonical_of_slice(&base_s).unwrap()).is_none());
    }

    #[test]
    fn dna_place_reverse_strand_and_margin_and_indel() {
        let ref0 = rand_dna(800, 101);
        let ref1 = rand_dna(800, 202);
        let segs: Vec<(&[u8], usize, Option<usize>)> = vec![(&ref0, 0, Some(0)), (&ref1, 1, Some(0))];
        let idx = LocusIndex::build_from_slices(&segs, 21);

        // 1. locus0 子串的反向互补 contig（minus=true）
        let sub = &ref0[100..400];
        let ctg = revcomp(sub);
        let mut sc = AnchorScratch::new();
        let placed = dna_place_contig(0, &ctg, &idx, 2, 2.0, 200, &mut sc);
        assert!(!placed.is_empty());
        for s in &placed {
            assert_eq!(s.locus_idx, 0);
            assert!(s.minus, "反向 contig 片段应标 minus=true");
            // 片段按 locus 方向取出的序列应与 ref0 对应区间高度一致
            let s0 = s.locus_start.unwrap() as usize;
            let bytes = s.oriented_bytes(&ctg);
            let expect = &ref0[s0..s0 + bytes.len()];
            assert_eq!(bytes, expect);
        }

        // 2. 旁系一半一半 contig → margin=2.0 拒绝
        let mut chimeric = ref0[50..300].to_vec();
        chimeric.extend_from_slice(&ref1[50..300]);
        assert!(dna_place_contig(1, &chimeric, &idx, 2, 2.0, 200, &mut sc).is_empty());

        // 3. 中间插入 30bp（> max_d_jump=20）→ 分成两段且后段 locus 位置反映偏移跳变
        let mut ins = ref0[100..300].to_vec();
        ins.extend_from_slice(&rand_dna(30, 999));
        ins.extend_from_slice(&ref0[300..550]);
        let placed2 = dna_place_contig(2, &ins, &idx, 2, 2.0, 200, &mut sc);
        assert!(placed2.len() >= 2, "大插入应触发分段: {} 段", placed2.len());
        let s_last = placed2.last().unwrap();
        let ctg_end_q = if s_last.minus { ctg.len() } else { ins.len() };
        let _ = ctg_end_q;
        // 后段 locus 范围应落在 [380..600] 一带（原 ref0[300..550] 映射）
        assert!(s_last.locus_start.unwrap() >= 270 && s_last.locus_start.unwrap() <= 340);
    }

    #[test]
    fn protein_rescues_synonymous_mutation() {
        // 构造 60 个 AA 的非重复随机蛋白序列，参考 DNA 随机选密码子，样本 DNA 全部换同义密码子。
        // 同义密码子表（每个 AA 的所有同义密码子）
        const SYN: [&[&str]; 20] = [
            &["GCT", "GCC", "GCA", "GCG"], // A
            &["TGT", "TGC"],                 // C
            &["GAT", "GAC"],                 // D
            &["GAA", "GAG"],                 // E
            &["TTT", "TTC"],                 // F
            &["GGT", "GGC", "GGA", "GGG"], // G
            &["CAT", "CAC"],                 // H
            &["ATT", "ATC", "ATA"],         // I
            &["AAA", "AAG"],                 // K
            &["TTA", "TTG", "CTT", "CTC", "CTA", "CTG"], // L
            &["ATG"],                       // M
            &["AAT", "AAC"],                 // N
            &["CCT", "CCC", "CCA", "CCG"], // P
            &["CAA", "CAG"],                 // Q
            &["CGT", "CGC", "CGA", "CGG", "AGA", "AGG"], // R
            &["TCT", "TCC", "TCA", "TCG", "AGT", "AGC"], // S
            &["ACT", "ACC", "ACA", "ACG"], // T
            &["GTT", "GTC", "GTA", "GTG"], // V
            &["TGG"],                       // W
            &["TAT", "TAC"],                 // Y
        ];
        let mut aa_seq: Vec<u8> = Vec::new();
        let mut ref_dna: Vec<u8> = Vec::new();
        let mut sample_dna: Vec<u8> = Vec::new();
        let mut st = 7u64;
        let mut next_rnd = || {
            st ^= st << 13;
            st ^= st >> 7;
            st ^= st << 17;
            st
        };
        for i in 0..60usize {
            // 保证不重复相邻 motif：伪随机选 AA（M/W 单密码子也能靠其他位点提供 AA k-mer）
            let ai = (next_rnd() % 20) as usize;
            aa_seq.push(AA_LETTERS[ai]);
            let opts = SYN[ai];
            let r1 = (next_rnd() as usize) % opts.len();
            let mut r2 = (next_rnd() as usize) % opts.len();
            if r2 == r1 && opts.len() > 1 {
                r2 = (r1 + 1) % opts.len();
            }
            ref_dna.extend_from_slice(opts[r1].as_bytes());
            sample_dna.extend_from_slice(opts[r2].as_bytes());
            let _ = i;
        }
        let locus = RefLocus {
            id: "P1".to_string(),
            exonic_seq: ref_dna.clone(),
            exon_ranges: vec![(0, ref_dna.len())],
            junc_spans: Vec::new(), ann_exon_adj: Vec::new(),
            ref_protein: aa_seq.clone(),
            protein_seg_aa: vec![(0, aa_seq.len())],
            protein_seg_nt0: vec![0],
        };
        let catalog = RefCatalog { loci: vec![locus], junc_arena: Vec::new(), is_genome: true };
        let pidx = ProteinIndex::build(&catalog, 5);
        let mut psc = ProteinScratch::new();
        let placed = pidx.place_contig(&sample_dna, &catalog, 2, 2.0, &mut psc);
        assert!(placed.is_some(), "同义突变后蛋白锚点应仍定位到原基因");
        let (li, minus, _) = placed.unwrap();
        assert_eq!(li, 0);
        assert!(!minus);
        // 反向互补的同义序列也应能定位且 minus=true
        let rc_sample = revcomp(&sample_dna);
        let placed_rc = pidx.place_contig(&rc_sample, &catalog, 2, 2.0, &mut psc);
        assert!(placed_rc.is_some());
        assert_eq!(placed_rc.unwrap().1, true, "反向互补 contig 蛋白定位 minus 应为 true");
    }

    #[test]
    fn vote_pick_thresholds() {
        let mut m = FxHashMap::default();
        m.insert(3u32, 10u32);
        m.insert(5u32, 4u32);
        assert_eq!(pick_locus_by_votes(&m, 3, 2.0), Some(3));
        assert_eq!(pick_locus_by_votes(&m, 3, 3.0), None); // 10 < 3*4
        m.clear();
        m.insert(1u32, 2u32);
        assert_eq!(pick_locus_by_votes(&m, 3, 2.0), None); // 未达 min_votes
    }
}
