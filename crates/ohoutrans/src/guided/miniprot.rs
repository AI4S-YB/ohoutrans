//! miniprot 拼接收纳通道（第三通道，默认开启，唯一外部工具依赖）。
//!
//! 调用方向（对齐 reseq2gene `spliced.rs` 实测）：
//! - target（miniprot 位置参数 1）= **未摆放 contig 的核酸 FASTA**（记录名 `N{contig_idx}`）；
//! - query（位置参数 2）= **参考基因拼接蛋白 FASTA**（记录名 `G{locus_idx}`）；
//! - 命令：`miniprot -t <cpu> -G <max_intron> target.fna query.faa`（miniprot 0.18 默认输出 `cs:Z`/`AS:i:`）。
//!
//! `cs` 合同（miniprot 0.18-r281）：
//! - `:n` 为 n 个匹配密码子：target 前进 `3n` 碱基、query 前进 `n` 个氨基酸（n 不是碱基数！）；
//! - `*` 后 lowercase 段长 `tl`、uppercase 段长 `ul`：target +`tl`；`ul==1` 时 query +1（`tl != 3` 断块但 aa 仍可信），
//!   `ul != 1` 断块且此后 `aa_known=false`（单调不回勾）；
//! - `+`/`-`：断块，target +`tl`、query +`ul`；若 `ul > 1` 或（`ul == 0 && tl % 3 != 0`）则此后 `aa_known=false`；
//! - `~gt298ag`：内含子（2 小写 donor + 数字 n + 2 小写 acceptor），target +`n`、query 不动，强制断块；
//! - 未知 token：断块且 `known=false`。
//!
//! 坐标换算：反链 PAF 的 `cs` 游标在记录视图（rc）坐标系推进，起点为 `view0 = tlen - tend`（`tstart/tend`
//! 只是前向包围盒）；query 的 `qs` 在蛋白上沿 N→C 升序。设 run 起点视图坐标 `view_lo`、contig 前向区间 `[f_lo, f_hi)`：
//! - `r.minus == false`：视图正向即 contig 前向，`f_lo = view_lo, f_hi = view_lo + len`；AA `s0`（偏移 `d = s0 - run.aa0`）
//!   对应 contig 前向起点 `t0 = f_lo + 3*d`，片段 `contig[t0..t0+len]` 正向即为转录方向（`minus=false`）。
//! - `r.minus == true`：视图正向对应 contig 前向递减；视图位置 `v` 的前向碱基下标为 `tlen - 1 - v`。run 起点
//!   `view_lo` 的前向坐标为 `f_hi - 1`（`f_hi = tlen - view_lo`），故 AA `s0`（偏移 `d`）的 `len` 长片段在 contig
//!   前向上的左端坐标为 `t0 = f_hi - 3*d - len`，取 `revcomp(contig[t0..t0+len])` 即得转录方向序列（`minus=true`）。

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use rustc_hash::{FxHashMap, FxHashSet};

use ohoutrans_common::error::CommonError;

use super::anchors::{ContigSegment, SegSource};
use super::reference::{RefCatalog, SeqList};

pub fn resolve_miniprot(bin: &str) -> Option<PathBuf> {
    let pb = Path::new(bin);
    if pb.parent().map(|p| !p.as_os_str().is_empty()).unwrap_or(false) {
        return if pb.is_file() { Some(pb.to_path_buf()) } else { None };
    }
    let path = std::env::var_os("PATH").unwrap_or_default();
    for dir in std::env::split_paths(&path) {
        let cand = dir.join(bin);
        if cand.is_file() {
            return Some(cand);
        }
    }
    None
}

#[derive(Debug, Clone)]
pub struct PafRec {
    pub qname: String,
    pub qs: i64,
    pub qe: i64,
    pub minus: bool,
    pub tname: String,
    pub tlen: i64,
    pub tstart: i64,
    pub tend: i64,
    pub score: i64,
    pub cs: Option<String>,
}

pub fn parse_paf(text: &str) -> Result<Vec<PafRec>, CommonError> {
    let mut out = Vec::new();
    for line in text.lines() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 12 {
            return Err(CommonError::Parse(format!("miniprot PAF 行不足 12 列: {line}")));
        }
        let num = |idx: usize, what: &str| -> Result<i64, CommonError> {
            f[idx]
                .parse::<i64>()
                .map_err(|_| CommonError::Parse(format!("PAF {what} 数值解析失败: {line}")))
        };
        let qs = num(2, "qs")?;
        let qe = num(3, "qe")?;
        let tlen = num(6, "tlen")?;
        let tstart = num(7, "tstart")?;
        let tend = num(8, "tend")?;
        if qs > qe || tstart > tend || qs < 0 || tstart < 0 {
            return Err(CommonError::Parse(format!("PAF 坐标区间非法: {line}")));
        }
        let mut cs = None;
        let mut score = 0i64;
        for tag in &f[12..] {
            if let Some(v) = tag.strip_prefix("cs:Z:") {
                cs = Some(v.to_string());
            } else if let Some(v) = tag.strip_prefix("AS:i:") {
                score = v
                    .parse::<i64>()
                    .map_err(|_| CommonError::Parse(format!("PAF AS:i 非法: {v}")))?;
            }
        }
        out.push(PafRec {
            qname: f[0].to_string(),
            qs,
            qe,
            minus: f[4] == "-",
            tname: f[5].to_string(),
            tlen,
            tstart,
            tend,
            score,
            cs,
        });
    }
    Ok(out)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CsRun {
    pub view_lo: i64,
    pub len: i64,
    pub aa0: i64,
    pub aa_end: i64,
    pub aa_known: bool,
}

struct CsCursor<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> CsCursor<'a> {
    fn digits(&mut self) -> i64 {
        let st = self.i;
        while self.i < self.b.len() && self.b[self.i].is_ascii_digit() {
            self.i += 1;
        }
        std::str::from_utf8(&self.b[st..self.i])
            .ok()
            .and_then(|s| s.parse::<i64>().ok())
            .unwrap_or(0)
    }

    fn count_while(&mut self, pred: fn(u8) -> bool) -> i64 {
        let st = self.i;
        while self.i < self.b.len() && pred(self.b[self.i]) {
            self.i += 1;
        }
        (self.i - st) as i64
    }
}

#[allow(unused_assignments)] // close_run! 宏统一收尾后紧跟新分支打开或函数返回
pub fn cs_runs(cs: &str, qs: i64, view0: i64) -> Vec<CsRun> {
    let mut cur = CsCursor { b: cs.as_bytes(), i: 0 };
    let mut runs: Vec<CsRun> = Vec::new();
    let mut tcur = view0;
    let mut aa = qs;
    let mut open = false;
    let mut open_lo = view0;
    let mut open_aa0 = qs;
    let mut open_known = true;
    let mut known = true;

    macro_rules! close_run {
        () => {
            if open {
                runs.push(CsRun {
                    view_lo: open_lo,
                    len: tcur - open_lo,
                    aa0: open_aa0,
                    aa_end: aa,
                    aa_known: open_known,
                });
                open = false;
            }
        };
    }

    while cur.i < cur.b.len() {
        let op = cur.b[cur.i];
        cur.i += 1;
        match op {
            b':' => {
                let n = cur.digits();
                if !open {
                    open = true;
                    open_lo = tcur;
                    open_aa0 = aa;
                    open_known = known;
                }
                tcur += 3 * n;
                aa += n;
            }
            b'*' => {
                let tl = cur.count_while(|b| b.is_ascii_lowercase());
                let ul = cur.count_while(|b| b.is_ascii_uppercase());
                if !open {
                    open = true;
                    open_lo = tcur;
                    open_aa0 = aa;
                    open_known = known;
                }
                tcur += tl;
                if ul == 1 {
                    aa += 1;
                    if tl != 3 {
                        close_run!();
                    }
                } else {
                    aa += ul;
                    open_known = false;
                    close_run!();
                    known = false;
                }
            }
            b'+' | b'-' => {
                let tl = cur.count_while(|b| b.is_ascii_lowercase());
                let ul = cur.count_while(|b| b.is_ascii_uppercase());
                close_run!();
                tcur += tl;
                aa += ul;
                if ul > 1 || (ul == 0 && tl % 3 != 0) {
                    known = false;
                }
            }
            b'~' => {
                let _donor = cur.count_while(|b| b.is_ascii_lowercase());
                let n = cur.digits();
                let _acceptor = cur.count_while(|b| b.is_ascii_lowercase());
                close_run!();
                tcur += n;
            }
            _ => {
                close_run!();
                known = false;
            }
        }
    }
    close_run!();
    runs
}

pub struct MiniprotParams {
    pub bin: PathBuf,
    pub cpu: usize,
    pub min_contig: usize,
    pub min_block: usize,
    pub max_intron: i64,
    pub keep_frac: f64,
}

#[derive(Debug, Default, Clone, Copy)]
pub struct MiniprotRunStats {
    pub n_queries: usize,
    pub n_target_contigs: usize,
    pub n_paf_records: usize,
    pub n_no_cs: usize,
    pub n_pieces: usize,
    pub n_rescued_contigs: usize,
}

pub fn run_miniprot_channel(
    catalog: &RefCatalog,
    contigs: &SeqList,
    placed: &[bool],
    p: &MiniprotParams,
    work_dir: &Path,
    no_cleanup: bool,
) -> Result<(Vec<ContigSegment>, MiniprotRunStats), CommonError> {
    // 默认采用宽松次级输出参数（与 Stage 4b 宽松轨一致）：miniprot 默认 -p 0.7 / --outs=0.99 是「按查询蛋白跨全靶标池
    // 取最高分再卡比例」，在大批未定位 contig 靶标上会系统压制跨属正交命中（实测 21,751 靶标仅 2,648 有 PAF，放宽后 5,151）；
    // 每个 contig 内部的旁系位点比例过滤由下游 pieces_from_records 的 keep_frac 按 contig 自身最佳分精确完成。
    let extra: &[&str] = &["-p", "0.2", "-N", "100", "--outs=0.2", "--outc=0.05"];
    let (pieces, _recs, stats) = run_miniprot_with_extra(catalog, contigs, placed, p, extra, work_dir, no_cleanup)?;
    Ok((pieces, stats))
}

/// 带额外 miniprot CLI 选项的运行入口（供救援通道放宽次级比对输出），并同时返回解析后的 PAF 记录供路径/块使用。
/// `extra_args` 原样透传给 miniprot（注意 `run_miniprot_channel` 默认传入宽松次级输出参数，本函数传空切片则为纯 miniprot 默认参数）。
#[allow(clippy::too_many_arguments)]
pub fn run_miniprot_with_extra(
    catalog: &RefCatalog,
    contigs: &SeqList,
    placed: &[bool],
    p: &MiniprotParams,
    extra_args: &[&str],
    work_dir: &Path,
    no_cleanup: bool,
) -> Result<(Vec<ContigSegment>, Vec<PafRec>, MiniprotRunStats), CommonError> {
    fs::create_dir_all(work_dir)?;
    let paf_path = work_dir.join("miniprot.paf");
    let todo: Vec<usize> = (0..contigs.len())
        .filter(|&ci| !placed.get(ci).copied().unwrap_or(false) && contigs.get(ci).len() >= p.min_contig)
        .collect();
    // miniprot query 要求 >=30 aa 的参考蛋白
    let query_loci: Vec<usize> = (0..catalog.loci.len())
        .filter(|&li| {
            let l = &catalog.loci[li];
            l.ref_protein.len() >= 30 && !l.protein_seg_aa.is_empty()
        })
        .collect();

    let mut stats = MiniprotRunStats {
        n_queries: query_loci.len(),
        n_target_contigs: todo.len(),
        ..MiniprotRunStats::default()
    };

    if todo.is_empty() || query_loci.is_empty() {
        fs::write(&paf_path, b"")?;
        return Ok((Vec::new(), Vec::new(), stats));
    }

    let target_fna = work_dir.join("miniprot_target.fna");
    let query_faa = work_dir.join("miniprot_query.faa");
    {
        let mut tb = Vec::with_capacity(todo.iter().map(|&i| contigs.get(i).len() + 16).sum());
        for &ci in &todo {
            tb.extend_from_slice(format!(">N{ci}\n").as_bytes());
            tb.extend_from_slice(contigs.get(ci));
            tb.push(b'\n');
        }
        fs::write(&target_fna, &tb)?;

        let mut qb = Vec::with_capacity(query_loci.iter().map(|&i| catalog.loci[i].ref_protein.len() + 16).sum());
        for &li in &query_loci {
            qb.extend_from_slice(format!(">G{li}\n").as_bytes());
            qb.extend_from_slice(&catalog.loci[li].ref_protein);
            qb.push(b'\n');
        }
        fs::write(&query_faa, &qb)?;
    }

    let out = Command::new(&p.bin)
        .arg("-t")
        .arg(p.cpu.max(1).to_string())
        .arg("-G")
        .arg(p.max_intron.to_string())
        .args(extra_args.iter())
        .arg(&target_fna)
        .arg(&query_faa)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .output()
        .map_err(|e| CommonError::Parse(format!("miniprot 启动失败 ({}): {e}", p.bin.display())))?;

    fs::write(&paf_path, &out.stdout)?;
    if !no_cleanup {
        let _ = fs::remove_file(&target_fna);
        let _ = fs::remove_file(&query_faa);
    }

    if !out.status.success() {
        let err = String::from_utf8_lossy(&out.stderr);
        return Err(CommonError::Parse(format!(
            "miniprot 退出码非零 ({:?}): {}",
            out.status.code(),
            err.lines().last().unwrap_or("无 stderr")
        )));
    }

    let paf_text = String::from_utf8_lossy(&out.stdout);
    let recs = parse_paf(&paf_text)?;
    stats.n_paf_records = recs.len();

    let segs = pieces_from_records(catalog, contigs, &todo, &recs, p.keep_frac, p.min_block, &mut stats);
    Ok((segs, recs, stats))
}

fn pieces_from_records(
    catalog: &RefCatalog,
    contigs: &SeqList,
    todo: &[usize],
    recs: &[PafRec],
    keep_frac: f64,
    min_block: usize,
    stats: &mut MiniprotRunStats,
) -> Vec<ContigSegment> {
    let todo_set: FxHashSet<usize> = todo.iter().copied().collect();
    let mut best_as: FxHashMap<usize, i64> = FxHashMap::default();
    for r in recs {
        let Some(ci) = parse_target_name(&r.tname) else { continue };
        if !todo_set.contains(&ci) {
            continue;
        }
        let e = best_as.entry(ci).or_insert(0);
        if r.score > *e {
            *e = r.score;
        }
    }

    let mut segs: Vec<ContigSegment> = Vec::new();
    let mut rescued: FxHashSet<usize> = FxHashSet::default();

    for r in recs {
        let Some(li) = r.qname.strip_prefix('G').and_then(|s| s.parse::<usize>().ok()) else { continue };
        let Some(ci) = parse_target_name(&r.tname) else { continue };
        if li >= catalog.loci.len() || !todo_set.contains(&ci) {
            continue;
        }
        let max_aa_q = catalog.loci[li].protein_seg_aa.last().map(|x| x.1).unwrap_or(0);
        if r.qe as usize > max_aa_q {
            continue; // query 坐标越界保守跳过
        }
        let contig = contigs.get(ci);
        let clen = contig.len() as i64;
        if r.tlen != clen {
            // tname/tlen 应与输入 target 一致；不一致保守跳过防错位
            continue;
        }
        let best = best_as.get(&ci).copied().unwrap_or(r.score);
        if r.score > 0 && (r.score as f64) < (best as f64) * keep_frac {
            continue;
        }
        let Some(cs) = r.cs.as_deref() else {
            stats.n_no_cs += 1;
            continue;
        };
        let locus = &catalog.loci[li];
        let view0 = if r.minus { r.tlen - r.tend } else { r.tstart };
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
                let len = (3 * (s1 - s0)) as usize;
                // 段首碱基在 contig 前向上的坐标区间 [t0, t0+len)
                let t0 = if !r.minus {
                    f_lo + 3 * (s0 - run.aa0)
                } else {
                    f_hi - 3 * (s0 - run.aa0) - len as i64
                };
                let t1 = t0 + len as i64;
                if t0 < f_lo || t1 > f_hi || t0 < 0 || t1 > clen {
                    continue;
                }
                if locus_lo < 0 || locus_lo + len as i64 > locus.exonic_len() as i64 {
                    continue;
                }
                segs.push(ContigSegment {
                    contig_idx: ci as u32,
                    locus_idx: li as u32,
                    ctg_pos_fwd: t0 as u32,
                    len: len as u32,
                    minus: r.minus,
                    locus_start: Some(locus_lo as u32),
                    anchors: ((len / 3).max(1)) as u32,
                    source: SegSource::Miniprot,
                });
                rescued.insert(ci);
            }
        }
    }
    stats.n_pieces = segs.len();
    stats.n_rescued_contigs = rescued.len();
    segs.sort_by_key(|s| (s.locus_idx, s.contig_idx, s.ctg_pos_fwd));
    segs
}

fn parse_target_name(name: &str) -> Option<usize> {
    name.strip_prefix('N')?.parse::<usize>().ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::guided::reference::{RefCatalog, RefLocus};

    #[test]
    fn cs_contract_plain_sub_intron_indel_frameshift() {
        // 纯匹配 :300:120 → 一个连续 run：target 1260bp、aa 420
        let r = cs_runs(":300:120", 0, 2000);
        assert_eq!(r.len(), 1);
        assert_eq!((r[0].view_lo, r[0].len, r[0].aa0, r[0].aa_end), (2000, 1260, 0, 420));
        assert!(r[0].aa_known);

        // 正常密码子替换 *gctA（3 小写 + 1 大写）不断块
        let r2 = cs_runs(":10*gctA:5", 0, 0);
        assert_eq!(r2.len(), 1);
        assert_eq!((r2[0].len, r2[0].aa_end), (16 * 3, 16));
        assert!(r2[0].aa_known);

        // 内含子 ~gt300ag 断块且 target 跳过 300bp，aa 不断
        let r3 = cs_runs(":5~gt300ag:5", 10, 100);
        assert_eq!(r3.len(), 2);
        assert_eq!((r3[0].view_lo, r3[0].len, r3[0].aa0, r3[0].aa_end), (100, 15, 10, 15));
        assert_eq!((r3[1].view_lo, r3[1].len, r3[1].aa0, r3[1].aa_end), (100 + 315, 15, 15, 20));

        // 非 3 整除删除 -cc 后 aa_known 永久 false
        let r4 = cs_runs(":4-cc:4", 0, 0);
        assert_eq!(r4.len(), 2);
        assert!(r4[0].aa_known);
        assert!(!r4[1].aa_known);
    }

    #[test]
    fn minus_strand_piece_coordinates_exact() {
        // 构造 locus 序列（编码区 AA 序列位置与 exonic 直接对应），contig = revcomp(locus[L0..L0+120])
        let locus_ex = super::super::kmer2::revcomp(b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"); // 48nt 占位，下面用真实 300nt
        let _ = locus_ex;
        let mut ex = Vec::new();
        for i in 0..120u32 {
            ex.push(b"ACGT"[(i % 4) as usize]);
        }
        // 用更复杂非周期序列避免低复杂度
        let mut ex2 = Vec::new();
        for i in 0..300u32 {
            ex2.push(b"ACGT"[((i * 7 + i / 3) % 4) as usize]);
        }
        let l0 = 30usize;
        let slice = &ex2[l0..l0 + 120];
        let contig_bytes = super::super::kmer2::revcomp(slice); // minus 链 contig，前向左端对应 locus[L0+119]
        let clen = contig_bytes.len() as i64; // 120

        // 构造 PAF：query AA [10..50)（40 aa = 120nt）对齐到 contig minus 全段 [0..120)，tstart=0, tend=120 → view0 = tlen - tend = 0
        let contigs = SeqList::new();
        let mut contigs_mut = contigs;
        contigs_mut.push(&contig_bytes);

        let locus = RefLocus {
            id: "L0".to_string(),
            exonic_seq: ex2.clone(),
            exon_ranges: vec![(0, ex2.len())],
            junc_spans: Vec::new(), ann_exon_adj: Vec::new(),
            ref_protein: Vec::new(),
            // 令 AA 10 对应 locus 坐标 l0：段首 AA=0 对应 nt0 = l0 - 3*10
            protein_seg_aa: vec![(0, 100)],
            protein_seg_nt0: vec![l0 - 30],
        };
        let catalog = RefCatalog { loci: vec![locus], junc_arena: Vec::new(), is_genome: true };

        // PAF 手工行：qname=G0, qlen=100, qs=10, qe=50, strand=-, tname=N0, tlen=120, tstart=0, tend=120
        let line = format!(
            "G0\t100\t10\t50\t-\tN0\t{clen}\t0\t120\t120\t120\t60\tAS:i:100\tcs:Z::40\n"
        );
        let recs = parse_paf(&line).unwrap();
        let mut stats = MiniprotRunStats::default();
        let p = pieces_from_records(&catalog, &contigs_mut, &[0], &recs, 0.5, 24, &mut stats);
        assert_eq!(p.len(), 1, "minus 整段 cs 应恰好产 1 个 piece");
        let seg = &p[0];
        assert_eq!(seg.locus_start, Some(l0 as u32));
        assert_eq!(seg.len, 120);
        assert!(seg.minus);
        assert_eq!(seg.ctg_pos_fwd, 0);
        assert_eq!(seg.oriented_bytes(&contig_bytes), slice);

        // 子段：cs 拆成 :10:30，取第二块（对应 query AA [20..50)，locus_lo = l0 + 30）
        // :10 → run1 view_lo=0,len=30,aa=[10,20)；:30 → 合并？两个 ':' 会合并成同一 run，故中间插 intron 断开
        let line2 = format!(
            "G0\t100\t10\t50\t-\tN0\t{clen}\t0\t120\t120\t120\t60\tAS:i:100\tcs:Z::10~gt6ag:30\n"
        );
        // 注意含 ~gt6ag 时第二段 target 前进了 6bp → 几何不是完整 120bp，该测试改用纯 run 子区间检查
        let _ = line2;
        // 直接测 cs_runs 子段 t0 公式：构造 run { view_lo: 30, len: 90, aa0: 10+10=20, aa_end: 50 }，run.aa0 起点 query AA=20（locus l0+30）
        // 手工构造 PAF 使 cs = ~gt0ag 空内含子断开 -> 用 ~gt0ag:30 前缀 :10 分离：
        // cs: ":10~gt0ag:30" → run1 aa[10,20] target len 30；run2 aa[20,50] target len 90，view_lo = 0 + 30 + 0 = 30。
        // 但 run2 view_lo=30 对应 contig 前向 t 区间 [120-(30+90), 120-30) = [0, 90)，反推 locus 应为 [l0, l0+90) 而非 [l0+30, ...]？
        // 验证：run1 对应 query AA[10..20)（locus [l0..l0+30)）应对齐到 contig 高端 [90..120)（view 0..30 → 前向 120-(0+30)=90..120）！
        // run2 视图起点 view_lo = 0 + 30 + 0 = 30（忽略 0bp 内含子），前向区间 = [120-(30+90), 120-30) = [0,90) ✓！
        let line3 = format!(
            "G0\t100\t10\t50\t-\tN0\t{clen}\t0\t120\t120\t120\t60\tAS:i:100\tcs:Z::10~gt0ag:30\n"
        );
        let recs3 = parse_paf(&line3).unwrap();
        let mut stats3 = MiniprotRunStats::default();
        let p3 = pieces_from_records(&catalog, &contigs_mut, &[0], &recs3, 0.5, 24, &mut stats3);
        assert_eq!(p3.len(), 2, "两个 cs run 应各自产 1 piece: {p3:?}");
        let a = p3.iter().find(|s| s.locus_start == Some(l0 as u32)).unwrap();
        let b = p3.iter().find(|s| s.locus_start == Some((l0 + 30) as u32)).unwrap();
        assert_eq!(a.oriented_bytes(&contig_bytes), &ex2[l0..l0 + 30]);
        assert_eq!(b.oriented_bytes(&contig_bytes), &ex2[l0 + 30..l0 + 120]);
    }

    #[test]
    fn real_miniprot_end_to_end_if_available() {
        // 找 PATH 中 miniprot（测试运行时可把本机含 miniprot 0.18 的目录加入 PATH）
        let Some(bin) = resolve_miniprot("miniprot") else {
            eprintln!("miniprot not found in PATH; skip real-miniprot integration test");
            return;
        };
        // 构造 80aa 蛋白与含 2 个 SNP 的样本 contig
        let aa = b"MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVKLVNEVTEFAKTCVADESAENCDKSLHTLFGDKLCTVATLRETYGDCDKSLQHQCVNQECQGKGECQNSWQKCRQCKQAQQKCAKAAAKA";
        let aa80 = &aa[..80];
        let aa_len = aa80.len();
        let mut ref_dna = Vec::with_capacity(aa_len * 3);
        for &letter in aa80 {
            // 取首个以该 AA 开头密码子
            let mut codon = None;
            for b0 in [b'A', b'C', b'G', b'T'] {
                for b1 in [b'A', b'C', b'G', b'T'] {
                    for b2 in [b'A', b'C', b'G', b'T'] {
                        let c = [b0, b1, b2];
                        if super::super::reference::codon_aa_index(&c) ==
                            super::super::reference::AA_LETTERS.iter().position(|&x| x == letter).unwrap()
                        {
                            codon = Some(c);
                            break;
                        }
                    }
                }
            }
            ref_dna.extend_from_slice(&codon.unwrap());
        }
        let mut sample_contig = ref_dna.clone();
        sample_contig[5] = if sample_contig[5] == b'A' { b'G' } else { b'A' };
        sample_contig[80] = if sample_contig[80] == b'C' { b'T' } else { b'C' };

        let locus = RefLocus {
            id: "Prot0".to_string(),
            exonic_seq: ref_dna,
            exon_ranges: vec![(0, aa_len * 3)],
            junc_spans: Vec::new(), ann_exon_adj: Vec::new(),
            ref_protein: aa80.to_vec(),
            protein_seg_aa: vec![(0, aa_len)],
            protein_seg_nt0: vec![0],
        };
        let catalog = RefCatalog { loci: vec![locus], junc_arena: Vec::new(), is_genome: true };
        let mut contigs = SeqList::new();
        contigs.push(&sample_contig);
        let tmp = std::env::temp_dir().join(format!("ohoutrans-miniprot-test-{}", std::process::id()));
        let _ = fs::create_dir_all(&tmp);
        let params = MiniprotParams {
            bin,
            cpu: 2,
            min_contig: 100,
            min_block: 24,
            max_intron: 200_000,
            keep_frac: 0.5,
        };
        let (segs, st) = run_miniprot_channel(&catalog, &contigs, &[false], &params, &tmp, false).unwrap();
        eprintln!("real miniprot stats: {st:?}");
        assert!(st.n_paf_records > 0, "miniprot 应产生 PAF 比对记录");
        assert!(!segs.is_empty(), "miniprot 应切出无缺口 piece");
        // 至少一块长度与位置大致落在 locus 对应片段上
        assert!(segs.iter().any(|s| s.locus_start.unwrap_or(9999) < 30));
        let _ = fs::remove_dir_all(&tmp);
    }
}
