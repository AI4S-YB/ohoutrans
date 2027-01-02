//! 有参（参考引导）模式端到端集成测试。

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

use flate2::write::GzEncoder;
use flate2::Compression;
use ohoutrans::orchestrate::run_ohoutrans;
use ohoutrans::parse_args;

fn tmpdir(tag: &str) -> PathBuf {
    static N: AtomicU64 = AtomicU64::new(0);
    let p = std::env::temp_dir().join(format!(
        "ohoutrans-guided-e2e-{}-{}-{}",
        tag,
        std::process::id(),
        N.fetch_add(1, Ordering::SeqCst)
    ));
    fs::create_dir_all(&p).unwrap();
    p
}

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'N',
        })
        .collect()
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn dna(&mut self, len: usize) -> Vec<u8> {
        (0..len).map(|_| b"ACGT"[(self.next() >> 32) as usize % 4]).collect()
    }
    fn range(&mut self, n: usize) -> usize {
        (self.next() as usize) % n
    }
}

/// 用一组编码氨基酸序列构造 CDS 的 DNA（每个 AA 选一个常见密码子）。
fn cds_for_aa(n_aa: usize, rng: &mut Rng) -> Vec<u8> {
    // 各 AA 选 2-3 个不同密码子制造密码子多样性
    const TABLE: [&[&str]; 20] = [
        &["GCT", "GCC", "GCA"], // A
        &["TGT", "TGC"],         // C
        &["GAT", "GAC"],         // D
        &["GAA", "GAG"],         // E
        &["TTT", "TTC"],         // F
        &["GGT", "GGC", "GGA"], // G
        &["CAT", "CAC"],         // H
        &["ATT", "ATC", "ATA"], // I
        &["AAA", "AAG"],         // K
        &["TTA", "TTG", "CTT", "CTG"], // L
        &["ATG"],               // M
        &["AAT", "AAC"],         // N
        &["CCT", "CCC", "CCA"], // P
        &["CAA", "CAG"],         // Q
        &["CGT", "CGC", "AGA"], // R
        &["TCT", "TCC", "AGT"], // S
        &["ACT", "ACC", "ACA"], // T
        &["GTT", "GTC", "GTA"], // V
        &["TGG"],               // W
        &["TAT", "TAC"],         // Y
    ];
    let mut out = Vec::with_capacity(n_aa * 3);
    for _ in 0..n_aa {
        let ai = rng.range(20);
        let opts = TABLE[ai];
        let c = opts[rng.range(opts.len())];
        out.extend_from_slice(c.as_bytes());
    }
    out
}

/// 在染色体上布局基因：给定外显子（按基因组升序）与 CDS 区间，铺设序列，返回基因组、外显子、CDS 坐标与期望外显子拼接序列。
struct GeneLayout {
    gene_id: String,
    seqid: String,
    minus: bool,
    exons: Vec<(usize, usize)>, // 基因组 0-based 升序
    cds: Vec<(usize, usize)>,   // 基因组 0-based 升序（各外显子内 CDS 区间）
    full_transcript: Vec<u8>,   // 全外显子转录方向序列（5'→3'）
}

fn lay_gene(
    chr: &mut Vec<u8>,
    seqid: &str,
    gene_id: &str,
    minus: bool,
    exon_lens: &[usize],
    cds_nt_total: usize,
    rng: &mut Rng,
) -> (GeneLayout, Vec<u8>) {
    // 生成一条完整 CDS（无内部 stop）并切片到各 exon（保证前导 UTR 30nt、尾部 UTR 30nt 不影响翻译）
    let utr5 = rng.dna(45);
    let utr3 = rng.dna(45);
    let n_aa = (cds_nt_total - 3) / 3;
    let mut cds_dna = cds_for_aa(n_aa, rng);
    cds_dna.truncate(n_aa * 3);
    cds_dna.extend_from_slice(b"TAA");
    let cds_full_nt = cds_dna.len();

    // 在基因组上铺 exons（exon 内含 UTR：第一个基因组升序外显子根据链向分配 utr5/utr3）
    let start = chr.len() + 300;
    let intron_len = 420usize;
    let total_ex_nt: usize = exon_lens.iter().sum();
    // 计算每个 exon 内应包含的 CDS 碱基序列（在转录方向顺序）
    // 先构造完整转录方向目标序列：5' UTR + CDS(去末端 stop 前可包含 stop) + 3' UTR，长度等于 total_ex_nt
    // 使 utr5 + cds 去掉末端部分凑满总长：
    let mut tx_target = Vec::with_capacity(total_ex_nt);
    tx_target.extend_from_slice(&utr5);
    // 若 exon 总长 > utr5 + cds_full_nt 用 cds 前的额外 UTR 补齐，否则截取相应长度
    while tx_target.len() + cds_full_nt + utr3.len() < total_ex_nt {
        let extra = rng.dna(30);
        tx_target.extend_from_slice(&extra);
    }
    tx_target.extend_from_slice(&cds_dna);
    while tx_target.len() < total_ex_nt {
        tx_target.extend_from_slice(&utr3);
    }
    tx_target.truncate(total_ex_nt);
    assert_eq!(tx_target.len(), total_ex_nt);

    // 铺设各 exon 到染色体（genomic 升序）：
    // minus 链时基因组第 1 个 exon 对应转录方向最后一个 exon
    let mut pos = start;
    let mut exons = Vec::new();
    let n_ex = exon_lens.len();
    let mut tx_slice_idx = 0usize; // tx_target 在基因组外显子上的分配游标
    for gi in 0..n_ex {
        let elen = exon_lens[gi];
        // tx_target 中分配给该 exon 的转录片段：
        // 基因组升序 gi（+链就是转录第 gi 个，-链是倒数第 gi 个）
        let tx_rank = if minus { n_ex - 1 - gi } else { gi };
        let off_in_tx: usize = if !minus {
            exon_lens[..gi].iter().sum()
        } else {
            // 计算转录序第 tx_rank 个之前的总长
            (0..tx_rank).map(|r| exon_lens[n_ex - 1 - r]).sum()
        };
        let tx_piece = &tx_target[off_in_tx..off_in_tx + elen];
        let g_piece = if minus { rc(tx_piece) } else { tx_piece.to_vec() };
        chr.resize(pos, b'A');
        chr.extend_from_slice(&g_piece);
        exons.push((pos, pos + elen));
        pos += elen + intron_len;
        if gi + 1 < n_ex {
            let intr = rng.dna(intron_len);
            chr.extend_from_slice(&intr);
        }
        tx_slice_idx += elen;
    }
    let _ = tx_slice_idx;

    // CDS 区间 = 各 exon 与转录序列中 CDS 范围的交集
    // 在 tx_target 中 CDS 起始偏移：cds_off_tx = tx_target.windows(3) 找开头 cds_dna 位置？
    // 已知构造：tx_target 中 cds_dna 放在 (tx_target 长度 - utr3 填充) 之前——直接用查找定位 cds_dna 前 60bp 前缀：
    let cds_start_in_tx = find_subslice(&tx_target, &cds_dna[..60]).expect("构造序列必含 CDS 前缀");
    let cds_end_in_tx = cds_start_in_tx + cds_full_nt;

    // 每个基因组 exon 对应的转录区间 [off_in_tx, off_in_tx+elen)
    let mut cds_exons = Vec::new();
    for gi in 0..n_ex {
        let (es, ee) = exons[gi];
        let (tx_lo, tx_hi) = if !minus {
            (exon_lens[..gi].iter().sum(), exon_lens[..gi].iter().sum::<usize>() + (ee - es))
        } else {
            let r = n_ex - 1 - gi;
            let lo: usize = (0..r).map(|k| exon_lens[n_ex - 1 - k]).sum();
            (lo, lo + (ee - es))
        };
        let inter_lo = tx_lo.max(cds_start_in_tx);
        let inter_hi = tx_hi.min(cds_end_in_tx);
        if inter_hi > inter_lo {
            // 转录区间 [inter_lo, inter_hi) 映射回基因组区间
            let (cs, ce) = if !minus {
                (es + (inter_lo - tx_lo), es + (inter_hi - tx_lo))
            } else {
                (ee - (inter_hi - tx_lo), ee - (inter_lo - tx_lo))
            };
            cds_exons.push((cs, ce));
        }
    }
    cds_exons.sort_unstable();

    // 计算完整转录序列（从铺好的基因组切片得到，保证与布局完全一致）
    let mut tx_order_ex = exons.clone();
    if minus {
        tx_order_ex.reverse();
    }
    let mut full_tx = Vec::new();
    for &(s, e) in &tx_order_ex {
        if minus {
            full_tx.extend_from_slice(&rc(&chr[s..e]));
        } else {
            full_tx.extend_from_slice(&chr[s..e]);
        }
    }

    (
        GeneLayout {
            gene_id: gene_id.to_string(),
            seqid: seqid.to_string(),
            minus,
            exons,
            cds: cds_exons,
            full_transcript: full_tx,
        },
        tx_target,
    )
}

fn find_subslice(hay: &[u8], needle: &[u8]) -> Option<usize> {
    hay.windows(needle.len()).position(|w| w == needle)
}

fn write_gff3(path: &Path, genes: &[&GeneLayout]) {
    let mut s = String::from("##gff-version 3\n");
    for g in genes {
        let g_lo = g.exons.first().unwrap().0 + 1;
        let g_hi = g.exons.last().unwrap().1;
        let st = if g.minus { "-" } else { "+" };
        s.push_str(&format!("{}\ts\tgene\t{}\t{}\t.\t{}\t.\tID={};Name={}\n", g.seqid, g_lo, g_hi, st, g.gene_id, g.gene_id));
        // 一个代表转录本即可（测试注释到基因层级，isoform 由 reads 组装决定）
        let t_id = format!("{}_tx1", g.gene_id);
        s.push_str(&format!("{}\ts\tmRNA\t{}\t{}\t.\t{}\t.\tID={};Parent={}\n", g.seqid, g_lo, g_hi, st, t_id, g.gene_id));
        for (i, &(a, b)) in g.exons.iter().enumerate() {
            s.push_str(&format!("{}\ts\texon\t{}\t{}\t.\t{}\t.\tID={}_e{};Parent={}\n", g.seqid, a + 1, b, st, g.gene_id, i, t_id));
        }
        // 计算 GFF phase（标准：到达下一完整密码子需跳过的碱基数）
        let mut cum_nt = 0usize;
        if !g.minus {
            for &(cs, ce) in &g.cds {
                let phase = (3 - (cum_nt % 3)) % 3;
                s.push_str(&format!("{}\ts\tCDS\t{}\t{}\t.\t{}\t{}\tID={}_cds{};Parent={}\n", g.seqid, cs + 1, ce, st, phase, g.gene_id, cum_nt, t_id));
                cum_nt += ce - cs;
            }
        } else {
            for &(cs, ce) in g.cds.iter().rev() {
                let phase = (3 - (cum_nt % 3)) % 3;
                s.push_str(&format!("{}\ts\tCDS\t{}\t{}\t.\t{}\t{}\tID={}_cds{};Parent={}\n", g.seqid, cs + 1, ce, st, phase, g.gene_id, cum_nt, t_id));
                cum_nt += ce - cs;
            }
        }
    }
    fs::write(path, s).unwrap();
}

/// 模拟 PE reads：unstranded=false 时按 RF（R1 反向于转录方向，R2 正向于转录方向），unstranded=true 时双向各半。
fn write_pe_reads(dir: &Path, templates: &[(Vec<u8>, usize)], n_pairs: usize, rlen: usize, rf: bool, seed: u64) -> (PathBuf, PathBuf) {
    let mut rng = Rng(seed);
    let mut w1 = String::new();
    let mut w2 = String::new();
    let total_w: usize = templates.iter().map(|(_, w)| *w).sum();
    for i in 0..n_pairs {
        let mut pick = rng.range(total_w);
        let mut chosen = &templates[0].0;
        for (t, w) in templates {
            if pick < *w {
                chosen = t;
                break;
            }
            pick -= *w;
        }
        if chosen.len() < 2 * rlen + 30 {
            continue;
        }
        let max_off = chosen.len() - 2 * rlen - 10;
        let off = rng.range(max_off + 1);
        let ins_gap = 20 + rng.range(60);
        if off + 2 * rlen + ins_gap > chosen.len() {
            continue;
        }
        let frag_s = off;
        let frag_e = off + 2 * rlen + ins_gap;
        let frag = &chosen[frag_s..frag_e];
        let flip = if rf { false } else { rng.range(2) == 0 };
        let (mut r1, mut r2) = if flip {
            // 反向文库方向：R1 = rc(frag 末端)，R2 = rc(frag 首端)
            (rc(&frag[frag.len() - rlen..]), rc(&frag[..rlen]))
        } else {
            (frag[..rlen].to_vec(), rc(&frag[frag.len() - rlen..]))
        };
        // 加入 ~0.3% 测序错误
        for seq in [&mut r1, &mut r2] {
            for b in seq.iter_mut() {
                if rng.range(1000) < 3 {
                    *b = match *b {
                        b'A' => b'G',
                        b'G' => b'A',
                        b'C' => b'T',
                        _ => b'C',
                    };
                }
            }
        }
        w1.push_str(&format!("@p{i}/1\n{}\n+\n{}\n", String::from_utf8(r1).unwrap(), "I".repeat(rlen)));
        w2.push_str(&format!("@p{i}/2\n{}\n+\n{}\n", String::from_utf8(r2).unwrap(), "I".repeat(rlen)));
    }
    let p1 = dir.join("R1.fq");
    let p2 = dir.join("R2.fq");
    fs::write(&p1, w1).unwrap();
    fs::write(&p2, w2).unwrap();
    (p1, p2)
}

fn write_fasta_plain(path: &Path, records: &[(&str, &[u8])]) {
    let mut s = String::new();
    for (h, seq) in records {
        s.push('>');
        s.push_str(h);
        s.push('\n');
        for c in seq.chunks(60) {
            s.push_str(std::str::from_utf8(c).unwrap());
            s.push('\n');
        }
    }
    fs::write(path, s).unwrap();
}

fn fasta_seqs(path: &Path) -> Vec<(String, Vec<u8>)> {
    let txt = fs::read_to_string(path).unwrap();
    let mut out = Vec::new();
    let mut cur_h: Option<String> = None;
    let mut cur_s = String::new();
    for line in txt.lines() {
        if let Some(h) = line.strip_prefix('>') {
            if let Some(hh) = cur_h.take() {
                out.push((hh, std::mem::take(&mut cur_s).into_bytes()));
            }
            cur_h = Some(h.to_string());
        } else {
            cur_s.push_str(line.trim());
        }
    }
    if let Some(h) = cur_h {
        out.push((h, cur_s.into_bytes()));
    }
    out
}

fn best_match_identity(a: &[u8], b: &[u8]) -> f64 {
    // 允许端部偏移的简单滑动一致度：把较短序列在较长序列上按小窗口种子对齐（测试用小序列直接找精确锚点）
    let (short, long) = if a.len() <= b.len() { (a, b) } else { (b, a) };
    if short.is_empty() {
        return 0.0;
    }
    let probe_k = 20usize.min(short.len());
    let probe_pos = short.len() / 2;
    let probe = &short[probe_pos..probe_pos + probe_k];
    let mut best = 0.0f64;
    for i in 0..=long.len().saturating_sub(probe_k) {
        if &long[i..i + probe_k] != probe {
            continue;
        }
        let off_in_short = i as i64 - probe_pos as i64;
        let s_lo = (-off_in_short).max(0) as usize;
        let s_hi = (long.len() as i64 - off_in_short).min(short.len() as i64).max(0) as usize;
        if s_hi <= s_lo {
            continue;
        }
        let m = (s_lo..s_hi)
            .filter(|&j| short[j] == long[(j as i64 + off_in_short) as usize])
            .count();
        let frac = m as f64 / (s_hi - s_lo) as f64 * ((s_hi - s_lo) as f64 / a.len().max(b.len()) as f64).min(1.0);
        if frac > best {
            best = frac;
        }
    }
    best
}

fn base_args(seq_type: &str, left: &Path, right: Option<&Path>, out: &Path, scratch: &Path, extra: &[&str]) -> Vec<String> {
    let mut v = vec![
        "--seqType".into(),
        seq_type.into(),
        "--left".into(),
        left.to_str().unwrap().into(),
    ];
    if let Some(r) = right {
        v.push("--right".into());
        v.push(r.to_str().unwrap().into());
    }
    v.extend([
        "--CPU".into(),
        "4".into(),
        "--max_memory".into(),
        "4G".into(),
        "--output".into(),
        out.to_str().unwrap().into(),
        "--scratch".into(),
        scratch.to_str().unwrap().into(),
        "--no-regroup".into(), // 默认测试关掉 regroup 加快速度；专门用例再测默认 regroup
    ]);
    v.extend(extra.iter().map(|s| s.to_string()));
    v
}

fn run_guided_with_args(args_v: &[String]) -> Result<PathBuf, String> {
    let args = parse_args(args_v).map_err(|e| e.msg)?;
    ohoutrans::orchestrate::run_ohoutrans(&args).map_err(|e| e.to_string())
}

#[test]
fn genome_gff_multi_isoform_paralog_minus_unexpressed_and_novel() {
    let d = tmpdir("g1");
    let mut rng = Rng(12345);
    let mut c1 = rng.dna(9000);
    let mut c2 = rng.dna(9000);

    // G1：3 个外显子 340/240/340，CDS 720nt，含 exon-skip isoform
    let (g1, g1_tx_full) = lay_gene(&mut c1, "chr1", "G1", false, &[340, 240, 340], 720, &mut rng);
    // G1 第二个 isoform 跳过中间 exon
    let g1_ex1: Vec<u8> = g1.full_transcript[..340].to_vec();
    let g1_ex3 = g1.full_transcript[g1.full_transcript.len() - 340..].to_vec();
    let mut g1_tx_skip = g1_ex1.clone();
    g1_tx_skip.extend_from_slice(&g1_ex3);

    // 给样本序列加几个 SNP（与参考不同）验证不抄参考碱基
    let mut g1_full_sample = g1_tx_full.clone();
    for pos in [100usize, 290, 610, 880] {
        g1_full_sample[pos] = match g1_full_sample[pos] {
            b'A' => b'G',
            b'G' => b'A',
            _ => b'A',
        };
    }

    // G2：旁系基因（与 G1 第一外显子部分相似但带自己特异外显子）放 chr1 后段，简化为独立序列保证唯一锚点清晰
    let (g2, g2_tx) = lay_gene(&mut c1, "chr1", "G2", false, &[310, 310], 540, &mut rng);

    // G3：负链基因在 chr2，2 个外显子 330/330
    let (g3, _) = lay_gene(&mut c2, "chr2", "G3", true, &[330, 330], 600, &mut rng);

    // G4：注释存在但样本不表达
    let (g4, _) = lay_gene(&mut c2, "chr2", "G4_unexpr", false, &[320, 320], 540, &mut rng);

    // 拼接两条染色体基因组
    let mut genome = c1.clone();
    genome.extend_from_slice(&c2);
    // GFF 中 seqid 写 chr1/chr2 → 拆成两条独立 fasta 染色体更标准：把 c1、c2 分开写
    let fa_path = d.join("ref.fa");
    write_fasta_plain(&fa_path, &[("chr1", &c1), ("chr2", &c2)]);
    let _ = genome;

    let gff_path = d.join("ann.gff3");
    write_gff3(&gff_path, &[&g1, &g2, &g3, &g4]);

    // 提供 contigs（同时给正向和反向形态验证方向鲁棒性）+ 模拟原始 reads
    let novel_tx = rng.dna(720);
    let g3_tx = g3.full_transcript.clone();
    let contigs_fa = d.join("contigs.fa");
    let g1_full_rc = rc(&g1_full_sample);
    write_fasta_plain(
        &contigs_fa,
        &[
            ("ctg_g1_full_fwd", &g1_full_sample),
            ("ctg_g1_skip_fwd", &g1_tx_skip),
            ("ctg_g2", &g2_tx),
            ("ctg_g3_revcomp", &rc(&g3_tx)),
            ("ctg_novel", &novel_tx),
        ],
    );
    let _ = g1_full_rc;

    for rf in [false, true] {
        let (r1, r2) = write_pe_reads(
            &d,
            &[
                (g1_full_sample.clone(), 4),
                (g1_tx_skip.clone(), 3),
                (g2_tx.clone(), 3),
                (g3_tx.clone(), 3),
                (novel_tx.clone(), 2),
            ],
            16000,
            100,
            rf,
            777 + rf as u64,
        );
        let out = d.join(if rf { "out_rf" } else { "out_ds" });
        let scratch = d.join(if rf { "sc_rf" } else { "sc_ds" });
        let mut extra = vec![
            "--ref",
            fa_path.to_str().unwrap(),
            "--gff",
            gff_path.to_str().unwrap(),
            "--guided-contigs",
            contigs_fa.to_str().unwrap(),
            "--min_contig_length",
            "200",
        ];
        if rf {
            extra.push("--SS_lib_type");
            extra.push("RF");
        }
        let av = base_args("fq", &r1, Some(&r2), &out, &scratch, &extra);
        let final_fa = run_guided_with_args(&av).unwrap_or_else(|e| panic!("guided rf={rf} failed: {e}"));
        assert!(final_fa.exists());

        // gene_trans_map 精确两列且与主 fasta 数量一致、无解析失败
        let map_p = final_fa.with_file_name(format!("{}.gene_trans_map", final_fa.file_name().unwrap().to_str().unwrap()));
        let map_txt = fs::read_to_string(&map_p).unwrap();
        let txs = fasta_seqs(&final_fa);
        assert_eq!(map_txt.lines().count(), txs.len(), "gene_trans_map 行数应与主 fasta 一致");
        for l in map_txt.lines() {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 2);
        }

        // manifest 检查
        let stem = final_fa.file_name().unwrap().to_str().unwrap().strip_suffix(".fasta").unwrap().to_string();
        for suf in ["longest.fa", "orf.transcripts.fa", "orf.pep.fa", "orf.cds.fa", "orf.gff3", "orf.tsv"] {
            let p = out.parent().unwrap().join(format!("{stem}.{suf}"));
            assert!(p.is_file(), "missing built-in ORF output: {}", p.display());
        }
        let manifest = fs::read_to_string(out.parent().unwrap().join(format!("{stem}.gene_manifest.tsv"))).unwrap();
        let mut status_of = std::collections::HashMap::new();
        let mut ntx_of = std::collections::HashMap::new();
        for line in manifest.lines().skip(1) {
            let f: Vec<&str> = line.split('\t').collect();
            status_of.insert(f[0].to_string(), f[1].to_string());
            ntx_of.insert(f[0].to_string(), f[2].parse::<usize>().unwrap());
        }
        assert_eq!(status_of.get("G4_unexpr").map(String::as_str), Some("missing"), "未表达基因必须 missing: {manifest}");
        assert_eq!(ntx_of.get("G4_unexpr"), Some(&0));
        assert_eq!(status_of.get("G1").map(String::as_str), Some("full"), "G1 应 full: {manifest}");
        assert_eq!(status_of.get("G2").map(String::as_str), Some("full"), "G2 应 full: {manifest}");
        assert_eq!(status_of.get("G3").map(String::as_str), Some("full"), "G3 负链基因应 full: {manifest}");

        // 按基因分组取转录本序列
        let by_gene = |g: &str| -> Vec<Vec<u8>> {
            txs.iter().filter(|(h, _)| {
                h.split_whitespace().next().unwrap().starts_with(&format!("{g}_i"))
            }).map(|(_, s)| s.clone()).collect()
        };
        let g1_txs = by_gene("G1");
        assert!(!g1_txs.is_empty(), "G1 应有转录本输出");
        // G1 主 isoform（带样本 SNP）应高一致找回且包含样本碱基
        let best_snp = g1_txs.iter().map(|s| best_match_identity(s, &g1_full_sample)).fold(0.0f64, f64::max);
        assert!(best_snp > 0.97, "rf={rf} G1 样本主 isoform 找回一致度过低: {best_snp}");
        // G3 负链转录本应与样本负链转录方向序列匹配（正向输出到主 fasta 时方向按 locus exonic 轴）
        let g3_txs = by_gene("G3");
        assert!(!g3_txs.is_empty());
        let best_g3 = g3_txs.iter().map(|s| best_match_identity(s, &g3_tx)).fold(0.0f64, f64::max);
        assert!(best_g3 > 0.97, "rf={rf} G3 负链转录本找回一致度过低: {best_g3} (g3_txs lens {:?})", g3_txs.iter().map(|s| s.len()).collect::<Vec<_>>());

        // novel：novel.fa 侧车始终全量非空；默认 --contig-novel on 下若并入主 fasta，novg 序列必须满足默认长度门槛 >=600
        let nov_f = out.parent().unwrap().join(format!("{stem}.novel.fa"));
        let nov_recs = fasta_seqs(&nov_f);
        assert!(!nov_recs.is_empty(), "novel.fa 应非空");
        for (h, s) in txs.iter().filter(|(h, _)| h.starts_with("novg")) {
            assert!(s.len() >= 600, "默认 novel 并入主 fasta 的序列应 ≥600 bp: {} len={}", h, s.len());
        }
    }

    // --guided-include-novel 测一次（用 unstranded 新 output，且默认开 regroup 测侧车产物）
    let (r1, r2) = write_pe_reads(&d, &[(g1.full_transcript.clone(), 1)], 5000, 100, false, 91);
    let out2 = d.join("out_inc_novel");
    let sc2 = d.join("sc_inc_novel");
    let mut extra = vec![
        "--ref", fa_path.to_str().unwrap(),
        "--gff", gff_path.to_str().unwrap(),
        "--guided-contigs", contigs_fa.to_str().unwrap(),
        "--guided-include-novel",
    ];
    // 默认开 regroup（去掉 base_args 默认的 --no-regroup）
    let mut av = base_args("fq", &r1, Some(&r2), &out2, &sc2, &extra);
    av.retain(|x| x != "--no-regroup");
    extra.clear();
    let final_fa2 = run_guided_with_args(&av).unwrap();
    let stem2 = final_fa2.file_name().unwrap().to_str().unwrap().strip_suffix(".fasta").unwrap().to_string();
    assert!(out2.parent().unwrap().join(format!("{stem2}.principal.fa")).is_file(), "regroup 默认应产 principal.fa");
    assert!(out2.parent().unwrap().join(format!("{stem2}.family_map")).is_file(), "regroup 默认应产 family_map");
    let main2 = fasta_seqs(&final_fa2);
    assert!(main2.iter().any(|(h, _)| h.starts_with("novg")), "--guided-include-novel 应把 novel 并入主 fasta");

    // --contig-novel 模式与 --novel-min-len 门槛：极高门槛不并入 novg、显式 on + 门槛 0 并入、off 不并入
    for (tag, cn_extra, expect_novel) in [
        ("novlen_huge", vec!["--contig-novel", "on", "--novel-min-len", "99999999"], false),
        ("novmode_on_l0", vec!["--contig-novel", "on", "--novel-min-len", "0", "--novel-max-main-overlap", "1"], true),
        ("novmode_off", vec!["--contig-novel", "off"], false),
    ] {
        let out_n = d.join(format!("out_{tag}"));
        let sc_n = d.join(format!("sc_{tag}"));
        let mut evec: Vec<&str> = vec![
            "--ref", fa_path.to_str().unwrap(),
            "--gff", gff_path.to_str().unwrap(),
            "--guided-contigs", contigs_fa.to_str().unwrap(),
        ];
        evec.extend(cn_extra);
        let av = base_args("fq", &r1, Some(&r2), &out_n, &sc_n, &evec);
        let f_n = run_guided_with_args(&av).unwrap();
        let m_n = fasta_seqs(&f_n);
        assert_eq!(
            m_n.iter().any(|(h, _)| h.starts_with("novg")), expect_novel,
            "{tag} novg 并入主 fasta 结果与预期不符"
        );
        // 无论是否并入主 fasta，novel.fa 侧车都照常产出
        let stem_n = f_n.file_name().unwrap().to_str().unwrap().strip_suffix(".fasta").unwrap().to_string();
        assert!(out_n.parent().unwrap().join(format!("{stem_n}.novel.fa")).is_file(), "{tag} novel.fa 侧车缺失");
    }
}

#[test]
fn gtf_gz_inputs_work() {
    let d = tmpdir("gtfgz");
    let mut rng = Rng(888);
    let c1 = rng.dna(12000);
    let mut c1m = c1.clone();
    let (g, _) = lay_gene(&mut c1m, "chr1", "GTFGene", false, &[350, 350], 600, &mut rng);
    write_fasta_plain(&d.join("ref.fa"), &[("chr1", &c1m)]);
    write_gff3(&d.join("a.gff3"), &[&g]);
    // 转成 GTF
    let gff_txt = fs::read_to_string(d.join("a.gff3")).unwrap();
    let mut gtf = String::new();
    for line in gff_txt.lines() {
        if line.starts_with('#') { continue; }
        let f: Vec<&str> = line.split('\t').collect();
        let gid = f[8].split("ID=").nth(1).unwrap().split(';').next().unwrap_or("");
        let attr = if f[2] == "gene" {
            format!("gene_id \"{gid}\";")
        } else if f[2] == "mRNA" {
            format!("gene_id \"{}\"; transcript_id \"{gid}_t\";", gid.replace("_tx1", ""))
        } else {
            let par = f[8].split("Parent=").nth(1).unwrap();
            let tr = par.strip_suffix("_t").unwrap_or(par);
            let gg = if par.contains("_tx1") { par.replace("_tx1", "") } else { tr.to_string() };
            format!("gene_id \"{gg}\"; transcript_id \"{tr}_t\";")
        };
        // 简化生成一致 GTF：统一从行中 gene/mRNA 名重建
        let _ = attr;
        let (gid_s, tid_s) = if f[2] == "gene" {
            (f[8].split("Name=").nth(1).unwrap().to_string(), format!("{}_t", f[8].split("Name=").nth(1).unwrap()))
        } else if f[2] == "mRNA" {
            let gn = f[8].split("ID=").nth(1).unwrap().trim_end_matches("_tx1").to_string();
            (gn.clone(), format!("{gn}_t"))
        } else {
            let par = f[8].split("Parent=").nth(1).unwrap();
            let gn = par.trim_end_matches("_tx1").to_string();
            (gn.clone(), format!("{gn}_t"))
        };
        gtf.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tgene_id \"{}\"; transcript_id \"{}\";\n", f[0], f[1], f[2], f[3], f[4], f[5], f[6], f[7], gid_s, tid_s));
    }
    fs::write(d.join("a.gtf"), &gtf).unwrap();

    // gz 压缩参考和 GTF
    for (src, dst) in [(d.join("ref.fa"), d.join("ref.fa.gz")), (d.join("a.gtf"), d.join("a.gtf.gz"))] {
        let bytes = fs::read(&src).unwrap();
        let f = fs::File::create(&dst).unwrap();
        let mut enc = GzEncoder::new(f, Compression::default());
        enc.write_all(&bytes).unwrap();
        enc.finish().unwrap();
    }

    // 用纯 contigs（直接给样本转录序列，连 reads 也给同源 reads）
    let sample_tx = g.full_transcript.clone();
    let ctg = d.join("c.fa");
    write_fasta_plain(&ctg, &[("ctgA", &sample_tx)]);
    let (r1, r2) = write_pe_reads(&d, &[(sample_tx.clone(), 1)], 4000, 100, false, 33);
    let out = d.join("out");
    let av = base_args("fq", &r1, Some(&r2), &out, &d.join("sc"), &[
        "--ref", (d.join("ref.fa.gz")).to_str().unwrap(),
        "--gff", (d.join("a.gtf.gz")).to_str().unwrap(),
        "--guided-contigs", ctg.to_str().unwrap(),
    ]);
    let fa = run_guided_with_args(&av).unwrap();
    let txs = fasta_seqs(&fa);
    assert!(!txs.is_empty());
    assert!(txs.iter().any(|(h, _)| h.starts_with("GTFGene_i")), "GTF 基因名应解析为 GTFGene: {:?}", txs.iter().map(|x| &x.0).collect::<Vec<_>>());
}

#[test]
fn fasta_ref_synonymous_divergence_protein_channel() {
    let d = tmpdir("synref");
    // 参考 CDS（2 个基因）与样本 CDS 全部同义替换（~12% 密码子位点变化导致 DNA k-mer 大量断裂）
    const SYN: [&[&str]; 20] = [
        &["GCT", "GCC", "GCA"], &["TGT", "TGC"], &["GAT", "GAC"], &["GAA", "GAG"],
        &["TTT", "TTC"], &["GGT", "GGC", "GGA"], &["CAT", "CAC"], &["ATT", "ATC", "ATA"],
        &["AAA", "AAG"], &["TTA", "TTG", "CTT", "CTG"], &["ATG"], &["AAT", "AAC"],
        &["CCT", "CCC", "CCA"], &["CAA", "CAG"], &["CGT", "CGC", "AGA"], &["TCT", "TCC", "AGT"],
        &["ACT", "ACC", "ACA"], &["GTT", "GTC", "GTA"], &["TGG"], &["TAT", "TAC"],
    ];
    let mut rng = Rng(2468);
    let mut ref_recs: Vec<(String, Vec<u8>)> = Vec::new();
    let mut sample_txs: Vec<Vec<u8>> = Vec::new();
    for g in 0..2 {
        let n_aa = 220usize;
        let aa_idx: Vec<usize> = (0..n_aa).map(|_| rng.range(20)).collect();
        let mut ref_dna = Vec::new();
        let mut sample_dna = Vec::new();
        for &ai in &aa_idx {
            let opts = SYN[ai];
            let i1 = rng.range(opts.len());
            let mut i2 = rng.range(opts.len());
            if i2 == i1 && opts.len() > 1 { i2 = (i1 + 1) % opts.len(); }
            ref_dna.extend_from_slice(opts[i1].as_bytes());
            sample_dna.extend_from_slice(opts[i2].as_bytes());
        }
        let _ = g;
        ref_recs.push((format!("RefCDS{g}"), ref_dna));
        sample_txs.push(sample_dna);
    }
    let ref_p = d.join("ref_cds.fa");
    let refs_borrow: Vec<(&str, &[u8])> = ref_recs.iter().map(|(n, s)| (n.as_str(), s.as_slice())).collect();
    write_fasta_plain(&ref_p, &refs_borrow);

    let ctg_p = d.join("contigs.fa");
    write_fasta_plain(&ctg_p, &[("sample_c0", &sample_txs[0]), ("sample_c1", &sample_txs[1])]);
    let (r1, r2) = write_pe_reads(&d, &[(sample_txs[0].clone(), 1), (sample_txs[1].clone(), 1)], 12000, 120, false, 555);

    let out = d.join("out");
    let av = base_args("fq", &r1, Some(&r2), &out, &d.join("sc"), &[
        "--ref", ref_p.to_str().unwrap(),
        "--guided-contigs", ctg_p.to_str().unwrap(),
        "--no-miniprot",
        "--guided-min-cov", "1",
    ]);
    let fa = run_guided_with_args(&av).unwrap();
    let stem = fa.file_name().unwrap().to_str().unwrap().strip_suffix(".fasta").unwrap().to_string();
    let placements = fs::read_to_string(out.parent().unwrap().join(format!("{stem}.placements.tsv"))).unwrap();
    assert!(placements.lines().skip(1).any(|l| l.contains("\tprotein")), "同义分歧下蛋白通道应定位到 contig:\n{}", placements.lines().take(10).collect::<Vec<_>>().join("\n"));

    let manifest = fs::read_to_string(out.parent().unwrap().join(format!("{stem}.gene_manifest.tsv"))).unwrap();
    let mut ok_genes = 0;
    for line in manifest.lines().skip(1) {
        let f: Vec<&str> = line.split('\t').collect();
        if f[1] == "full" || f[1] == "partial" {
            ok_genes += 1;
        }
    }
    assert_eq!(ok_genes, 2, "两个同义分歧基因都应被找回覆盖: {manifest}");
}

#[test]
fn de_novo_frontend_contigs_and_resume_and_ref_guard() {
    let d = tmpdir("front");
    let s1 = cds_for_aa(220, &mut Rng(11));
    let s2 = cds_for_aa(220, &mut Rng(22));
    // 转录本序列带少量随机 DNA 不重复（cds_for_aa 编码区已具足够 k-mer 多样性）
    let (r1, r2) = write_pe_reads(&d, &[(s1.clone(), 1), (s2.clone(), 1)], 18000, 100, false, 31415);

    // 参考只给一个转录本 s1 的 FASTA（另一个作为 novel）
    let ref_p = d.join("ref_tx.fa");
    write_fasta_plain(&ref_p, &[("OnlyRef1", &s1)]);

    let out = d.join("out");
    let sc = d.join("sc");
    let av = base_args("fq", &r1, Some(&r2), &out, &sc, &[
        "--ref", ref_p.to_str().unwrap(),
        "--no-multi-k", "--KMER_SIZE", "25",
        "--min_contig_length", "150",
    ]);
    let fa = run_guided_with_args(&av).unwrap();
    let tx1 = fs::read(&fa).unwrap();
    assert!(sc.join("out/guided/contigs.fa").is_file(), "前端应在 guided/frontend 下产 contigs 缓存");

    // 第二次同命令重跑：命中 checkpoint 且产物字节一致
    let args2 = parse_args(&av).unwrap();
    let fa2 = ohoutrans::orchestrate::run_ohoutrans(&args2).unwrap();
    assert_eq!(fa, fa2);
    assert_eq!(fs::read(&fa).unwrap(), tx1, "续跑产物应与首次一致");

    // 换另一个参考序列在同一 scratch 重跑（不同基因列表）→ 触发防串参考保护报错
    let ref_p2 = d.join("ref_other.fa");
    write_fasta_plain(&ref_p2, &[("DifferentGeneName", &s2)]);
    let av3 = base_args("fq", &r1, Some(&r2), &out, &sc, &[
        "--ref", ref_p2.to_str().unwrap(),
        "--guided-contigs", ref_p2.to_str().unwrap(),
    ]);
    let err = run_guided_with_args(&av3).unwrap_err();
    assert!(err.contains("参考基因列表与本次"), "应触发换参考防串保护: {err}");
}

#[test]
fn miniprot_missing_path_graceful_and_bad_explicit_bin_error() {
    let d = tmpdir("mpmissing");
    let seq = cds_for_aa(220, &mut Rng(77));
    let ref_p = d.join("r.fa");
    write_fasta_plain(&ref_p, &[("RM", &seq)]);
    let ctg_p = d.join("c.fa");
    write_fasta_plain(&ctg_p, &[("c0", &seq)]);
    let (r1, r2) = write_pe_reads(&d, &[(seq.clone(), 1)], 4000, 100, false, 12);

    let bin = env!("CARGO_BIN_EXE_ohoutrans");
    let empty_path_dir = d.join("empty_bin_dir");
    fs::create_dir_all(&empty_path_dir).unwrap();

    // 1. 默认 PATH 找不到 miniprot → 完成且 stderr 明确 WARNING 跳过 miniprot
    let out1 = d.join("out1");
    let st1 = Command::new(bin)
        .args([
            "--seqType", "fq", "--left", r1.to_str().unwrap(), "--right", r2.to_str().unwrap(),
            "--CPU", "2", "--max_memory", "4G", "--output", out1.to_str().unwrap(),
            "--scratch", d.join("sc1").to_str().unwrap(),
            "--ref", ref_p.to_str().unwrap(), "--guided-contigs", ctg_p.to_str().unwrap(),
            "--no-regroup",
        ])
        .env("PATH", &empty_path_dir)
        .output()
        .unwrap();
    assert!(st1.status.success(), "缺 miniprot 应降级完成而非失败: {}", String::from_utf8_lossy(&st1.stderr));
    let se1 = String::from_utf8_lossy(&st1.stderr);
    assert!(se1.contains("跳过 miniprot"), "stderr 应提示跳过 miniprot: {se1}");

    // 2. 显式给错的 --miniprot-bin → 立即失败（退出码 1）且报错提到 --miniprot-bin
    let st2 = Command::new(bin)
        .args([
            "--seqType", "fq", "--left", r1.to_str().unwrap(), "--right", r2.to_str().unwrap(),
            "--CPU", "2", "--max_memory", "4G", "--output", d.join("out2").to_str().unwrap(),
            "--ref", ref_p.to_str().unwrap(), "--guided-contigs", ctg_p.to_str().unwrap(),
            "--miniprot-bin", "/nonexistent/miniprot_xyz",
        ])
        .env("PATH", &empty_path_dir)
        .output()
        .unwrap();
    assert_eq!(st2.status.code(), Some(1));
    assert!(String::from_utf8_lossy(&st2.stderr).contains("--miniprot-bin"));
}

#[test]
fn real_miniprot_channel_in_guided_pipeline_if_on_path() {
    let Some(mp) = std::env::var_os("PATH").and_then(|pv| {
        std::env::split_paths(&pv).map(|d| d.join("miniprot")).find(|p| p.is_file())
    }) else {
        eprintln!("miniprot 不在 PATH，跳过管线内真实 miniprot 集成测试");
        return;
    };
    let d = tmpdir("mp_real_pipe");
    // 参考基因（带 UTR 与 CDS），样本 contig 与参考 CDS 有较大分歧导致 DNA 21-mer 定位弱 → miniprot 或蛋白通道应能捕获
    let mut rng = Rng(4321);
    let cds = cds_for_aa(150, &mut rng);
    let ref_seq: Vec<u8> = cds.clone();
    let ref_p = d.join("ref_tx.fa");
    write_fasta_plain(&ref_p, &[("MPRef", &ref_seq)]);

    // 样本 contig：同义密码子替换产生分歧但蛋白高度保守
    let mut sample_c = ref_seq.clone();
    // 在部分密码子的第 3 位做替换（同义倾向，再叠少量碱基改动让蛋白大体保持）
    let syn_map: Vec<(&[u8], &[u8])> = vec![
        (b"GCT", b"GCA"), (b"GGT", b"GGA"), (b"TCT", b"TCC"), (b"CTT", b"TTG"), (b"GTT", b"GTA"), (b"CGT", b"AGA"),
    ];
    let mut out_s = Vec::new();
    for c in ref_seq.chunks_exact(3) {
        if let Some((_, rep)) = syn_map.iter().find(|(k, _)| *k == c) {
            out_s.extend_from_slice(rep);
        } else {
            out_s.extend_from_slice(c);
        }
    }
    sample_c.copy_from_slice(&out_s);
    let _ = sample_c;

    let ctg_p = d.join("contigs.fa");
    write_fasta_plain(&ctg_p, &[("div_c", &out_s)]);
    let (r1, r2) = write_pe_reads(&d, &[(out_s.clone(), 1)], 8000, 120, false, 44);
    let out = d.join("out");
    let out_s_sc = d.join("sc");
    let av = base_args("fq", &r1, Some(&r2), &out, &out_s_sc, &[
        "--ref", ref_p.to_str().unwrap(),
        "--guided-contigs", ctg_p.to_str().unwrap(),
        "--miniprot-bin", mp.to_str().unwrap(),
        "--guided-seed-k", "25", // 较大 seed k 使分歧序列 DNA 锚点难命中
        "--guided-protein-k", "0", // 关掉纯 Rust 蛋白通道，专测 miniprot 第三通道补位
        "--guided-min-anchors", "500", // 高于 contig 总 k-mer 数使 DNA 通道不定位 → 强制留给 miniprot 第三通道
        "--min_contig_length", "150",
    ]);
    let fa = run_guided_with_args(&av).unwrap();
    assert!(fa.is_file());
    let stem = fa.file_name().unwrap().to_str().unwrap().strip_suffix(".fasta").unwrap().to_string();
    let manifest = fs::read_to_string(out.parent().unwrap().join(format!("{stem}.gene_manifest.tsv"))).unwrap();
    eprintln!("miniprot pipeline manifest:\n{manifest}");
    assert!(manifest.lines().count() >= 2);
    let placements = fs::read_to_string(out.parent().unwrap().join(format!("{stem}.placements.tsv"))).unwrap();
    assert!(placements.lines().skip(1).any(|l| l.ends_with("\tminiprot")), "miniprot 第三通道应在 placements.tsv 留下 source=miniprot 记录:\n{placements}");
}

#[test]
fn guided_args_validation_and_classic_isolation() {
    let mk = |extra: &[&str]| -> Vec<String> {
        let mut v = vec![
            "--seqType", "fq", "--left", "a.fq", "--right", "b.fq",
            "--max_memory", "4G", "--output", "o",
        ];
        v.extend(extra.iter().copied());
        v.into_iter().map(String::from).collect()
    };
    assert!(parse_args(&mk(&["--gff", "a.gff"])).is_err());
    assert!(parse_args(&mk(&["--ref-gene-map", "m.tsv"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--gff", "a.gff", "--ref-gene-map", "m.tsv"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--recursive"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--path-engine", "gtasm"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--guided-seed-k", "40"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--guided-local-k", "40"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--guided-min-margin", "0"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--miniprot-keep-frac", "1.5"])).is_err());

    // 有参默认参数符合设计
    let a = parse_args(&mk(&["--ref", "r.fa", "--gff", "a.gff"])).unwrap();
    assert_eq!(a.ref_path, Some(PathBuf::from("r.fa")));
    assert_eq!(a.gff, Some(PathBuf::from("a.gff")));
    assert!(a.miniprot);
    assert_eq!(a.guided_seed_k, 21);
    assert_eq!(a.guided_local_k, 31);
    assert_eq!(a.guided_min_margin, 2.0);
    assert_eq!(a.guided_protein_k, 5);

    // 经典模式给 --guided-* 只警告忽略且照常返回经典参数
    let c = parse_args(&mk(&["--guided-min-cov", "5"])).unwrap();
    assert!(c.ref_path.is_none());
    assert_eq!(c.guided_min_cov, 5);

    // 经典 parse_args + run_ohoutrans 可用（库级接口未破坏）
    let _ = run_ohoutrans as fn(&ohoutrans::OhoutransArgs) -> Result<PathBuf, ohoutrans_common::error::CommonError>;
}


#[test]
fn guided_engine_bin_and_graph_share_frontend_and_isolate_cache() {
    use ohoutrans::GuidedEngine;

    let d = tmpdir("ab_engines");
    let mut rng = Rng(424242);
    let mut chr = rng.dna(8000);
    let (g1, _) = lay_gene(&mut chr, "chr1", "G_full", false, &[320, 280, 320], 660, &mut rng);
    let (g2, _) = lay_gene(&mut chr, "chr1", "G_novel", false, &[320, 280, 320], 660, &mut rng);
    let (g3, _) = lay_gene(&mut chr, "chr1", "G_unexpr", false, &[320, 320], 540, &mut rng);

    let fa_path = d.join("ref.fa");
    write_fasta_plain(&fa_path, &[("chr1", &chr)]);
    let gff_path = d.join("ann.gff3");
    write_gff3(&gff_path, &[&g1, &g2, &g3]);

    // 样本：G_full 全长表达，G_novel 只表达 novel 跳跃异构体 E0+E2，G_unexpr 完全不表达
    let g1_tx = g1.full_transcript.clone();
    let mut g2_skip = g2.full_transcript[..320].to_vec();
    g2_skip.extend_from_slice(&g2.full_transcript[g2.full_transcript.len() - 320..]);
    let (r1, r2) = write_pe_reads(&d, &[(g1_tx.clone(), 1), (g2_skip.clone(), 1)], 20000, 100, false, 9090);

    let out = d.join("out");
    let sc = d.join("sc");
    let gdir = sc.join("out/guided");

    // ---- Run 1: bin 引擎（默认） ----
    let av_bin = base_args("fq", &r1, Some(&r2), &out, &sc, &[
        "--ref", fa_path.to_str().unwrap(),
        "--gff", gff_path.to_str().unwrap(),
        "--no-miniprot", "--no-multi-k", "--KMER_SIZE", "25",
        "--min_contig_length", "150", "--guided-min-cov", "4",
    ]);
    let args_bin = parse_args(&av_bin).unwrap();
    assert_eq!(args_bin.guided_engine, GuidedEngine::Bin);
    assert_eq!(args_bin.guided_ref_weight, 1.0);
    assert_eq!(args_bin.guided_witness_cov, 2);
    let fa1 = run_ohoutrans(&args_bin).unwrap();
    let fa1_bytes = fs::read(&fa1).unwrap();
    assert!(gdir.join("05_locus_asm.ok").is_file());
    assert!(gdir.join("locus_tx.fa").is_file());
    assert!(!gdir.join("05_locus_asm_graph.ok").exists(), "bin 引擎不应创建 graph 断点");
    assert!(!gdir.join("locus_tx_graph.fa").exists(), "bin 引擎不应创建 graph 缓存");
    assert!(gdir.join("bins").is_dir(), "只跑完一个引擎时应保留 bins 供另一个引擎复用");

    // 前置产物 mtime 记录
    let ctg_path = gdir.join("contigs.fa");
    let seg_path = gdir.join("segments.tsv");
    let rst_path = gdir.join("recruit_stats.tsv");
    assert!(ctg_path.is_file() && seg_path.is_file() && rst_path.is_file());
    let mtime = |p: &Path| fs::metadata(p).unwrap().modified().unwrap();
    let m_ctg0 = mtime(&ctg_path);
    let m_seg0 = mtime(&seg_path);
    let m_rst0 = mtime(&rst_path);
    let locus_tx_bin_bytes = fs::read(gdir.join("locus_tx.fa")).unwrap();

    std::thread::sleep(std::time::Duration::from_millis(30));

    // ---- Run 2: graph 引擎（同一 output / scratch） ----
    let mut av_graph = av_bin.clone();
    av_graph.extend([
        "--guided-engine".into(), "graph".into(),
        "--guided-ref-weight".into(), "1.5".into(),
        "--guided-witness-cov".into(), "5".into(),
    ]);
    let args_graph = parse_args(&av_graph).unwrap();
    assert_eq!(args_graph.guided_engine, GuidedEngine::Graph);
    assert_eq!(args_graph.guided_ref_weight, 1.5);
    assert_eq!(args_graph.guided_witness_cov, 5);
    let fa2 = run_ohoutrans(&args_graph).unwrap();
    assert_eq!(fa1, fa2);
    let fa2_bytes = fs::read(&fa2).unwrap();

    // 前置产物未重写（checkpoint 直接复用）
    assert_eq!(mtime(&ctg_path), m_ctg0, "graph 应复用 02_contigs 前端缓存而不重跑前端");
    assert_eq!(mtime(&seg_path), m_seg0, "graph 应复用 03_placements 定位结果");
    assert_eq!(mtime(&rst_path), m_rst0, "graph 应复用 04_recruit 招募结果");
    assert!(gdir.join("05_locus_asm_graph.ok").is_file());
    assert!(gdir.join("locus_tx_graph.fa").is_file());
    assert_eq!(fs::read(gdir.join("locus_tx.fa")).unwrap(), locus_tx_bin_bytes, "graph 不得覆盖 bin 的 locus_tx.fa");
    assert!(!gdir.join("bins").exists(), "两个引擎局组装都完成后 bins 应被清理");

    // 主 fasta / gene_trans_map / manifest 完整一致
    let check_outputs = |label: &str| {
        let seqs = fasta_seqs(&fa2);
        assert!(!seqs.is_empty(), "{label} 主 fasta 不应为空");
        let map_txt = fs::read_to_string(format!("{}.gene_trans_map", fa2.display())).unwrap();
        let map_lines: Vec<&str> = map_txt.lines().filter(|l| !l.is_empty()).collect();
        assert_eq!(map_lines.len(), seqs.len(), "{label} gene_trans_map 行数应与主 fasta 一致");
        for (_, s) in &seqs {
            assert!(s.iter().all(|&b| b != b'N'), "{label} 输出序列不得含 N");
        }
        let man = fs::read_to_string(d.join("out.ohoutrans.gene_manifest.tsv")).unwrap();
        let mut found_unexpr_missing = false;
        let mut found_full = false;
        for line in man.lines().skip(1) {
            let cols: Vec<&str> = line.split('\t').collect();
            if cols.is_empty() { continue; }
            if cols[0] == "G_unexpr" {
                found_unexpr_missing = cols.contains(&"missing");
            }
            if cols[0] == "G_full" {
                found_full = true;
            }
        }
        assert!(found_unexpr_missing, "{label} 未表达基因 G_unexpr 必须标 missing: {man}");
        assert!(found_full, "{label} manifest 应包含 G_full");
        assert!(d.join("out.ohoutrans.placements.tsv").is_file());
        assert!(d.join("out.ohoutrans.novel.fa").is_file());
        // 有参归属转录本的序列必须由样本模板碱基构成：取「在样本模板上最佳单一对齐偏移下的匹配碱基数 /
        // 该序列长度」（容忍少量单碱基测序错误而不惩罚片段长短，但对跨区域马赛克拼接给低分）
        let match_frac = |s: &[u8]| -> f64 {
            let mut best_m = 0usize;
            for tpl in [&g1_tx, &g2_skip] {
                for off in -(s.len() as i64)..(tpl.len() as i64) {
                    let lo = (0i64.max(-off)) as usize;
                    let hi = (s.len() as i64).min(tpl.len() as i64 - off).max(lo as i64) as usize;
                    if hi <= lo { continue; }
                    let mut m = 0usize;
                    for j in lo..hi {
                        if s[j] == tpl[(j as i64 + off) as usize] { m += 1; }
                    }
                    if m > best_m { best_m = m; }
                }
            }
            best_m as f64 / s.len().max(1) as f64
        };
        for (hdr, s) in &seqs {
            if hdr.contains("G_full") || hdr.contains("G_novel") {
                let mf = match_frac(s);
                assert!(mf >= 0.85, "{label} 转录本 {hdr}（长 {}）模板对齐匹配比例仅 {:.3}", s.len(), mf);
            }
        }
    };
    check_outputs("graph");
    // 未表达基因在主 fasta 里不应有任何转录本
    for (h, _) in fasta_seqs(&fa2) {
        assert!(!h.contains("G_unexpr"), "G_unexpr 未表达却出现在主 fasta: {h}");
    }

    // ---- Run 3: 切回 bin，命中自己的缓存，主产物逐字节还原为 Run 1 ----
    std::thread::sleep(std::time::Duration::from_millis(30));
    let args_bin_again = parse_args(&av_bin).unwrap();
    let fa3 = run_ohoutrans(&args_bin_again).unwrap();
    assert_eq!(fs::read(&fa3).unwrap(), fa1_bytes, "切回 bin 应命中 locus_tx.fa 缓存并还原与 Run 1 完全相同的主 fasta");
    assert_eq!(mtime(&ctg_path), m_ctg0);
    assert!(!fa2_bytes.is_empty());
}

#[test]
fn guided_engine_cli_validation_and_defaults() {
    let mk = |extra: &[&str]| -> Vec<String> {
        let mut v = vec![
            "--seqType", "fq", "--left", "a.fq", "--right", "b.fq",
            "--max_memory", "4G", "--output", "o",
        ];
        v.extend(extra.iter().copied());
        v.into_iter().map(String::from).collect()
    };
    use ohoutrans::GuidedEngine;

    assert!(parse_args(&mk(&["--ref", "r.fa", "--guided-engine", "foo"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--guided-ref-weight", "-1"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--guided-ref-weight", "NaN"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--guided-ref-weight", "inf"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--guided-witness-cov", "0"])).is_err());

    let d = parse_args(&mk(&["--ref", "r.fa"])).unwrap();
    assert_eq!(d.guided_engine, GuidedEngine::Bin, "A/B 实测期间默认引擎保持 bin");
    assert_eq!(d.guided_ref_weight, 1.0);
    assert_eq!(d.guided_witness_cov, 2);

    let g = parse_args(&mk(&["--ref", "r.fa", "--guided-engine", "graph", "--guided-ref-weight", "0", "--guided-witness-cov", "1"])).unwrap();
    assert_eq!(g.guided_engine, GuidedEngine::Graph);
    assert_eq!(g.guided_ref_weight, 0.0);
    assert_eq!(g.guided_witness_cov, 1);

    // 经典 de novo 传 graph 引擎参数：parse_args 不报错，ref_path 为 None 时经典分支不读 guided_engine
    let c = parse_args(&mk(&["--guided-engine", "graph"])).unwrap();
    assert!(c.ref_path.is_none());
    assert_eq!(c.guided_engine, GuidedEngine::Graph);
}


#[test]
fn unrecruited_reads_de_novo_miniprot_rescue_e2e() {
    // 无 miniprot 的环境跳过真实比对集成测试（单测仍覆盖 cs 拆解纯逻辑）
    if std::process::Command::new("miniprot").arg("--version").output().is_err() {
        eprintln!("miniprot not on PATH, skip real-miniprot unrec rescue e2e");
        return;
    }

    let d = tmpdir("unrec_rescue");
    let s1 = cds_for_aa(220, &mut Rng(2026));
    let ref_p = d.join("ref_gene.fa");
    write_fasta_plain(&ref_p, &[("RefProtGene", &s1)]);
    let (r1, r2) = write_pe_reads(&d, &[(s1.clone(), 1)], 9000, 100, false, 777);

    // 前端 contigs 给一条无关随机序列 → 定位到 GProt 的 contig 为 0
    let random_c = Rng(8888).dna(400);
    let ctg_p = d.join("front_ctg.fa");
    write_fasta_plain(&ctg_p, &[("unrelated_ctg", &random_c)]);

    let common_extra = [
        "--ref", ref_p.to_str().unwrap(),
        "--guided-contigs", ctg_p.to_str().unwrap(),
        // 把 DNA 招募阈值抬到不可能的 50：保证 bins 招募不到 reads，专门隔离测试未招募救援通道
        "--guided-read-min-anchors", "50",
        "--min_contig_length", "150",
        "--unrec-min-contig", "100",
        "--no-miniprot",
    ];
    // 注意 common_extra 里不放 --no-miniprot（上面只是写常量模板，下面显式组装去掉它）
    let base_extra = [
        "--ref", ref_p.to_str().unwrap(),
        "--guided-contigs", ctg_p.to_str().unwrap(),
        "--guided-read-min-anchors", "50",
        "--min_contig_length", "150",
        "--unrec-min-contig", "100",
    ];
    let _ = common_extra;

    // Run A：默认开启未招募救援（miniprot 走 PATH）→ 应把 GProt 找回
    let out_a = d.join("out_a");
    let sc_a = d.join("sc_a");
    let av_a = base_args("fq", &r1, Some(&r2), &out_a, &sc_a, &base_extra);
    let args_a = parse_args(&av_a).unwrap();
    assert!(args_a.unrec_rescue, "unrec_rescue 默认应为 true");
    let fa_a = run_ohoutrans(&args_a).unwrap();
    let map_a = fs::read_to_string(format!("{}.gene_trans_map", fa_a.display())).unwrap();
    let ga_rows: Vec<&str> = map_a.lines().filter(|l| l.starts_with("RefProtGene\t")).collect();
    assert!(!ga_rows.is_empty(), "默认未招募救援应在 bins 无招募 reads 时找回 GProt: map={map_a}");

    // 校验救援路径碱基来自样本序列 s1（存在 >=60bp 精确子串匹配）
    let seqs_a = fasta_seqs(&fa_a);
    let mut any_sample_match = false;
    for (h, s) in &seqs_a {
        if h.starts_with("RefProtGene_i") {
            for w in s.windows(60) {
                if find_subslice(&s1, w).is_some() {
                    any_sample_match = true;
                    break;
                }
            }
            assert!(s.iter().all(|&b| b != b'N'), "输出不得含 N");
        }
    }
    assert!(any_sample_match, "救援恢复的路径应与样本 s1 有长精确片段匹配");

    let man_a = fs::read_to_string(d.join("out_a.ohoutrans.gene_manifest.tsv")).unwrap();
    assert!(man_a.lines().any(|l| l.starts_with("RefProtGene\t") && !l.contains("\tmissing\t")), "manifest 不应标 missing: {man_a}");

    let gdir_a = sc_a.join("out_a/guided");
    assert!(gdir_a.join("04b_unrec_rescue.ok").is_file());
    assert!(gdir_a.join("unrec_candidates.fa").is_file());
    assert!(gdir_a.join("unrecruited").is_dir(), "--no_cleanup 默认下只跑一个引擎时未招募分片保留供续跑");

    // 同 scratch 重跑应命中所有 checkpoint 且主 fasta 字节一致
    let fa_a2 = run_ohoutrans(&args_a).unwrap();
    assert_eq!(fs::read(&fa_a2).unwrap(), fs::read(&fa_a).unwrap(), "续跑命中缓存产物应逐字节一致");

    // Run B：加 --no-unrec-rescue 全新目录重跑 → bins 无 reads 且不应有未招募救援，GProt 应为 missing / 0 转录本
    let out_b = d.join("out_b");
    let sc_b = d.join("sc_b");
    let mut av_b = base_args("fq", &r1, Some(&r2), &out_b, &sc_b, &base_extra);
    av_b.push("--no-unrec-rescue".into());
    let args_b = parse_args(&av_b).unwrap();
    assert!(!args_b.unrec_rescue);
    let fa_b = run_ohoutrans(&args_b).unwrap();
    let map_b = fs::read_to_string(format!("{}.gene_trans_map", fa_b.display())).unwrap();
    assert!(!map_b.lines().any(|l| l.starts_with("RefProtGene\t")), "--no-unrec-rescue 时 bins 空不应恢复出 GProt: map_b={map_b}");
    let man_b = fs::read_to_string(d.join("out_b.ohoutrans.gene_manifest.tsv")).unwrap();
    assert!(man_b.lines().any(|l| l.starts_with("RefProtGene\t") && l.contains("\tmissing\t")), "Run B manifest 应标 missing: {man_b}");
    let _ = fa_b;
}

#[test]
fn unrec_rescue_cli_validation() {
    let mk = |extra: &[&str]| -> Vec<String> {
        let mut v = vec![
            "--seqType", "fq", "--left", "a.fq", "--right", "b.fq",
            "--max_memory", "4G", "--output", "o",
        ];
        v.extend(extra.iter().copied());
        v.into_iter().map(String::from).collect()
    };
    assert!(parse_args(&mk(&["--ref", "r.fa", "--unrec-min-contig", "10"])).is_err());
    let d = parse_args(&mk(&["--ref", "r.fa"])).unwrap();
    assert!(d.unrec_rescue && d.unrec_min_contig == 120);
    let n = parse_args(&mk(&["--ref", "r.fa", "--no-unrec-rescue", "--unrec-min-contig", "150"])).unwrap();
    assert!(!n.unrec_rescue && n.unrec_min_contig == 150);
    // 经典无 --ref 下传未招募救援参数只警告忽略、不报错
    let c = parse_args(&mk(&["--no-unrec-rescue", "--unrec-min-contig", "100"])).unwrap();
    assert!(c.ref_path.is_none());
}


#[test]
fn contig_recruit_cli_validation_and_default() {
    let mk = |extra: &[&str]| -> Vec<String> {
        let mut v = vec![
            "--seqType", "fq", "--left", "a.fq", "--right", "b.fq",
            "--max_memory", "4G", "--output", "o",
        ];
        v.extend(extra.iter().copied());
        v.into_iter().map(String::from).collect()
    };
    use ohoutrans::ContigRecruitMode;
    let d = parse_args(&mk(&["--ref", "r.fa"])).unwrap();
    assert_eq!(d.guided_contig_recruit, ContigRecruitMode::Auto);
    assert_eq!(d.guided_contig_min_anchors, 8);
    let n = parse_args(&mk(&["--ref", "r.fa", "--no-contig-recruit", "--contig-recruit-min-anchors", "12"])).unwrap();
    assert_eq!(n.guided_contig_recruit, ContigRecruitMode::Off);
    assert_eq!(n.guided_contig_min_anchors, 12);
    let f = parse_args(&mk(&["--ref", "r.fa", "--contig-recruit", "on"])).unwrap();
    assert_eq!(f.guided_contig_recruit, ContigRecruitMode::On);
    assert!(parse_args(&mk(&["--ref", "r.fa", "--contig-recruit", "foo"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--contig-recruit", "on", "--no-contig-recruit"])).is_err());
    assert!(parse_args(&mk(&["--ref", "r.fa", "--contig-recruit-min-anchors", "1"])).is_err());
    let c = parse_args(&mk(&["--no-contig-recruit"])).unwrap();
    assert!(c.ref_path.is_none());
}
