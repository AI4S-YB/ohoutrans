//! ohoutrans 有参（参考引导）转录组组装模式主编排。
//!
//! 路线（非 Trinity bowtie `--genome_guided`）：
//! 1. 解析参考（基因组+GFF3/GTF，或参考转录本/CDS FASTA）并建立 locus exonic 坐标与外显子/junction/蛋白锚点；
//! 2. 复用 ohoutrans 前端（归一化 + multi-k k-mer 计数 + inchworm）得到纯 reads 决定的 de novo contigs（可用
//!    `--guided-contigs` 直接给定跳过）；
//! 3. 三通道把 contig 定位到参考基因位点：DNA locus-unique k-mer 对角簇（margin 防旁系）→ 纯 Rust 6 帧蛋白 AA k-mer
//!    → miniprot 拼接收纳（`cs` 无缺口块，唯一外部工具；默认 PATH 找不到时醒目 WARNING 跳过并继续）；
//! 4. 原始 reads 按 locus-unique 锚点投票流式分箱到 64 个位点 bin 文件（PE mate 合并投票、跨基因 mate 对交叉桥接）；
//! 5. 每个基因位点内部对「招募到的 reads + 定位到该位点的 contig 片段」做多 isoform 组装（`--guided-engine bin|graph`：
//!    `bin` = IRKE 干净 contig + 局部 unitig 流分解（默认）；`graph` = 参考外显子/junction 骨架进图 + 双证据 best-first
//!    加权路径搜索 + 逐碱基样本见证切分），两种引擎序列都全来自样本、不填未见证参考碱基，按 `<gene_id>_i<N>` 命名；
//! 6. 落盘与经典一致命名的 `<out>.ohoutrans.fasta`、精确两列 `<out>.ohoutrans.fasta.gene_trans_map`、`regroup`
//!    默认侧车，以及有参专属 `<out>.ohoutrans.gene_manifest.tsv`（`full`≥90%/`partial`/`missing`）、
//!    `<out>.ohoutrans.placements.tsv` 与 `<out>.ohoutrans.novel.fa`。

pub(crate) mod anchors;
pub(crate) mod graph_decode;
pub(crate) mod kmer2;
pub(crate) mod local_graph;
pub(crate) mod miniprot;
pub(crate) mod recruit;
pub(crate) mod unrecovered;
pub(crate) mod reference;

use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use ohoutrans_common::error::CommonError;
use rayon::prelude::*;
use rustc_hash::FxHashSet;

use crate::args::{GuidedEngine, OhoutransArgs, SeqType};
use crate::checkpoint::{checkpoint_exists, run_with_checkpoint};
use crate::orchestrate::run_contig_frontend;
use crate::regroup::maybe_regroup;
use anchors::{
    dna_place_contig, AnchorScratch, ContigSegment, LocusIndex, ProteinIndex, ProteinScratch,
    SegSource,
};
use local_graph::{assemble_locus, coverage_on_locus, LocusGraphParams, LocusScratch};
use miniprot::{resolve_miniprot, run_miniprot_channel, MiniprotParams};
use reference::{build_catalog, read_fasta_flat, RefCatalog, SeqList};

fn to_abs(p: &Path) -> PathBuf {
    if p.is_absolute() {
        p.to_path_buf()
    } else {
        std::env::current_dir()
            .unwrap_or_else(|_| PathBuf::from("."))
            .join(p)
    }
}

fn write_wrapped_seq(w: &mut impl Write, seq: &[u8]) -> Result<(), CommonError> {
    for chunk in seq.chunks(60) {
        w.write_all(chunk)?;
        w.write_all(b"\n")?;
    }
    Ok(())
}

fn save_contig_fasta_cache(path: &Path, fa: &reference::FlatFasta) -> Result<(), CommonError> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    for i in 0..fa.len() {
        w.write_all(b">")?;
        w.write_all(fa.name(i).as_bytes())?;
        w.write_all(b"\n")?;
        write_wrapped_seq(&mut w, fa.seq(i))?;
    }
    w.flush()?;
    Ok(())
}

fn write_contig_segments_tsv(path: &Path, segs: &[ContigSegment]) -> Result<(), CommonError> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    w.write_all(b"#contig_idx\tlocus_idx\tctg_pos_fwd\tlen\tminus\tlocus_start\tanchors\tsource\n")?;
    for s in segs {
        let ls = s.locus_start.map(|x| x as i64).unwrap_or(-1);
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            s.contig_idx,
            s.locus_idx,
            s.ctg_pos_fwd,
            s.len,
            if s.minus { 1 } else { 0 },
            ls,
            s.anchors,
            s.source.label()
        )?;
    }
    w.flush()?;
    Ok(())
}

fn load_contig_segments_tsv(path: &Path) -> Result<Vec<ContigSegment>, CommonError> {
    let f = File::open(path)?;
    let br = BufReader::new(f);
    let mut out = Vec::new();
    for line in br.lines() {
        let line = line?;
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 8 {
            return Err(CommonError::Parse(format!("segments.tsv 行列数错误: {line}")));
        }
        let parse_u32 = |s: &str| -> Result<u32, CommonError> {
            s.parse::<u32>()
                .map_err(|_| CommonError::Parse(format!("segments.tsv 数值错误: {line}")))
        };
        let ls: i64 = f[5]
            .parse()
            .map_err(|_| CommonError::Parse(format!("segments.tsv locus_start 错误: {line}")))?;
        out.push(ContigSegment {
            contig_idx: parse_u32(f[0])?,
            locus_idx: parse_u32(f[1])?,
            ctg_pos_fwd: parse_u32(f[2])?,
            len: parse_u32(f[3])?,
            minus: f[4] == "1",
            locus_start: if ls >= 0 { Some(ls as u32) } else { None },
            anchors: parse_u32(f[6])?,
            source: SegSource::parse(f[7])
                .ok_or_else(|| CommonError::Parse(format!("segments.tsv source 非法: {line}")))?,
        });
    }
    Ok(out)
}

fn write_recruit_stats_tsv(path: &Path, pairs_seen: u64, items_written: u64, per_locus: &[u32]) -> Result<(), CommonError> {
    let f = File::create(path)?;
    let mut w = BufWriter::new(f);
    writeln!(w, "#summary\t{pairs_seen}\t{items_written}")?;
    for (li, &n) in per_locus.iter().enumerate() {
        if n > 0 {
            writeln!(w, "{li}\t{n}")?;
        }
    }
    w.flush()?;
    Ok(())
}

fn load_recruit_per_locus(path: &Path, n_loci: usize) -> Result<Vec<u32>, CommonError> {
    let f = File::open(path)?;
    let br = BufReader::new(f);
    let mut per = vec![0u32; n_loci];
    for line in br.lines() {
        let line = line?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() >= 2 {
            if let (Ok(li), Ok(n)) = (f[0].parse::<usize>(), f[1].parse::<u32>()) {
                if li < n_loci {
                    per[li] = n;
                }
            }
        }
    }
    Ok(per)
}

/// 有参引导模式入口（`orchestrate::run_ohoutrans` 在 `args.ref_path.is_some()` 时分派到这里）。
pub fn run_guided(args: &OhoutransArgs) -> Result<PathBuf, CommonError> {
    let ref_fasta = args
        .ref_path
        .as_ref()
        .ok_or_else(|| CommonError::Parse("guided 模式缺少 --ref".to_string()))?;

    // ---- 0. miniprot 提前预检（跑重活之前给出明确结论） ----
    let mut miniprot_bin: Option<PathBuf> = None;
    if args.miniprot {
        match resolve_miniprot(&args.miniprot_bin) {
            Some(bin) => miniprot_bin = Some(bin),
            None => {
                if args.miniprot_bin_explicit {
                    return Err(CommonError::Parse(format!(
                        "--miniprot-bin 指定的 miniprot 不存在或不可执行: {}",
                        args.miniprot_bin
                    )));
                }
                eprintln!(
                    "WARNING: 未在 PATH 找到 miniprot——本次有参组装将跳过 miniprot 第三通道（DNA locus-unique k-mer 与纯 Rust 蛋白锚点通道照常运行）。\n\
                     安装方法：conda install -c bioconda miniprot=0.18（或直接用仓库 environment.yml），或用 --miniprot-bin <路径> 指定；加 --no-miniprot 可关闭本提示。"
                );
            }
        }
    }

    let outdir_abs = to_abs(&args.output);
    let workdir = crate::orchestrate::resolve_workdir(args, &outdir_abs);
    let guided_dir = workdir.join("guided");
    fs::create_dir_all(&outdir_abs)?;
    fs::create_dir_all(&guided_dir)?;

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.cpu.max(1))
        .build()
        .map_err(|e| CommonError::Parse(format!("有参模式 rayon 池创建失败: {e}")))?;

    // ---- 1. 参考目录与锚点索引（每次确定性重建内存索引，保证参数新鲜） ----
    eprintln!("-- ohoutrans | 有参：解析参考并构建锚点索引");
    let catalog: RefCatalog = pool.install(|| {
        build_catalog(ref_fasta, args.gff.as_deref(), args.ref_gene_map.as_deref(), args.guided_seed_k)
    })?;
    let n_loci = catalog.loci.len();
    // 所有并行索引构建必须包在 pool.install 内：否则 par_iter 会落到 rayon 默认全局池，
    // 在本机初始化 num_cpus（如 128）个 worker 并常驻到进程退出，违反 --CPU 限制。
    let locus_index = pool.install(|| LocusIndex::build(&catalog, args.guided_seed_k));
    let protein_index = if args.guided_protein_k >= 2 {
        Some(pool.install(|| ProteinIndex::build(&catalog, args.guided_protein_k)))
    } else {
        None
    };
    if locus_index.is_empty() {
        eprintln!("WARNING: locus-unique DNA 锚点索引为空（参考基因过短或相互高度重复）——DNA 锚点定位与 read 招募将主要依赖蛋白/miniprot 或 contig 片段");
    }
    eprintln!(
        "-- ohoutrans | 有参：参考基因 {} 个（{}），locus-unique 锚点 k-mer {} 个",
        n_loci,
        if catalog.is_genome { "基因组+GFF" } else { "参考转录本/CDS FASTA" },
        locus_index.len()
    );

    // 防串参考保护：同一 scratch 已记录过基因列表则必须与本次一致
    let locus_ids_file = guided_dir.join("locus_ids.tsv");
    let cur_ids: Vec<&str> = catalog.loci.iter().map(|l| l.id.as_str()).collect();
    if locus_ids_file.is_file() {
        let prev = fs::read_to_string(&locus_ids_file)?;
        let prev_ids: Vec<&str> = prev.lines().collect();
        if prev_ids != cur_ids {
            return Err(CommonError::Parse(format!(
                "有参模式检测到 scratch（{}）中上次的参考基因列表与本次 --ref/--gff 不一致！为避免新旧参考结果混串，请更换 --output 或清理该 scratch 目录后重跑。",
                workdir.display()
            )));
        }
    } else {
        let mut s = String::new();
        for id in &cur_ids {
            s.push_str(id);
            s.push('\n');
        }
        fs::write(&locus_ids_file, s)?;
    }

    // ---- 2. de novo contigs ----
    let contigs_ok = guided_dir.join("02_contigs.ok");
    let contigs_cache = guided_dir.join("contigs.fa");
    let contigs: reference::FlatFasta = if checkpoint_exists(&contigs_ok) && contigs_cache.is_file() {
        eprintln!("---- ohoutrans checkpoint found, skipping: {}", contigs_ok.display());
        read_fasta_flat(&contigs_cache)?
    } else {
        run_with_checkpoint(&contigs_ok, "Guided de novo contigs (front-end or --guided-contigs)", || {
            if let Some(gc) = &args.guided_contigs {
                let flat = read_fasta_flat(gc)?;
                save_contig_fasta_cache(&contigs_cache, &flat)?;
            } else {
                let fe_dir = guided_dir.join("frontend");
                let fe_outdir = fe_dir.join("out");
                let fe = run_contig_frontend(args, &fe_outdir, &fe_dir)?;
                let flat = read_fasta_flat(&fe.iworm_fa)?;
                save_contig_fasta_cache(&contigs_cache, &flat)?;
            }
            Ok(())
        })?;
        read_fasta_flat(&contigs_cache)?
    };
    eprintln!("-- ohoutrans | 有参：de novo contig 数 = {}", contigs.len());

    // ---- 3. 三通道定位 contig ----
    let placements_ok = guided_dir.join("03_placements.ok");
    let segments_tsv = guided_dir.join("segments.tsv");
    if checkpoint_exists(&placements_ok) && segments_tsv.is_file() {
        eprintln!("---- ohoutrans checkpoint found, skipping: {}", placements_ok.display());
    } else {
        if segments_tsv.exists() {
            let _ = fs::remove_file(&segments_tsv);
        }
        // 3a. DNA locus-unique k-mer 通道（worker 复用 AnchorScratch）
        let dna_folded: (Vec<ContigSegment>, AnchorScratch) = pool.install(|| {
            (0..contigs.len())
                .into_par_iter()
                .fold(
                    || (Vec::<ContigSegment>::new(), AnchorScratch::new()),
                    |(mut acc, mut sc), ci| {
                        let got = dna_place_contig(
                            ci,
                            contigs.seq(ci),
                            &locus_index,
                            args.guided_min_anchors,
                            args.guided_min_margin,
                            args.guided_cluster_tol,
                            &mut sc,
                        );
                        acc.extend(got);
                        (acc, sc)
                    },
                )
                .reduce(
                    || (Vec::<ContigSegment>::new(), AnchorScratch::new()),
                    |(mut va, sa), (vb, _sb)| {
                        va.extend(vb);
                        (va, sa)
                    },
                )
        });
        let mut segs_all = dna_folded.0;

        let mut placed_all = vec![false; contigs.len()];
        for s in &segs_all {
            if (s.contig_idx as usize) < contigs.len() {
                placed_all[s.contig_idx as usize] = true;
            }
        }

        // 3b. 纯 Rust 蛋白 AA k-mer 通道（只补 DNA 未定位 contig）
        if let Some(pidx) = &protein_index {
            let unplaced: Vec<usize> = (0..contigs.len()).filter(|&ci| !placed_all[ci]).collect();
            let prot_found: Vec<Option<ContigSegment>> = pool.install(|| {
                unplaced
                    .par_iter()
                    .map_init(ProteinScratch::new, |psc, &ci| {
                        let ctg = contigs.seq(ci);
                        pidx.place_contig(
                            ctg,
                            &catalog,
                            args.guided_min_anchors,
                            args.guided_min_margin,
                            psc,
                        )
                        .map(|(li, minus, anc)| ContigSegment {
                            contig_idx: ci as u32,
                            locus_idx: li as u32,
                            ctg_pos_fwd: 0,
                            len: ctg.len() as u32,
                            minus,
                            locus_start: None,
                            anchors: anc as u32,
                            source: SegSource::Protein,
                        })
                    })
                    .collect()
            });
            let mut n_prot = 0usize;
            for s in prot_found.into_iter().flatten() {
                placed_all[s.contig_idx as usize] = true;
                segs_all.push(s);
                n_prot += 1;
            }
            eprintln!("-- ohoutrans | 有参：蛋白锚点通道补定位 contig {n_prot} 个");
        }

        // 3c. miniprot 第三通道（补前两路未定位 contig）
        if let Some(bin) = &miniprot_bin {
            let mp_params = MiniprotParams {
                bin: bin.clone(),
                cpu: args.cpu.max(1),
                min_contig: args.miniprot_min_contig,
                min_block: 24,
                max_intron: args.miniprot_max_intron,
                keep_frac: args.miniprot_keep_frac,
            };
            let (mp_segs, st) = run_miniprot_channel(
                &catalog,
                &contigs.seqs,
                &placed_all,
                &mp_params,
                &guided_dir,
                args.no_cleanup,
            )?;
            eprintln!(
                "-- ohoutrans | 有参：miniprot 第三通道用 {} 条参考蛋白比对未定位 contig {} 个（PAF {} 条），切出 piece {} 块，救回 contig {} 个",
                st.n_queries, st.n_target_contigs, st.n_paf_records, st.n_pieces, st.n_rescued_contigs
            );
            segs_all.extend(mp_segs);
        }

        segs_all.sort_by_key(|s| (s.locus_idx, s.contig_idx, s.ctg_pos_fwd));
        write_contig_segments_tsv(&segments_tsv, &segs_all)?;
        run_with_checkpoint(&placements_ok, "Guided contig placement done", || Ok(()))?;
    }

    let all_segments = load_contig_segments_tsv(&segments_tsv)?;
    let mut placed_contig = vec![false; contigs.len()];
    for s in &all_segments {
        if (s.contig_idx as usize) < contigs.len() {
            placed_contig[s.contig_idx as usize] = true;
        }
    }

    // ---- 4. 原始 reads 招募分箱（开启未招募救援时同时把未招募 reads 互补分片） ----
    let recruit_ok = guided_dir.join("04_recruit.ok");
    let bins_dir = guided_dir.join("bins");
    let recruit_stats_tsv = guided_dir.join("recruit_stats.tsv");
    let unrec_dir = guided_dir.join("unrecruited");
    let unrec_capture_needed = args.unrec_rescue && args.miniprot && miniprot_bin.is_some();
    let recruit_mode_file = guided_dir.join("recruit_mode.txt");
    // auto 模式按「非 DNA 通道单独定位的 contig 占比」判定跨物种分歧：本种/近缘种占比低保持 DNA 招募，
    // 跨物种分歧大时蛋白/miniprot 补定位占比升高则自动开启 contig 中介投票。
    let mut any_placed_ctg = vec![false; contigs.len()];
    let mut dna_placed_ctg = vec![false; contigs.len()];
    for s in &all_segments {
        let ci = s.contig_idx as usize;
        if ci < contigs.len() {
            any_placed_ctg[ci] = true;
            if matches!(s.source, anchors::SegSource::Dna) {
                dna_placed_ctg[ci] = true;
            }
        }
    }
    let n_placed_any = any_placed_ctg.iter().filter(|&&b| b).count();
    let n_placed_dna = dna_placed_ctg.iter().filter(|&&b| b).count();
    drop(any_placed_ctg);
    drop(dna_placed_ctg);
    let non_dna_frac = (n_placed_any.saturating_sub(n_placed_dna)) as f64 / n_placed_any.max(1) as f64;
    let contig_recruit_active = resolve_contig_recruit(args.guided_contig_recruit, non_dna_frac);
    let contig_bridge_active = resolve_contig_recruit(args.guided_contig_bridge, non_dna_frac);
    eprintln!(
        "-- ohoutrans | contig 中介投票招募：模式 {:?}，非 DNA 单独定位 contig 占比 {:.2}%，本次生效 = {}",
        args.guided_contig_recruit,
        non_dna_frac * 100.0,
        if contig_recruit_active { "开启" } else { "关闭" }
    );
    eprintln!(
        "-- ohoutrans | 完整 contig 桥接（bin 引擎）：模式 {:?}，非 DNA 单独定位 contig 占比 {:.2}%，本次生效 = {}",
        args.guided_contig_bridge,
        non_dna_frac * 100.0,
        if contig_bridge_active { "开启" } else { "关闭" }
    );
    let recruit_mode_cur = format!("contig_recruit={}\n", if contig_recruit_active { 1 } else { 0 });
    let contig_index_opt: Option<recruit::ContigAnchorIndex> = if contig_recruit_active {
        let idx = recruit::ContigAnchorIndex::build(&all_segments, &contigs.seqs, args.guided_seed_k);
        eprintln!(
            "-- ohoutrans | 有参：样本 contig 中介锚点索引 {} 个位点唯一 k-mer（k={}）",
            idx.len(), args.guided_seed_k
        );
        Some(idx)
    } else {
        None
    };
    let mode_file_ok = fs::read_to_string(&recruit_mode_file)
        .map(|s| s == recruit_mode_cur)
        .unwrap_or(false);
    if checkpoint_exists(&recruit_ok)
        && recruit::bins_dir_complete(&bins_dir)
        && recruit_stats_tsv.is_file()
        && (!unrec_capture_needed || recruit::unrec_shards_complete(&unrec_dir))
        && mode_file_ok
    {
        eprintln!("---- ohoutrans checkpoint found, skipping: {}", recruit_ok.display());
    } else {
        let is_fq = args.seq_type == SeqType::Fq;
        let st = recruit::run_recruit_with_unrec(
            &args.left,
            &args.right,
            &args.single,
            is_fq,
            &locus_index,
            n_loci,
            args.guided_read_min_anchors,
            args.guided_min_margin,
            args.guided_max_reads_per_locus,
            &bins_dir,
            &pool,
            if unrec_capture_needed { Some(unrec_dir.as_path()) } else { None },
            contig_index_opt.as_ref(),
            args.guided_contig_min_anchors,
        )?;
        write_recruit_stats_tsv(&recruit_stats_tsv, st.pairs_seen, st.items_written, &st.per_locus_items)?;
        fs::write(&recruit_mode_file, &recruit_mode_cur)?;
        run_with_checkpoint(&recruit_ok, "Guided read recruitment done", || Ok(()))?;
        eprintln!(
            "-- ohoutrans | 有参：原始输入 {} 对/条记录中招募写入 {} 个分箱条目，未招募记录 {} 条（互补分片）",
            st.pairs_seen, st.items_written, st.unrec_items
        );
    }

    drop(contig_index_opt); // 招募完成后立即释放样本 contig 索引内存

    // ---- 4b. 未招募 reads 救援：自行 de novo 成样本 contig，再用 miniprot 参考蛋白拆解近参考路径 ----
    let unrec_ok = guided_dir.join("04b_unrec_rescue.ok");
    let unrec_cand_fa = guided_dir.join("unrec_candidates.fa");
    let unrec_pieces_fa = guided_dir.join("unrec_pieces.fa");
    if unrec_capture_needed && miniprot_bin.is_some() {
        if checkpoint_exists(&unrec_ok) && unrec_cand_fa.is_file() && unrec_pieces_fa.is_file() {
            eprintln!("---- ohoutrans checkpoint found, skipping: {}", unrec_ok.display());
        } else {
            let rparams = unrecovered::UnrecRescueParams {
                k: args.guided_local_k,
                min_cov: args.guided_min_cov,
                min_contig: args.unrec_min_contig,
                min_path_len: args.min_contig_length,
                min_block: 24,
                keep_frac: args.miniprot_keep_frac,
                miniprot_bin: miniprot_bin.clone().unwrap_or_else(|| PathBuf::from("miniprot")),
                max_intron: args.miniprot_max_intron,
                cpu: args.cpu.max(1),
                no_cleanup: args.no_cleanup,
            };
            let st = unrecovered::run_unrec_rescue(
                &catalog,
                &unrec_dir,
                &unrec_cand_fa,
                &unrec_pieces_fa,
                &guided_dir.join("unrec_miniprot"),
                &rparams,
                &pool,
            )?;
            run_with_checkpoint(&unrec_ok, "Guided unrecruited-read de novo + miniprot rescue done", || Ok(()))?;
            eprintln!(
                "-- ohoutrans | 未招募救援：载入未招募序列 {} 条 → de novo unitig {} 条（去重 {}）→ miniprot（严格路径+宽松块）比对 {} 条记录，外显子块 {} 个喂入局部组装，长路径候选 {} 条（涉及 {} 个位点）",
                st.unrec_reads_loaded, st.unitigs_raw, st.unitigs_unique,
                st.miniprot_paf_records, st.pieces_emitted, st.paths_written, st.loci_with_paths
            );
        }
    } else {
        // 关闭救援或未启用 miniprot 时写空候选文件并清掉旧 ok，避免下次开启时误命中空结果缓存
        fs::write(&unrec_cand_fa, b"")?;
        fs::write(&unrec_pieces_fa, b"")?;
        let _ = fs::remove_file(&unrec_ok);
    }

    let mut unrec_per_locus: Vec<Vec<Vec<u8>>> = (0..n_loci).map(|_| Vec::new()).collect();
    {
        let ufa = read_fasta_flat(&unrec_cand_fa)?;
        for i in 0..ufa.len() {
            let h = ufa.name(i);
            let p0 = h.split(['\t', ' ']).next().unwrap_or(h);
            let li: usize = p0.strip_prefix('L').unwrap_or(p0).parse().map_err(|_| {
                CommonError::Parse(format!("unrec_candidates.fa header 非法: {h}"))
            })?;
            if li < n_loci {
                unrec_per_locus[li].push(ufa.seq(i).to_vec());
            }
        }
    }

    let unrec_pieces_flat = read_fasta_flat(&unrec_pieces_fa)?;
    let mut unrec_piece_range: Vec<(usize, usize)> = vec![(0, 0); n_loci];
    {
        let mut last_li: Option<usize> = None;
        let mut start_i = 0usize;
        for i in 0..unrec_pieces_flat.len() {
            let h = unrec_pieces_flat.name(i);
            let p0 = h.split(['\t', ' ']).next().unwrap_or(h);
            let li: usize = p0.strip_prefix('L').unwrap_or(p0).parse().map_err(|_| {
                CommonError::Parse(format!("unrec_pieces.fa header 非法: {h}"))
            })?;
            if li >= n_loci {
                return Err(CommonError::Parse(format!("unrec_pieces.fa locus 越界: {li}")));
            }
            if last_li != Some(li) {
                if let Some(prev) = last_li {
                    unrec_piece_range[prev] = (start_i, i);
                }
                last_li = Some(li);
                start_i = i;
            }
        }
        if let Some(prev) = last_li {
            unrec_piece_range[prev] = (start_i, unrec_pieces_flat.len());
        }
    }

    // ---- 5. 位点局部组装与多 isoform（bin / graph 双引擎并存，前置产物共用、局组装缓存与断点隔离） ----
    let (locus_asm_ok, locus_tx_fa, other_locus_asm_ok) = match args.guided_engine {
        GuidedEngine::Bin => (
            guided_dir.join("05_locus_asm.ok"),
            guided_dir.join("locus_tx.fa"),
            guided_dir.join("05_locus_asm_graph.ok"),
        ),
        GuidedEngine::Graph => (
            guided_dir.join("05_locus_asm_graph.ok"),
            guided_dir.join("locus_tx_graph.fa"),
            guided_dir.join("05_locus_asm.ok"),
        ),
    };
    eprintln!(
        "-- ohoutrans | 有参位点解图引擎: {}（{}）",
        match args.guided_engine { GuidedEngine::Bin => "bin", GuidedEngine::Graph => "graph" },
        match args.guided_engine {
            GuidedEngine::Bin => "后置分箱 + 局部位点图",
            GuidedEngine::Graph => "参考骨架进图 + 双证据加权解图 + 样本见证门控",
        }
    );
    // 若未招募候选比 locus_tx 新（例如刚开启救援或重算过救援），强制重跑 Stage 5 把候选并入
    let tx_newer_than_unrec = match (
        fs::metadata(&locus_tx_fa).and_then(|m| m.modified()),
        fs::metadata(&unrec_cand_fa).and_then(|m| m.modified()),
        fs::metadata(&unrec_pieces_fa).and_then(|m| m.modified()),
    ) {
        (Ok(a), Ok(b), Ok(c)) => a >= b && a >= c,
        _ => false,
    };
    let cb_mode_file = guided_dir.join("contig_bridge_mode.txt");
    let cb_mode_cur = format!("contig_bridge={}\n", if contig_bridge_active { 1 } else { 0 });
    let cb_mode_ok = fs::read_to_string(&cb_mode_file)
        .map(|s| s == cb_mode_cur)
        .unwrap_or(false);
    if checkpoint_exists(&locus_asm_ok) && locus_tx_fa.is_file() && tx_newer_than_unrec && cb_mode_ok {
        eprintln!("---- ohoutrans checkpoint found, skipping: {}", locus_asm_ok.display());
    } else {
        if checkpoint_exists(&locus_asm_ok) {
            let _ = fs::remove_file(&locus_asm_ok);
        }
        match args.guided_engine {
            GuidedEngine::Bin => run_locus_assembly_to_file(
                args,
                &catalog,
                &contigs,
                &all_segments,
                &bins_dir,
                n_loci,
                &pool,
                &locus_tx_fa,
                &unrec_per_locus,
                &unrec_pieces_flat,
                &unrec_piece_range,
                contig_bridge_active,
            )?,
            GuidedEngine::Graph => run_locus_assembly_graph_to_file(
                args,
                &catalog,
                &contigs,
                &all_segments,
                &bins_dir,
                n_loci,
                &pool,
                &locus_tx_fa,
                &unrec_per_locus,
                &unrec_pieces_flat,
                &unrec_piece_range,
            )?,
        }
        fs::write(&cb_mode_file, &cb_mode_cur)?;
        run_with_checkpoint(&locus_asm_ok, "Guided per-locus local assembly done", || Ok(()))?;
    }
    // bins 对两个引擎的局组装完全相同：只在两个引擎的局组装断点都已立起后才删除，
    // 方便同一 scratch 切换 --guided-engine 直接复用前置 contig / 定位 / 招募分箱做 A/B。
    if !args.no_cleanup && checkpoint_exists(&locus_asm_ok) && checkpoint_exists(&other_locus_asm_ok) {
        let _ = fs::remove_dir_all(&bins_dir);
        let _ = fs::remove_dir_all(&unrec_dir);
    }

    // ---- 6. 落盘与交付（幂等，只依赖当前引擎 locus_tx 缓存 / segments.tsv / recruit_stats.tsv） ----
    let tx_fa = read_fasta_flat(&locus_tx_fa)?;
    // 每条记录对应 (locus_idx, seq_idx_in_fasta)；gene_id 与 tx_name 在需要时从 header 切片现取
    let mut tx_hdr: Vec<(i64, usize)> = Vec::with_capacity(tx_fa.len());
    for i in 0..tx_fa.len() {
        let h = tx_fa.name(i);
        let mut parts = h.split('\t');
        let p0 = parts.next().unwrap_or("");
        let li: i64 = p0.strip_prefix('L').unwrap_or(p0).parse().map_err(|_| CommonError::Parse(format!("locus_tx.fa header 非法: {h}")))?;
        tx_hdr.push((li, i));
    }
    let final_fa = PathBuf::from(format!("{}.ohoutrans.fasta", outdir_abs.display()));
    let final_name = final_fa
        .file_name()
        .map(|s| s.to_string_lossy().to_string())
        .unwrap_or_else(|| "out.ohoutrans.fasta".to_string());
    let stem = final_name.strip_suffix(".fasta").unwrap_or(&final_name).to_string();
    let parent_dir = final_fa.parent().unwrap_or(&outdir_abs);
    let manifest_path = parent_dir.join(format!("{stem}.gene_manifest.tsv"));
    let placements_path = parent_dir.join(format!("{stem}.placements.tsv"));
    let novel_path = parent_dir.join(format!("{stem}.novel.fa"));
    let map_path = final_fa.with_file_name(format!("{final_name}.gene_trans_map"));

    // novel contig 列表（未定位且长度达标）
    let mut novel_cis: Vec<usize> = (0..contigs.len())
        .filter(|&ci| !placed_contig[ci] && contigs.seq(ci).len() >= args.min_contig_length)
        .collect();
    novel_cis.sort_unstable();

    // 6a. 主 fasta 与精确 gene_trans_map（gene_trans_map 同步写流，零 String 累积）
    let novel_in_main_active = resolve_contig_recruit(args.guided_novel_in_main, non_dna_frac);
    // 计算允许并入主 fasta 的 (novel_cis 下标, ci)，保持 novg 编号与 novel.fa 侧车一一对应：
    // 1) 长度 ≥ --novel-min-len（默认 600）；2) 与参考已归属转录本（locus_tx）的 21-mer（步长 3）重叠比例 < --novel-max-main-overlap（默认 0.3，1.0 关闭）。
    // 重叠集合仅在 Stage 6 短暂构建、随块释放（Stage 6 内存远低于 Stage 5 峰值，不抬整体峰值 RSS）；序列碱基不做任何改动。
    let mut novel_merge_pos: Vec<(usize, usize)> = Vec::new();
    if novel_in_main_active {
        let cand: Vec<(usize, usize)> = novel_cis
            .iter()
            .enumerate()
            .filter(|(_, &ci)| contigs.seq(ci).len() >= args.novel_min_len)
            .map(|(i, &ci)| (i, ci))
            .collect();
        if args.novel_max_main_overlap < 1.0 && !cand.is_empty() {
            let total_tx_bp: usize = (0..tx_fa.len()).map(|ri| tx_fa.seq(ri).len()).sum();
            let mut ref_kmers: Vec<u64> = Vec::with_capacity(total_tx_bp / 3 + 16);
            for ri in 0..tx_fa.len() {
                kmer2::for_each_canon_u64(tx_fa.seq(ri), 21, |off, canon, _| {
                    if off % 3 == 0 {
                        ref_kmers.push(canon);
                    }
                });
            }
            ref_kmers.sort_unstable();
            ref_kmers.dedup();
            ref_kmers.shrink_to_fit();
            let rk: &[u64] = ref_kmers.as_slice();
            let thr = args.novel_max_main_overlap;
            novel_merge_pos = pool.install(|| {
                cand.into_par_iter()
                    .filter(|&(_, ci)| {
                        let seq = contigs.seq(ci);
                        let mut hit = 0usize;
                        let mut tot = 0usize;
                        kmer2::for_each_canon_u64(seq, 21, |off, canon, _| {
                            if off % 3 == 0 {
                                tot += 1;
                                if rk.binary_search(&canon).is_ok() {
                                    hit += 1;
                                }
                            }
                        });
                        let ov = if tot == 0 { 0.0 } else { hit as f64 / tot as f64 };
                        ov < thr
                    })
                    .collect()
            });
        } else {
            novel_merge_pos = cand;
        }
    }
    let mut n_main_tx = 0usize;
    let mut n_novel_main = 0usize;
    {
        let f = File::create(&final_fa)?;
        let fm = File::create(&map_path)?;
        let mut w = BufWriter::new(f);
        let mut wm = BufWriter::new(fm);
        for &(_li, fi) in &tx_hdr {
            let h = tx_fa.name(fi);
            let parts: Vec<&str> = h.split('\t').collect();
            let (gid, tx_name) = (parts[1], parts[2]);
            writeln!(w, ">{tx_name}")?;
            write_wrapped_seq(&mut w, tx_fa.seq(fi))?;
            writeln!(wm, "{gid}\t{tx_name}")?;
            n_main_tx += 1;
        }
        // novel 并入主 fasta（--contig-novel auto|on|off，默认 auto 仅在非 DNA 定位占比 >4% 的跨属分歧开启）：
        // 序列 100% 来自未定位样本 contig 原文；按 --novel-min-len 过滤掉过短 UTR/非编码片段，避免稀释结构精确度。
        // gene_id 与 novel.fa 侧车保持同一 novg 编号，便于交叉核对；novel.fa 仍完整保留全部 novel_cis。
        if novel_in_main_active {
            for &(i, ci) in &novel_merge_pos {
                let g = format!("novg{:06}", i + 1);
                let tx = format!("{g}_i1");
                writeln!(w, ">{tx}")?;
                write_wrapped_seq(&mut w, contigs.seq(ci))?;
                writeln!(wm, "{g}\t{tx}")?;
                n_main_tx += 1;
                n_novel_main += 1;
            }
        }
        w.flush()?;
        wm.flush()?;
    }

    // 6b. 基因 manifest（只统计参考基因归属转录本）
    let per_locus_items = if recruit_stats_tsv.is_file() {
        load_recruit_per_locus(&recruit_stats_tsv, n_loci)?
    } else {
        vec![0u32; n_loci]
    };
    let mut tx_by_locus: Vec<Vec<usize>> = vec![Vec::new(); n_loci];
    for (row, &(li, fi)) in tx_hdr.iter().enumerate() {
        let _ = row;
        if li >= 0 && (li as usize) < n_loci {
            tx_by_locus[li as usize].push(fi);
        }
    }
    let mut sources_by_locus: Vec<Vec<&'static str>> = vec![Vec::new(); n_loci];
    let mut ctg_by_locus: Vec<Vec<u32>> = vec![Vec::new(); n_loci];
    for s in &all_segments {
        let li = s.locus_idx as usize;
        if li < n_loci {
            let lbl = s.source.label();
            if !sources_by_locus[li].contains(&lbl) {
                sources_by_locus[li].push(lbl);
            }
            ctg_by_locus[li].push(s.contig_idx);
        }
    }
    for v in &mut ctg_by_locus {
        v.sort_unstable();
        v.dedup();
    }

    let map_k = 21usize.min(args.guided_seed_k);
    let mut n_full = 0usize;
    let mut n_partial = 0usize;
    let mut n_missing = 0usize;
    {
        let f = File::create(&manifest_path)?;
        let mut w = BufWriter::new(f);
        w.write_all(b"gene_id\tstatus\tn_transcripts\tref_exonic_len\tcovered_bp\tcovered_frac\tidentity\tsources\treads_recruited\tcontigs_placed\n")?;
        for (li, l) in catalog.loci.iter().enumerate() {
            let trefs: Vec<&[u8]> = tx_by_locus[li].iter().map(|&fi| tx_fa.seq(fi)).collect();
            let cov = coverage_on_locus(&l.exonic_seq, &trefs, map_k);
            // 已定位片段（含 DNA/miniprot 精确 exonic 坐标）在参考上的并集覆盖一并计入，
            // 防止高同义分歧基因靠蛋白/miniprot 定位却因缺少精确 21-mer 被低估。
            let rlen = cov.ref_exonic_len;
            let mut seg_bits = vec![0u64; (rlen + 63) / 64];
            for s in &all_segments {
                if s.locus_idx as usize == li {
                    if let Some(ls) = s.locus_start {
                        let a = (ls as usize).min(rlen);
                        let b = (ls as usize + s.len as usize).min(rlen);
                        for p in a..b {
                            seg_bits[p >> 6] |= 1u64 << (p & 63);
                        }
                    }
                }
            }
            let seg_cov_bp: usize = seg_bits.iter().map(|w| w.count_ones() as usize).sum();
            let covered_bp = cov.covered_bp.max(seg_cov_bp).min(rlen);
            let covered_frac = if rlen > 0 { covered_bp as f64 / rlen as f64 } else { 0.0 };
            let n_tx_g = trefs.len();
            let status = if n_tx_g == 0 && covered_bp == 0 {
                "missing"
            } else if covered_frac >= 0.9 {
                "full"
            } else {
                "partial"
            };
            match status {
                "full" => n_full += 1,
                "partial" => n_partial += 1,
                _ => n_missing += 1,
            }
            let src_str = if sources_by_locus[li].is_empty() {
                "-".to_string()
            } else {
                sources_by_locus[li].join("+")
            };
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.4}\t{}\t{}\t{}",
                l.id,
                status,
                n_tx_g,
                rlen,
                covered_bp,
                covered_frac,
                cov.identity,
                src_str,
                per_locus_items[li],
                ctg_by_locus[li].len()
            )?;
        }
        w.flush()?;
    }

    // 6c. placements 明细
    {
        let mut segs_sorted = all_segments.clone();
        segs_sorted.sort_by_key(|s| (s.locus_idx, s.ctg_pos_fwd, s.contig_idx));
        let f = File::create(&placements_path)?;
        let mut w = BufWriter::new(f);
        w.write_all(b"contig_id\tgene_id\tstrand\tlocus_start\tlocus_end\tcontig_start\tcontig_end\tlen\tanchors\tsource\n")?;
        for s in &segs_sorted {
            if s.locus_idx as usize >= n_loci || s.contig_idx as usize >= contigs.len() {
                continue;
            }
            let l = &catalog.loci[s.locus_idx as usize];
            let cid = contigs.accession(s.contig_idx as usize);
            let strand = if s.minus { "-" } else { "+" };
            let (ls, le) = match s.locus_start {
                Some(ls) => (ls as i64, (ls + s.len) as i64),
                None => (-1, -1),
            };
            let cs = s.ctg_pos_fwd;
            let ce = cs + s.len;
            writeln!(
                w,
                "{cid}\t{}\t{strand}\t{ls}\t{le}\t{cs}\t{ce}\t{}\t{}\t{}",
                l.id, s.len, s.anchors, s.source.label()
            )?;
        }
        w.flush()?;
    }

    // 6d. novel.fa 侧车
    {
        let f = File::create(&novel_path)?;
        let mut w = BufWriter::new(f);
        for (i, &ci) in novel_cis.iter().enumerate() {
            writeln!(w, ">novg{:06}", i + 1)?;
            write_wrapped_seq(&mut w, contigs.seq(ci))?;
        }
        w.flush()?;
    }

    // 6e. regroup（默认开，--no-regroup 零副作用）
    maybe_regroup(&final_fa, args, &guided_dir)?;
    // 6f. 内置 ORF 预测（TransDecoder_rs 轻量版；默认开）+ --ref 参考蛋白 miniprot polish
    let ref_prots_orf: Vec<(&str, &[u8])> = if args.orf && args.orf_polish {
        catalog
            .loci
            .iter()
            .filter(|l| !l.ref_protein.is_empty())
            .map(|l| (l.id.as_str(), l.ref_protein.as_slice()))
            .collect()
    } else {
        Vec::new()
    };
    crate::orf::maybe_write_orf_outputs_guided(&final_fa, args, &ref_prots_orf, miniprot_bin.as_deref())?;

    let mp_status = if !args.miniprot {
        "未开启（--no-miniprot）"
    } else if guided_dir.join("miniprot.paf").is_file() {
        "已运行"
    } else {
        "未运行"
    };
    eprintln!(
        "-- ohoutrans | 有参组装汇总：参考基因 {}（full {} / partial {} / missing {}），主 fasta 转录本 {}（参考归属 {} + 并入 novel {}；novel.fa 侧车共 {} 条，--contig-novel 模式 {:?} 生效={}），miniprot：{}；输出 {}",
        n_loci, n_full, n_partial, n_missing, n_main_tx, tx_hdr.len(), n_novel_main, novel_cis.len(),
        args.guided_novel_in_main, novel_in_main_active, mp_status, final_fa.display()
    );
    if n_main_tx == 0 {
        eprintln!("WARNING: 有参模式未产出满足长度/支持条件的转录本——请查看 {} 的 status/covered_frac 以及 {} 的定位明细", manifest_path.display(), placements_path.display());
    }

    Ok(final_fa)
}

fn seq_fingerprint(b: &[u8]) -> u128 {
    // FNV-1a 64bit 两份不同种子拼 128bit（碰撞率约 1e-20，仅用于全局完全重复去重预筛）
    let fnv = |seed: u64| -> u64 {
        let mut h = seed;
        for &x in b {
            h ^= u64::from(x);
            h = h.wrapping_mul(0x100_0000_01b3);
        }
        h
    };
    (u128::from(fnv(0xcbf29ce484222325)) << 64) | u128::from(fnv(0x9e3779b97f4a7c15))
}

#[allow(clippy::too_many_arguments)]
fn run_locus_assembly_to_file(
    args: &OhoutransArgs,
    catalog: &RefCatalog,
    contigs: &reference::FlatFasta,
    segments: &[ContigSegment],
    bins_dir: &Path,
    n_loci: usize,
    pool: &rayon::ThreadPool,
    out_fa_path: &Path,
    unrec_per_locus: &[Vec<Vec<u8>>],
    unrec_pieces: &reference::FlatFasta,
    unrec_piece_range: &[(usize, usize)],
    contig_bridge_active: bool,
) -> Result<(), CommonError> {
    let mut segs_sorted = segments.to_vec();
    segs_sorted.sort_by_key(|s| s.locus_idx);
    let mut locus_seg_range = vec![(0usize, 0usize); n_loci];
    {
        let mut pos = 0usize;
        for li in 0..n_loci {
            let start = pos;
            while pos < segs_sorted.len() && segs_sorted[pos].locus_idx as usize == li {
                pos += 1;
            }
            locus_seg_range[li] = (start, pos);
        }
    }

    let mut seg_bytes_arena: Vec<u8> = Vec::new();
    let mut seg_byte_span: Vec<(u32, u32)> = Vec::with_capacity(segs_sorted.len());
    for s in &segs_sorted {
        if (s.contig_idx as usize) < contigs.len() {
            let st = seg_bytes_arena.len() as u32;
            s.append_oriented(contigs.seq(s.contig_idx as usize), &mut seg_bytes_arena);
            seg_byte_span.push((st, seg_bytes_arena.len() as u32 - st));
        } else {
            seg_byte_span.push((0, 0));
        }
    }

    // 完整 contig 桥接（仅 bridge 开启时构建，关闭时保持空 range 零额外内存）：
    // 在原切片之外补充定位到该位点的完整样本 contig（按位点方向定向），衔接切片切口丢失的内部 k-mer。
    let mut locus_full_range = vec![(0usize, 0usize); n_loci];
    let mut full_ctg_arena: Vec<u8> = Vec::new();
    let mut full_ctg_span: Vec<(u32, u32)> = Vec::new();
    if contig_bridge_active {
        let mut full_items: Vec<(u32, bool)> = Vec::new();
        {
            let mut seen_ci: FxHashSet<u32> = FxHashSet::default();
            for li in 0..n_loci {
                seen_ci.clear();
                let st = full_items.len();
                let (s0, s1) = locus_seg_range[li];
                for s in &segs_sorted[s0..s1] {
                    if (s.contig_idx as usize) >= contigs.len() {
                        continue;
                    }
                    if seen_ci.insert(s.contig_idx) {
                        full_items.push((s.contig_idx, s.minus));
                    }
                }
                locus_full_range[li] = (st, full_items.len());
            }
        }
        full_ctg_span.reserve(full_items.len());
        for &(ci, mflag) in &full_items {
            let st = full_ctg_arena.len() as u32;
            let raw = contigs.seq(ci as usize);
            if mflag {
                for &b in raw.iter().rev() {
                    full_ctg_arena.push(match b {
                        b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C',
                        x => x.to_ascii_uppercase(),
                    });
                }
            } else {
                for &b in raw {
                    full_ctg_arena.push(b.to_ascii_uppercase());
                }
            }
            full_ctg_span.push((st, full_ctg_arena.len() as u32 - st));
        }
    }

    let graph_params = LocusGraphParams {
        k: args.guided_local_k,
        min_cov: args.guided_min_cov,
        min_len: args.min_contig_length,
        max_isoforms: args.guided_max_isoforms,
        map_k: 21usize.min(args.guided_seed_k),
    };

    // 每个 locus 先收集候选（单 gene 内 Vec<u8> 数 <= max_isoforms*8，体积小），随后统一压平到全局 SeqList，
    // 绝不长期保留数万个散碎 Vec<u8>。
    let mut per_locus_seqs: Vec<Vec<Vec<u8>>> = (0..n_loci).map(|_| Vec::new()).collect();
    let mut per_locus_reads: Vec<SeqList> = (0..n_loci).map(|_| SeqList::new()).collect();

    for bin_id in 0..recruit::NBINS {
        for sl in &mut per_locus_reads {
            sl.clear();
        }
        if recruit::load_physical_bin_into_loci(bin_id, bins_dir, n_loci, &mut per_locus_reads).is_err() {
            continue;
        }
        let active: Vec<usize> = (0..n_loci)
            .filter(|&li| {
                (li % recruit::NBINS == bin_id)
                    && (!per_locus_reads[li].is_empty()
                        || locus_seg_range[li].0 < locus_seg_range[li].1
                        || (li < unrec_piece_range.len() && unrec_piece_range[li].0 < unrec_piece_range[li].1))
            })
            .collect();
        if active.is_empty() {
            continue;
        }

        let per_locus_out: Vec<(usize, local_graph::LocusAssemblyOut)> = pool.install(|| {
            active
                .par_iter()
                .map_init(LocusScratch::new, |lsc, &li| {
                    let (s0, s1) = locus_seg_range[li];
                    let mut csegs: Vec<&[u8]> = (s0..s1)
                        .map(|i| {
                            let (o, l) = seg_byte_span[i];
                            &seg_bytes_arena[o as usize..(o + l) as usize]
                        })
                        .collect();
                    if li < unrec_piece_range.len() {
                        let (u0, u1) = unrec_piece_range[li];
                        for ui in u0..u1.min(unrec_pieces.len()) {
                            csegs.push(unrec_pieces.seq(ui));
                        }
                    }
                    if contig_bridge_active && li < locus_full_range.len() {
                        let (f0, f1) = locus_full_range[li];
                        for &(o, l) in &full_ctg_span[f0..f1] {
                            csegs.push(&full_ctg_arena[o as usize..(o + l) as usize]);
                        }
                    }
                    let res = assemble_locus(
                        &catalog.loci[li].exonic_seq,
                        &per_locus_reads[li],
                        &csegs,
                        &graph_params,
                        lsc,
                    );
                    (li, res)
                })
                .collect()
        });

        for (li, out) in per_locus_out {
            for i in 0..out.seqs.len() {
                per_locus_seqs[li].push(out.seqs.get(i).to_vec());
            }
        }
    }
    drop(per_locus_reads);

    // 全局去重 + 命名，然后立即流式写 FASTA 并释放中间容器
    let f = File::create(out_fa_path)?;
    let mut w = BufWriter::new(f);
    let mut seen_hash: FxHashSet<u128> = FxHashSet::default();
    let mut ed_prev: Vec<u16> = Vec::new();
    let mut ed_cur: Vec<u16> = Vec::new();
    for (li, cand_slot) in per_locus_seqs.iter_mut().enumerate() {
        let mut cand = std::mem::take(cand_slot);
        if li < unrec_per_locus.len() {
            cand.extend(unrec_per_locus[li].iter().cloned());
        }
        // 跨来源再做一次微泡合并：同簇留连续阅读框更长者当代表（原位替换），序列顺序保持质量序
        let mut kept_seqs: Vec<Vec<u8>> = Vec::new();
        for s in cand {
            let mut hit_slot: Option<usize> = None;
            for (k, ks) in kept_seqs.iter().enumerate() {
                if local_graph::is_micro_bubble_pair(ks, &s, &mut ed_prev, &mut ed_cur) {
                    hit_slot = Some(k);
                    break;
                }
            }
            if hit_slot.is_some() {
                continue;
            }
            kept_seqs.push(s);
        }
        let mut kept_count = 0usize;
        for s in kept_seqs {
            if !seen_hash.insert(seq_fingerprint(&s)) {
                continue;
            }
            kept_count += 1;
            let tx = format!("{}_i{}", catalog.loci[li].id, kept_count);
            writeln!(w, ">L{li}\t{}\t{tx}", catalog.loci[li].id)?;
            write_wrapped_seq(&mut w, &s)?;
        }
    }
    w.flush()?;
    Ok(())
}

/// `graph` 引擎局部位点组装：与 `bin` 完全相同的输入（定位片段 + 招募分箱 reads），
/// 但参考外显子与注释 junction 骨架直接作为提示节点参与建图与边先验加权，逐碱基样本见证门控输出。
#[allow(clippy::too_many_arguments)]
fn run_locus_assembly_graph_to_file(
    args: &OhoutransArgs,
    catalog: &RefCatalog,
    contigs: &reference::FlatFasta,
    segments: &[ContigSegment],
    bins_dir: &Path,
    n_loci: usize,
    pool: &rayon::ThreadPool,
    out_fa_path: &Path,
    unrec_per_locus: &[Vec<Vec<u8>>],
    unrec_pieces: &reference::FlatFasta,
    unrec_piece_range: &[(usize, usize)],
) -> Result<(), CommonError> {
    let mut segs_sorted = segments.to_vec();
    segs_sorted.sort_by_key(|s| s.locus_idx);
    let mut locus_seg_range = vec![(0usize, 0usize); n_loci];
    {
        let mut pos = 0usize;
        for li in 0..n_loci {
            let start = pos;
            while pos < segs_sorted.len() && segs_sorted[pos].locus_idx as usize == li {
                pos += 1;
            }
            locus_seg_range[li] = (start, pos);
        }
    }

    let mut seg_bytes_arena: Vec<u8> = Vec::new();
    let mut seg_byte_span: Vec<(u32, u32)> = Vec::with_capacity(segs_sorted.len());
    for s in &segs_sorted {
        if (s.contig_idx as usize) < contigs.len() {
            let st = seg_bytes_arena.len() as u32;
            s.append_oriented(contigs.seq(s.contig_idx as usize), &mut seg_bytes_arena);
            seg_byte_span.push((st, seg_bytes_arena.len() as u32 - st));
        } else {
            seg_byte_span.push((0, 0));
        }
    }

    let gparams = graph_decode::GraphDecodeParams {
        k: args.guided_local_k,
        min_cov: args.guided_min_cov,
        witness_cov: args.guided_witness_cov,
        ref_weight: args.guided_ref_weight,
        min_len: args.min_contig_length,
        max_isoforms: args.guided_max_isoforms,
        map_k: 21usize.min(args.guided_seed_k),
    };

    let mut per_locus_seqs: Vec<Vec<Vec<u8>>> = (0..n_loci).map(|_| Vec::new()).collect();
    let mut per_locus_reads: Vec<SeqList> = (0..n_loci).map(|_| SeqList::new()).collect();

    for bin_id in 0..recruit::NBINS {
        for sl in &mut per_locus_reads {
            sl.clear();
        }
        if recruit::load_physical_bin_into_loci(bin_id, bins_dir, n_loci, &mut per_locus_reads).is_err() {
            continue;
        }
        let active: Vec<usize> = (0..n_loci)
            .filter(|&li| {
                (li % recruit::NBINS == bin_id)
                    && (!per_locus_reads[li].is_empty()
                        || locus_seg_range[li].0 < locus_seg_range[li].1
                        || (li < unrec_piece_range.len() && unrec_piece_range[li].0 < unrec_piece_range[li].1))
            })
            .collect();
        if active.is_empty() {
            continue;
        }

        let per_locus_out: Vec<(usize, SeqList)> = pool.install(|| {
            active
                .par_iter()
                .map_init(graph_decode::GScratch::new, |gsc, &li| {
                    let (s0, s1) = locus_seg_range[li];
                    let mut csegs: Vec<&[u8]> = (s0..s1)
                        .map(|i| {
                            let (o, l) = seg_byte_span[i];
                            &seg_bytes_arena[o as usize..(o + l) as usize]
                        })
                        .collect();
                    if li < unrec_piece_range.len() {
                        let (u0, u1) = unrec_piece_range[li];
                        for ui in u0..u1.min(unrec_pieces.len()) {
                            csegs.push(unrec_pieces.seq(ui));
                        }
                    }
                    let locus = &catalog.loci[li];
                    let junc_slices: Vec<&[u8]> = locus
                        .junc_spans
                        .iter()
                        .filter(|&&(s, e)| e <= catalog.junc_arena.len() && s <= e)
                        .map(|&(s, e)| &catalog.junc_arena[s..e])
                        .collect();
                    let out = graph_decode::decode_with_scratch(
                        locus,
                        &junc_slices,
                        &per_locus_reads[li],
                        &csegs,
                        &gparams,
                        gsc,
                    );
                    (li, out)
                })
                .collect()
        });

        for (li, out) in per_locus_out {
            for i in 0..out.len() {
                per_locus_seqs[li].push(out.get(i).to_vec());
            }
        }
    }
    drop(per_locus_reads);

    let f = File::create(out_fa_path)?;
    let mut w = BufWriter::new(f);
    let mut seen_hash: FxHashSet<u128> = FxHashSet::default();
    let mut ed_prev: Vec<u16> = Vec::new();
    let mut ed_cur: Vec<u16> = Vec::new();
    for (li, cand_slot) in per_locus_seqs.iter_mut().enumerate() {
        let mut cand = std::mem::take(cand_slot);
        if li < unrec_per_locus.len() {
            cand.extend(unrec_per_locus[li].iter().cloned());
        }
        // 跨来源再做一次微泡合并：同簇留连续阅读框更长者当代表（原位替换），序列顺序保持质量序
        let mut kept_seqs: Vec<Vec<u8>> = Vec::new();
        for s in cand {
            let mut hit_slot: Option<usize> = None;
            for (k, ks) in kept_seqs.iter().enumerate() {
                if local_graph::is_micro_bubble_pair(ks, &s, &mut ed_prev, &mut ed_cur) {
                    hit_slot = Some(k);
                    break;
                }
            }
            if hit_slot.is_some() {
                continue;
            }
            kept_seqs.push(s);
        }
        let mut kept_count = 0usize;
        for s in kept_seqs {
            if !seen_hash.insert(seq_fingerprint(&s)) {
                continue;
            }
            kept_count += 1;
            let tx = format!("{}_i{}", catalog.loci[li].id, kept_count);
            writeln!(w, ">L{li}\t{}\t{tx}", catalog.loci[li].id)?;
            write_wrapped_seq(&mut w, &s)?;
        }
    }
    w.flush()?;
    Ok(())
}

/// contig 中介招募在 `auto` 模式下的触发阈值：非 DNA 单独定位 contig 占比 >4%（本种/近缘种实测约 2%，跨属参考实测约 9.6%）。
pub(crate) const CONTIG_RECRUIT_AUTO_NONDNA_FRAC: f64 = 0.04;

pub(crate) fn resolve_contig_recruit(mode: crate::args::ContigRecruitMode, non_dna_frac: f64) -> bool {
    match mode {
        crate::args::ContigRecruitMode::Auto => non_dna_frac > CONTIG_RECRUIT_AUTO_NONDNA_FRAC,
        crate::args::ContigRecruitMode::On => true,
        crate::args::ContigRecruitMode::Off => false,
    }
}

#[cfg(test)]
mod contig_auto_tests {
    #[test]
    fn auto_threshold_resolves_cleanly() {
        use crate::args::ContigRecruitMode;
        assert!(!super::resolve_contig_recruit(ContigRecruitMode::Auto, 0.019));
        assert!(!super::resolve_contig_recruit(ContigRecruitMode::Auto, 0.04));
        assert!(!super::resolve_contig_recruit(ContigRecruitMode::Auto, 0.0242));
        assert!(super::resolve_contig_recruit(ContigRecruitMode::Auto, 0.096));
        assert!(super::resolve_contig_recruit(ContigRecruitMode::On, 0.01));
        assert!(!super::resolve_contig_recruit(ContigRecruitMode::Off, 0.50));
    }
}
