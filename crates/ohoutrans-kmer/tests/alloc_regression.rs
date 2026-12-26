//! 回归: 归一化（fq→fa 与 diginorm 全流程）不得为每条 read 保留独立堆分配。
//!
//! 现场问题: `fq_records_to_fa_par` 过去把每条 read 的输出收集成 `Vec<u8>`，
//! 2000 万条 read 同时存活 2000 万个小 buffer；mimalloc 的小对象按 64 KB slice
//! 提交（mprotect 拆 VMA），进程 VMA 数瞬间顶到默认 `vm.max_map_count=65530`，
//! 后续 `mmap` 全返回 ENOMEM（用户 strace 实测）。stats/merge/select/index 的
//! 逐行 String，以及 Rayon unindexed collect（while_some + ListVecFolder 的
//! per-task Vec/LinkedList 节点）也有同类放大效应，已统一改紧凑/indexed 表示。
//!
//! 这里用计数分配器锁住性质: 峰值**同时存活**的堆分配数应与 read 条数弱相关
//! （只允许线程级瞬时缓冲），不能线性增长。旧实现会出现 10 万级 / 数十万级
//! 同时存活分配，远超阈值。

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicIsize, Ordering};

use ohoutrans_kmer::diginorm::{run, DigiNormParams, ReadsInput};
use ohoutrans_kmer::read_names::{fq_records_to_fa, ReadType};

struct CountingAlloc;

static LIVE: AtomicIsize = AtomicIsize::new(0);
static PEAK: AtomicIsize = AtomicIsize::new(0);

fn bump_alloc() {
    let v = LIVE.fetch_add(1, Ordering::Relaxed) + 1;
    PEAK.fetch_max(v, Ordering::Relaxed);
}

fn bump_dealloc() {
    LIVE.fetch_sub(1, Ordering::Relaxed);
}

unsafe impl GlobalAlloc for CountingAlloc {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let p = System.alloc(layout);
        if !p.is_null() {
            bump_alloc();
        }
        p
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        let p = System.alloc_zeroed(layout);
        if !p.is_null() {
            bump_alloc();
        }
        p
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        System.dealloc(ptr, layout);
        bump_dealloc();
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        // 原地/搬迁都仍是一个存活分配；失败时旧分配仍存活。
        System.realloc(ptr, layout, new_size)
    }
}

#[global_allocator]
static GLOBAL: CountingAlloc = CountingAlloc;

/// 测量 `f` 期间相对调用前新增的峰值同时存活分配数。
fn measure_peak_live<T>(f: impl FnOnce() -> T) -> (T, isize) {
    let base = LIVE.load(Ordering::SeqCst);
    PEAK.store(base, Ordering::SeqCst);
    let out = f();
    let peak = PEAK.load(Ordering::SeqCst);
    (out, peak - base)
}

fn synthetic_fq(n: usize, seq_len: usize, read_type_digit: char) -> Vec<u8> {
    let bases = b"ACGT";
    let mut templates: Vec<Vec<u8>> = Vec::with_capacity(16);
    for t in 0..16u64 {
        // 伪随机模板（避免低复杂度重复序列把 count 表/覆盖压扁）
        let mut x = 0x9E37_79B9_7F4A_7C15u64 ^ t.wrapping_mul(0xD1B5_4A32_D192_ED03);
        let mut seq = Vec::with_capacity(seq_len);
        for _ in 0..seq_len {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            seq.push(bases[((x >> 33) & 3) as usize]);
        }
        templates.push(seq);
    }
    let mut data = Vec::with_capacity(n * (seq_len * 2 + 24));
    for i in 0..n {
        let seq = &templates[i % templates.len()];
        data.extend_from_slice(format!("@r{i} {read_type_digit}:N:0:1\n").as_bytes());
        data.extend_from_slice(seq);
        data.extend_from_slice(b"\n+\n");
        data.extend(std::iter::repeat(b'I').take(seq_len));
        data.push(b'\n');
    }
    data
}

#[test]
fn normalization_does_not_hoard_per_read_allocations() {
    // 1) fq→fa: 10 万条 read, 含 revcomp。旧实现 chunk Vec 峰值 ≥ 10 万。
    let input = synthetic_fq(100_000, 60, '1');
    let (fa, peak) = measure_peak_live(|| fq_records_to_fa(&input, ReadType::R1, true).unwrap());
    assert!(fa.starts_with(b">r0/1\n"), "sanity");
    assert!(
        peak < 5_000,
        "fq→fa 峰值同时存活分配 {peak} 应 < 5000（与 read 条数弱相关），疑回归 per-read buffer 收集"
    );
    drop(fa);
    drop(input);

    let dir = std::env::temp_dir().join(format!(
        "ohoutrans_kmer_alloc_regression_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();

    // 2) diginorm PE（fq 输入 + fa_direct）: 每侧 2 万条 read，覆盖 merge + 双侧 fa 抽取。
    //    旧实现 stats/merge/select/index 的逐行 String + Rayon unindexed collect
    //    的 per-task Vec 同时存活数十万。
    let left_path = dir.join("left.fq");
    let right_path = dir.join("right.fq");
    std::fs::write(&left_path, synthetic_fq(20_000, 80, '1')).unwrap();
    std::fs::write(&right_path, synthetic_fq(20_000, 80, '2')).unwrap();
    let params_fa = DigiNormParams {
        fa_direct: true,
        ..Default::default()
    };
    let reads_pe = ReadsInput::Paired(vec![left_path], vec![right_path]);
    let out_dir_fa = dir.join("out_fa");
    let (res, peak_fa) = measure_peak_live(|| run(&params_fa, &reads_pe, &out_dir_fa));
    res.unwrap();
    assert!(
        peak_fa < 20_000,
        "diginorm(PE fa_direct) 峰值同时存活分配 {peak_fa} 应 < 20000（与 read 条数弱相关），疑回归 per-read 收集"
    );

    // 3) 单端走原格式 fq 抽取路径（extract_fq_records，ohoutrans-kmer CLI 默认）。
    let fq_path = dir.join("reads.fq");
    std::fs::write(&fq_path, synthetic_fq(50_000, 80, '1')).unwrap();
    let params_fq = DigiNormParams::default();
    let reads_se = ReadsInput::Single(vec![fq_path]);
    let out_dir_fq = dir.join("out_fq");
    let (res2, peak_fq) = measure_peak_live(|| run(&params_fq, &reads_se, &out_dir_fq));
    res2.unwrap();
    assert!(
        peak_fq < 20_000,
        "diginorm(fq 输出) 峰值同时存活分配 {peak_fq} 应 < 20000（与 read 条数弱相关），疑回归 per-read 收集"
    );

    let _ = std::fs::remove_dir_all(&dir);

    // 4) 多行 FASTA 计数路径（counter::split_fasta_sequences 的原 Vec<Vec<u8>>
    //    分支）: 5 万条多行记录，旧实现会同时存活 5 万条小 Vec。
    let mut ml_fa = Vec::new();
    for i in 0..50_000usize {
        ml_fa.extend_from_slice(format!(">m{i}\nACGT\nACGTACGTACGT\nGTAC\n").as_bytes());
    }
    let (counts, peak_ml) = measure_peak_live(|| {
        ohoutrans_kmer::counter::count_fasta_data_of_sharded::<u64>(&ml_fa, 8, true, 0)
    });
    assert!(!counts.is_empty());
    assert!(
        peak_ml < 20_000,
        "多行 FASTA 计数峰值同时存活分配 {peak_ml} 应 < 20000（与记录数弱相关），疑回归 per-record Vec"
    );
}
