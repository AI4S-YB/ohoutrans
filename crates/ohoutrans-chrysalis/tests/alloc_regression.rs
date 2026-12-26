//! 回归: chrysalis 热路径不得为每条 read 保留独立堆分配。
//!
//! 全量 reads（PE 可达数千万条）进入 GraphFromFasta / ReadsToTranscripts /
//! QuantifyGraph 时，旧的 `Vec<DnaSeq>`（每条 read 一个 String + 一个 Vec）
//! 与 `Vec<Vec<u8>>` 会在 mimalloc 下产生千万级小对象/64 KB 小页，耗尽
//! `vm.max_map_count`。这里用计数分配器锁住紧凑 arena / 平铺表路径：
//! 峰值**同时存活**的堆分配数应与 read 条数弱相关。

use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicIsize, Ordering};

use ohoutrans_chrysalis::dna_vector::{read_fasta_arena, stream_fasta_arena};
use ohoutrans_chrysalis::nonred_table::NonRedKmerTable;
use ohoutrans_chrysalis::reads_to_transcripts::{reads_to_transcripts, RttParams};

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
        System.realloc(ptr, layout, new_size)
    }
}

#[global_allocator]
static GLOBAL: CountingAlloc = CountingAlloc;

fn measure_peak_live<T>(f: impl FnOnce() -> T) -> (T, isize) {
    let base = LIVE.load(Ordering::SeqCst);
    PEAK.store(base, Ordering::SeqCst);
    let out = f();
    let peak = PEAK.load(Ordering::SeqCst);
    (out, peak - base)
}

fn synthetic_fasta(n: usize, seq_len: usize) -> Vec<u8> {
    let bases = b"ACGT";
    let mut templates: Vec<Vec<u8>> = Vec::with_capacity(16);
    for t in 0..16u64 {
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
    let mut data = Vec::with_capacity(n * (seq_len + 24));
    for i in 0..n {
        data.extend_from_slice(format!(">r{i} some description\n").as_bytes());
        data.extend_from_slice(&templates[i % templates.len()]);
        data.push(b'\n');
    }
    data
}

#[test]
fn chrysalis_read_paths_do_not_hoard_per_read_allocations() {
    // 1) read_fasta_arena: 10 万条 read；旧 Vec<DnaSeq> 会 20 万+ 小分配。
    let fasta = synthetic_fasta(100_000, 80);
    let (arena, peak) = measure_peak_live(|| read_fasta_arena(&fasta, true));
    assert_eq!(arena.len(), 100_000);
    assert!(
        peak < 200,
        "read_fasta_arena 峰值同时存活分配 {peak} 应 < 200（与 read 条数弱相关）"
    );
    drop(arena);
    drop(fasta);

    // 2) stream_fasta_arena: 同样的 10 万条 read（GraphFromFasta reads 形态）。
    let fasta = synthetic_fasta(100_000, 80);
    let text = String::from_utf8(fasta).unwrap();
    let (arena, peak) = measure_peak_live(|| stream_fasta_arena(&text));
    assert_eq!(arena.len(), 100_000);
    assert!(
        peak < 200,
        "stream_fasta_arena 峰值同时存活分配 {peak} 应 < 200（与 read 条数弱相关）"
    );
    drop(arena);
    drop(text);

    // 3) NonRedKmerTable::set_up_templates_flat: 20 万条模板窗口；
    //    旧 Vec<Vec<u8>> 表会再产生 20 万小 Vec。
    let k = 24usize;
    let mut flat: Vec<u8> = Vec::new();
    let mut spans: Vec<(usize, u32)> = Vec::new();
    for i in 0..200_000u64 {
        let off = flat.len();
        let mut x = i.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        for _ in 0..k {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            flat.push(b"ACGT"[((x >> 33) & 3) as usize]);
        }
        spans.push((off, k as u32));
    }
    let arenas = vec![(flat, spans)];
    let (table, peak) = measure_peak_live(|| {
        NonRedKmerTable::set_up_templates_flat(&arenas, k, false)
    });
    assert!(table.len() > 100_000);
    assert!(
        peak < 200,
        "set_up_templates_flat 峰值同时存活分配 {peak} 应 < 200（与模板数弱相关）"
    );
    drop(table);
    drop(arenas);

    // 4) reads_to_transcripts（紧凑 reads arena + 少量 bundle）:
    //    5 万条 read 查询，逐 read 只复用线程局部缓冲。
    let reads_fa = synthetic_fasta(50_000, 80);
    let reads = read_fasta_arena(&reads_fa, true);
    let mut bundle_fa = Vec::new();
    for b in 0..4 {
        let src = format!(">s_{b}_0\n");
        bundle_fa.extend_from_slice(src.as_bytes());
        let start = (b as usize * 5000) % 50_000;
        // 从 reads arena 取一段序列当 bundle
        let seq = reads.seq(start);
        bundle_fa.extend_from_slice(seq);
        bundle_fa.push(b'\n');
    }
    let bundles = read_fasta_arena(&bundle_fa, false);
    let params = RttParams {
        pct_required: 50,
        threads: 4,
        ..RttParams::default()
    };
    let (out, peak) = measure_peak_live(|| reads_to_transcripts(&reads, &bundles, &params).unwrap());
    assert!(out.mapped_count > 0);
    assert!(
        peak < 5_000,
        "reads_to_transcripts 峰值同时存活分配 {peak} 应 < 5000（与 read 条数弱相关）"
    );
}
