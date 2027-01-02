//! Standalone built-in ORF stage tester:
//!   cargo run --release -p ohoutrans --example orf_predict -- <sample.ohoutrans.fasta> <min_aa> <complete_only 0|1>
//! Expects `<sample.ohoutrans.fasta>.gene_trans_map` next to the FASTA (same as main pipeline).
use std::path::PathBuf;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!("usage: orf_predict <transcripts.fasta> <min_aa> <complete_only 0|1>");
        std::process::exit(2);
    }
    let fa = PathBuf::from(&args[1]);
    let min_aa: usize = args[2].parse().expect("min_aa");
    let complete_only = args[3] == "1";
    let t0 = std::time::Instant::now();
    let s = ohoutrans::orf::write_orf_outputs(&fa, min_aa, complete_only).expect("orf outputs");
    eprintln!(
        "orf_predict done genes={} with_orf={} complete={} no_orf={} elapsed={:.3}s",
        s.n_genes,
        s.n_with_orf,
        s.n_complete,
        s.n_without_orf,
        t0.elapsed().as_secs_f64()
    );
}
