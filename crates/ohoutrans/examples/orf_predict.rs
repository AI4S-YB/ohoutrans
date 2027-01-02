//! Standalone built-in ORF stage tester:
//!   cargo run --release -p ohoutrans --example orf_predict -- <sample.ohoutrans.fasta> <min_aa> <complete_only 0|1> [ref_proteins.faa miniprot]
//! Expects `<sample.ohoutrans.fasta>.gene_trans_map` next to the FASTA (same as main pipeline).
use std::fs;
use std::path::{Path, PathBuf};

fn read_faa(path: &Path) -> Vec<(String, Vec<u8>)> {
    let text = fs::read(path).unwrap();
    let mut out = Vec::new();
    let mut name: Option<String> = None;
    let mut seq: Vec<u8> = Vec::new();
    for line in text.split(|&b| b == b'\n') {
        let line = if line.last() == Some(&b'\r') {
            &line[..line.len() - 1]
        } else {
            line
        };
        if line.is_empty() {
            continue;
        }
        if line[0] == b'>' {
            if let Some(n) = name.take() {
                out.push((n, std::mem::take(&mut seq)));
            }
            name = Some(
                String::from_utf8_lossy(&line[1..])
                    .split_whitespace()
                    .next()
                    .unwrap_or("")
                    .to_string(),
            );
        } else if name.is_some() {
            seq.extend(line.iter().copied().filter(|b| !b.is_ascii_whitespace()));
        }
    }
    if let Some(n) = name {
        out.push((n, seq));
    }
    out
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 4 {
        eprintln!("usage: orf_predict <transcripts.fasta> <min_aa> <complete_only 0|1> [ref_proteins.faa miniprot]");
        std::process::exit(2);
    }
    let fa = PathBuf::from(&args[1]);
    let min_aa: usize = args[2].parse().expect("min_aa");
    let complete_only = args[3] == "1";
    let t0 = std::time::Instant::now();
    let s = if args.len() >= 6 {
        let refs_owned = read_faa(Path::new(&args[4]));
        let refs: Vec<(&str, &[u8])> = refs_owned
            .iter()
            .map(|(k, v)| (k.as_str(), v.as_slice()))
            .collect();
        let cfg = ohoutrans::orf::OrfPolishConfig {
            miniprot: Path::new(&args[5]),
            ref_proteins: &refs,
            threads: 8,
            remove_introns: true,
            min_intron_len: 20,
        };
        ohoutrans::orf::write_orf_outputs_with_polish(&fa, min_aa, complete_only, true, Some(cfg))
            .expect("orf outputs")
    } else {
        ohoutrans::orf::write_orf_outputs(&fa, min_aa, complete_only).expect("orf outputs")
    };
    eprintln!(
        "orf_predict done genes={} with_orf={} complete={} no_orf={} polished={} polish_edits={} elapsed={:.3}s",
        s.n_genes,
        s.n_with_orf,
        s.n_complete,
        s.n_without_orf,
        s.n_polished,
        s.n_polish_edits,
        t0.elapsed().as_secs_f64()
    );
}
