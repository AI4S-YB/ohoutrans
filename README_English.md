# ohoutrans

English | **[中文](README.md)**

**ohoutrans** is an independent, Rust-native RNA-Seq de novo transcriptome assembler for paired-end and single-end short reads. It covers the full pipeline — read normalization, multi-k iterative assembly, k-mer graph construction and simplification, path search, transcript output, and de-redundancy delivery — with its own core algorithms and data structures in a single end-to-end binary, requiring no Perl/Java/C++ runtime and no external jellyfish / seqtk / ParaFly / Butterfly.jar tools.

## Usage

```bash
cargo build --release
target/release/ohoutrans \
  --seqType fq --left reads.left.fq.gz --right reads.right.fq.gz \
  --CPU 8 --max_memory 2G --output out
# outputs: out.ohoutrans.fasta + out.ohoutrans.fasta.gene_trans_map
#        + out.ohoutrans.principal.fa + out.ohoutrans.family_map (de-redundancy delivery chain, on by default)
```

### Default outputs (assembly + de-redundancy in one pass, since v0.7.0)

**Note: by default the delivered result IS de-redundant.** A single run writes four files next to `--output`:

| File | Content | Use it for |
|---|---|---|
| `out.ohoutrans.principal.fa` | **De-redundancy delivery set (recommended default)**: one representative transcript per family (strict family splitting + read-support representative + truncation at representative length ≥500 and ≥10 read votes) | Gene-set counts, BUSCO, functional annotation, database submission — any "one per gene" usage |
| `out.ohoutrans.fasta` | Full transcript set (all isoform/paralog candidates, not de-redundant) | Quantification, differential expression, anything needing the complete isoform set |
| `out.ohoutrans.family_map` | Every transcript → family (rgXXXXXX) mapping | Tracing a delivery representative back to all members of its family |
| `out.ohoutrans.fasta.gene_trans_map` | Assembly component → transcript map | Compatibility with common downstream tools |

Classic behavior (pure assembly, no de-redundancy): pass `--no-regroup`; only `ohoutrans.fasta` + `gene_trans_map` are produced.

Common options:

| Option | Description |
|---|---|
| `--seqType fq\|fa` | Input type (`.gz` decompressed automatically) |
| `--left/--right` | PE reads (comma-separated for multiple files); `--single` for SE |
| `--SS_lib_type F\|R\|RF\|FR` | Strand-specific library (RF/FR = PE) |
| `--CPU/--max_memory` | Thread count / memory guardrail |
| `--KMER_SIZE` (alias `__KMER_SIZE`, default 25) | primary k-mer size; given alone (without `--multi-k`/`--no-multi-k`) implies single-k mode with a warning |
| `--multi-k auto\|k1,k2,...` (extension, **default `auto`**) | multi-k iteration + trusted contig injection; `auto` picks k from read length (RL=76 → [29,37]); explicit lists must be strictly increasing, k∈[15,63] |
| `--no-multi-k` (extension) | Fall back to classic single-k (k = `--KMER_SIZE`); mutually exclusive with explicit `--multi-k` |
| `--min_kmer_cov` (alias `--min_kmer_count`) | k-mer count cutoff |
| `--normalize_max_read_cov` / `--no_normalize_reads` | Normalization cap / skip normalization |
| `--bfly_stack_mb` | path-search worker thread stack limit (default 256 MB) |
| `--no_cleanup` | Keep intermediate files (both.fa / left.fa / right.fa, normalized norm.fq, etc.; located in the scratch directory) |
| `--no-regroup` (extension) | Disable the output-layer de-redundancy delivery chain (**on by default**: strict family splitting + read-support representative + principal truncation len≥500/supp≥10, writing `*.principal.fa`/`*.family_map` sidecars; the main fasta is untouched). Tune with `--principal-min-len/--principal-min-supp`; explicit 0/0 disables the gates |
| `--scratch <dir>` | Write intermediates to `<scratch>/<output dir name>/` (no space check when given explicitly) |

Resume: each stage writes an `.ok` checkpoint file; rerunning with the same `--output` skips completed stages automatically.

**Default location of intermediates**: without `--scratch`, all intermediates (normalization dir / both.fa / mer_counts / inchworm / chrysalis / butterfly) go to a local temp directory `${TMPDIR:-/tmp}/ohoutrans-<hash of the output path>/`, and the `--output` directory only holds the final products (`<output>.ohoutrans.fasta` + gene_trans_map are written next to it as usual). The path is derived deterministically from the output directory, so rerunning with the same `--output` hits the same scratch directory and resume semantics are unchanged. At startup a statvfs space check runs (rough estimate: 6× the total compressed input size, floor 4 GB); if TMPDIR is unwritable or too small, a warning is printed and the run falls back to the old behavior (intermediates inside `--output`). Scratch is treated as volatile: deleting it means recomputing everything; it is not auto-cleaned after a successful run and can be removed manually.

A `--recursive` mode (partitioned re-assembly) is also available.

## Architecture

Five core crates plus the orchestrating CLI; data flow:

```
                 ohoutrans (orchestration: CLI surface / checkpoints /
                              per-stage invocation / harvesting)
                                    |
   normalization (diginorm, K25 maxC200) → both.fa
                                    |
   ohoutrans-kmer        k-mer counting / filtering / normalization / coverage stats
                       (multi-file merge)
                                    |
   ohoutrans-inchworm    linear contig assembly (k-mer seed extension,
                       PARALLEL mode)
                                    |
   ohoutrans-chrysalis   graph construction → clustering → read assignment →
                       quantification → component partitioning
                                    |
   ohoutrans-butterfly   component-level path search + EM support estimation +
                       transcript output
                                    |
   harvest             <out>.ohoutrans.fasta + gene_trans_map
                                    |
   regroup (on by default)  de-redundancy delivery chain
                       → principal.fa + family_map
                       (disable with --no-regroup; see "Default outputs")
                                    |
   ohoutrans-common      low-level primitives: 2-bit k-mer encoding /
                       FASTA·FASTQ reading / sdbm seq_hash / drand48 /
                       read-name normalization, etc.
```

## Multi-k iterative assembly (default since v0.5.0)

ohoutrans enables multi-k iterative assembly by default: a single large k tends to lose low-coverage regions below pruning thresholds while over-branching in high-coverage regions. The multi-k strategy: `--multi-k auto` picks the k sequence from the read length (`lower=int(RL/3)`, `upper=int(RL/2)-1`, rounded down to odd, clamped to the supported domain k≤63), runs the lower-k rounds first (graph building only, no transcript output), and injects all k-mers of their inchworm contigs into the next round's count table in presence-only form (count=1, leaving depth-pruning semantics untouched). `--no-multi-k` disables multi-k; an explicit `--multi-k 29,49,63` overrides the sequence (2–3 values recommended).

Companion change: k-mer keys widened from u64 to u128 (`KmerId`), supporting k≤63 (was 32); the counts_bin cache format is versioned as TRM2 (old TRMC files are rejected and recomputed — do not reuse workdirs across versions).

Measured recall gains (R_full = fraction of reference transcripts assembled at ≥95% coverage and ≥95% identity; see `docs/opt-log.md`):

| Data | single k=25 | two-k | three-k |
|---|---|---|---|
| Arabidopsis simulated (76bp, cross-validated on multiple datasets) | baseline | +1.3~2.0pp, P −0.1~−2.2pp | — |
| Real RNA-seq (150bp, 21.35M PE pairs, ~436Mb-genome species) | 31.5% | **43.9%** ([49,63], +12.4pp) | **45.3%** ([29,49,63], another +1.4pp) |

Longer reads and more complex transcriptomes benefit more; on 150bp real data the recall gain is +44% relative.

## Compatibility and implementation boundaries

**Explicitly unsupported**: salmon abundance estimation, bowtie (`--no_bowtie` semantics always hold), jaccard-clip read clustering, long reads (`--long_read`), DNA mode (DNA assembly outside `--genome_guided`). These entry points either error out directly or are ignored with a warning.

**Option aliases**: `__KMER_SIZE` → `--KMER_SIZE`, `--min_kmer_cov` → `--min_kmer_count` (both spellings accepted for common command-line usage).

**Extension**: `--bfly_stack_mb` explicitly controls the path-search worker thread stack limit. The output-layer de-redundancy delivery chain (regroup: strict family splitting + read-support representative + principal truncation) **is on by default since v0.7.0** — see "Default outputs" above; `--no-regroup` turns it off with zero side effects. `--multi-k` (multi-k iteration + trusted contig injection) **is the default since 2026-08-30** (absent any flag it resolves to `auto`); `--no-multi-k` falls back to classic single-k. Special case: with `--path-engine gtasm` and no explicit `--multi-k`, the run is forced to single-k with a warning (gtasm has only been validated on k=25 graphs; an explicit `--multi-k` overrides, also with a warning). The pipeline logs the effective k sequence at startup (`multi-k: auto → [29, 37]` / `single-k: 25`).

**Intermediate layout (performance, accepted difference)**: `chrysalis/Component_bins/Cbin*/` no longer holds per-component `cN.graph.out` / `cN.graph.reads` / `cN.graph.allProbPaths.fasta` files (28k components ≈ 85k small files — prohibitive metadata round-trips on NFS). Instead each Cbin has two packed stores: `graphs.pack`/`graphs.idx` (QuantifyGraph output) and `butterfly.pack`/`butterfly.idx` (Butterfly output); the `.idx` is a fixed-size 32-byte record stream (component id / kind / offset / len, little-endian). The normalization `left.norm.*` convenience names are hard links to the long-named files instead of physical duplicate writes.

**Normalization output format (fq input)**: fq input now yields normalized **fa** directly (`left.norm.fa` / `{name}.normalized_K….fa`), skipping the full materialization of `norm.fq` and the downstream fq→fa pass — normalization already converts fq→fa internally, so selected records are extracted from the in-memory fa, byte-identical to "write fq then convert" (locked by tests). **norm.fq is no longer kept by default** — use `--no_cleanup` if you need it (both fq and fa are then written).

**Parallel non-determinism and equivalence criteria**:

- The parallel seed tie-breaking order is non-deterministic: even two runs of the same implementation may drift in their transcript multiset (observed self-comparison coverage band 78–94%); cross-validation against a reference implementation measured bidirectional coverage at 57–71% (see `docs/xcheck-upstream-report.md`). The differences are dominated by end-truncated variants of identical sequences (100%-identity containment), a legitimate consequence of parallel scheduling.
- Byte-for-byte comparison does not apply to full-pipeline outputs; equivalence is judged by "sequence multiset (with revcomp normalization) + ≥99% clustering" (`cargo xtask eval-upstream`).
- Output traversal order (hash order) is not guaranteed to match any other implementation; equivalence is always judged by multiset.

## Performance summary

See `docs/benchmarks.md` (per-stage cross-checks) and `docs/opt-log.md` (end-to-end optimization log) for details.

**Reference benchmark against the historical C++/Perl/Java toolchain:**

- k-mer count+dump: ~3.2× faster than jellyfish count+dump at ~1/7 peak memory, with byte-equivalent output multisets (sample_data PE 100k reads, 4 threads).
- inchworm: ~2× faster, ~14% lower peak RSS (single-threaded).
- chrysalis full chain: ~1/3.2 peak RSS (147 MB vs 466 MB).
- butterfly: nearly an order of magnitude faster on small components with ~27× lower peak RSS (no JVM startup/baseline overhead).
- End-to-end full sample_data run (30575 PE reads, 8 threads): ohoutrans ~9 s vs reference toolchain (incl. Perl/JVM) ~26 s.

**End-to-end speed improvements over early project versions:**

- Arabidopsis real data (PE, `--CPU 8`) end-to-end wall time **54 min → 17 min (-69%)**, with assembly metrics identical to baseline.
- Four optimizations: k-mer dump elimination (direct binary bridge, saves ~8 min), ReadsToTranscripts query structure 16.3×, normalization 3.6×, component partition writing 5.5× — all verified oracle/byte-level equivalent.

## Validation

- `cargo test --workspace`: 553 unit tests / component cross-checks, all green.
- Three-layer cross-validation (`cargo xtask`):
  - `xcheck-kmer / xcheck-inchworm / xcheck-chrysalis / xcheck-butterfly` — layers 1 and 2 (unit/pipeline level, checked against upstream binaries or goldens);
  - `xcheck-upstream [--full]` — layer 3 end-to-end cross-validation: truncated (default 50000 PE reads) / full-scale full-pipeline comparisons in both directions + eval statistics + both.fa cross-feed spot checks + SS(RF) synthetic small set; thresholds and calibration rationale in `docs/xcheck-upstream-report.md`;
  - `eval-upstream <ours> <orig>` — standalone eval report (exact match / 99% clustering / bidirectional coverage / gene counts).

Reference toolchain environment (for cross-validation): `TRINITY_SRC` (upstream source tree), jellyfish/java in conda env `trinity`; see `docs/setup.md`.

## Development docs

- `docs/implementation-map.md` — module implementation vs reference behavior notes (with difference list)
- `docs/benchmarks.md` — benchmark records
- `docs/backlog.md` — backlog and decision log
- `docs/setup.md` — environment and reference toolchain setup
- `docs/superpowers/plans/` / `docs/superpowers/specs/` — historical development-stage plans and design documents
