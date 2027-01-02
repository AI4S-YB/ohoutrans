# ohoutrans

English | **[中文](README.md)**

**ohoutrans** is an independent, Rust-native short-read RNA-seq **transcriptome assembler** with two modes (**we recommend `--ref` guided mode whenever you have a suitable reference**):
- **Reference-guided (`--ref`, recommended)**: if you have a conspecific or close-relative reference genome + GFF3/GTF (or close-relative transcript/CDS FASTA), prefer this mode. Instead of aligning reads to a genome with bowtie, it uses anchor placement, read recruitment, per-locus assembly, and unrecruited-read rescue to produce gene-assigned multi-isoform transcripts — beating reference-free de novo on exact protein recovery and BUSCO completeness with conspecific/close references. Its only optional external tool is `miniprot` (bundled in the Conda environment); ORF/protein/CDS/GFF prediction is built in and needs no Perl TransDecoder, ANNEVO, or other external predictor.
- **Classic de novo (reference-free alternative, zero dependencies)**: the default behavior when `--ref` is not passed. Best when you have **no suitable reference**, when your only reference is **cross-genus/distantly diverged** (where cross-species binning losses can exceed de novo), or as a complement to `--ref` output. Runs normalization, multi-k assembly, and de-redundancy in one binary.

Repository: https://github.com/shengxinzhuan/ohoutrans

---

## 1. Installation

Linux (primarily x86_64), no root needed at runtime. Rust **≥ 1.87** and a C compiler are required only when building from source. For the complete list of flags and advanced options, run `ohoutrans --help`.

### Option A: One-command Conda setup (recommended — includes build toolchain and `miniprot 0.18`)

Requires `conda` (if missing, install Miniforge into `$HOME/miniforge3` without root). From the repository directory:

```bash
git clone https://github.com/shengxinzhuan/ohoutrans.git
cd ohoutrans

bash scripts/install_conda.sh                # standard fast conda-forge access
bash scripts/install_conda.sh --cn-mirror    # faster mirror in mainland China (USTC mirror, does not modify ~/.condarc)
conda activate ohoutrans
ohoutrans --version
```

Useful options: `--update-env` (refresh environment packages after `git pull`), `--in-current-env` (install into the currently active conda environment), `--help`. Re-running the script reuses the existing environment and quickly rebuilds.

**Two common Conda hiccups**:
- `conda activate` raises `CommandNotFoundError`: run `source "$(conda info --base)/etc/profile.d/conda.sh"` first (or run `conda init bash` once and reopen your shell).
- Environment built, but `cargo` fetching crates.io times out or is very slow: configure a local sparse crates mirror in `~/.cargo/config.toml`, then re-run `bash scripts/install_conda.sh --in-current-env`.

### Option B: Build with cargo directly (Rust ≥ 1.87 + gcc/clang already installed)

```bash
cargo build --release --bin ohoutrans
# Binary: target/release/ohoutrans
```

To distribute as an archive, run `bash scripts/release.sh` and copy the resulting tar.gz to another machine of the same architecture. De novo runs with zero external dependencies; guided mode calls `miniprot` (version 0.18 recommended: `conda install -c bioconda miniprot=0.18`).

---

## 2. Default Usage (prefer `--ref` when a reference is available)

### 2.1 Recommended mode: reference-guided (`--ref`)

> **Why it is recommended**: with a conspecific or close-relative reference, default `--ref` achieves higher exact protein recovery and lower BUSCO missing rates than reference-free de novo (92.7%–94.0% vs 86.1% complete BUSCOs), and directly assigns every transcript to a reference `gene_id` with a two-column `gene_trans_map` and `full`/`partial`/`missing` manifest. Adding `--no-regroup` (included below) is handy when you want the unmerged per-reference-gene isoform set; omit it if you also want family de-redundancy.

By default (`--guided-engine bin`), ohoutrans runs: three-channel contig placement (DNA locus-unique anchors, pure-Rust protein anchors, miniprot `cs` blocks) → raw-read vote binning (including sample-contig-mediated votes in `auto`) → per-locus IRKE clean-contig extension + unitig-graph multi-isoform assembly → de novo + two-track miniprot rescue of unrecruited reads. **Every output base comes from the sample; reference bases are never emitted.**

Mode A: reference genome + GFF3/GTF (pass `--no-regroup` if you only want the per-gene isoform set; omit it to also run family de-redundancy):

```bash
ohoutrans --seqType fq --left R1.fq.gz --right R2.fq.gz \
  --ref genome.fa --gff annotation.gff3 \
  --CPU 16 --max_memory 32G --scratch /path/to/bigdisk/scratch \
  --output /path/to/results/sample_guided --no-regroup
```

Mode B: reference transcript / CDS FASTA (without `--gff`):

```bash
ohoutrans --seqType fq --left R1.fq.gz --right R2.fq.gz \
  --ref ref_transcripts.fa --ref-gene-map ref_tx_to_gene.tsv \
  --CPU 16 --max_memory 32G --scratch /path/to/bigdisk/scratch \
  --output /path/to/results/sample_guided_tx --no-regroup
```

> **Important**: `--ref-gene-map` is a two-column TSV (`ref_seq_id<TAB>gene_id`, `#` comments allowed). If your reference FASTA contains multiple isoforms per gene, **always supply it**; without it, **each FASTA sequence is treated as a separate gene locus**. In GFF mode, output `gene_id` is the gene feature `ID` (or `gene_id` for GTF).

About `miniprot`: by default ohoutrans looks for `miniprot` in PATH for the third placement channel and unrecruited rescue. If not found in PATH, it prints a `WARNING` and skips both (DNA and pure-Rust protein anchor channels still run — no crash). An invalid path passed explicitly via `--miniprot-bin` is an error.

### 2.2 Reference-free alternative: classic de novo

Paired-end (most common):

```bash
ohoutrans --seqType fq --left R1.fq.gz --right R2.fq.gz \
  --CPU 16 --max_memory 32G --scratch /path/to/bigdisk/scratch \
  --output /path/to/results/sample
```

- Single-end: `--seqType fq --single SE.fq.gz` (mutually exclusive with `--left/--right`).
- Multiple FASTQ files: comma-separate with matching order, e.g. `--left A_R1.fq.gz,B_R1.fq.gz --right A_R2.fq.gz,B_R2.fq.gz`.
- Stranded libraries: add `--SS_lib_type FR` or `RF` (`F` or `R` for single-end); unset means unstranded. For FASTA input use `--seqType fa` (`.gz` auto-detected).
- **Lower front-end counting and IRKE memory**: for `33 ≤ k ≤ 64`, k-mer counting keeps sharded narrow-key tables directly instead of merging them into one large hash map (trusted injection, pruning, and the IRKE concurrent catalog all reuse the shards directly; the `TRM3` checkpoint format is unchanged), and IRKE threads (`--inchworm_cpu`) default to following `--CPU`. On a full benchmark RNA-seq sample with default multi-k (`49,63`) at `--CPU 24`, peak RSS (`VmHWM`) across counting plus both IRKE rounds drops from **37.40 GiB to 23.40 GiB (−37.4%)** with 100% identical `TRM3` k-mer count multisets; details in [`docs/benchmarks.md`](docs/benchmarks.md).

### 2.3 Output files (in the parent directory of `--output`)

With `--output /data/sample`, results are written in `/data/` prefixed with `sample.` (a `/data/sample/` directory also exists for run files — main outputs are NOT inside it):

| File | What it contains and when to use it |
|---|---|
| `sample.ohoutrans.principal.fa` | **De-redundant representative set (regroup ON by default)**: one representative per family chosen by raw-read voting, filtered by default to **≥500 bp** length and **≥10** read votes. Use for BUSCO, gene-set statistics, functional annotation |
| `sample.ohoutrans.fasta` | **Full transcript set (no de-redundancy)**: all isoforms and candidates. Use for quantification and alternative splicing; in guided mode records are named `<gene_id>_i1`, `<gene_id>_i2`, … |
| `sample.ohoutrans.family_map` | Two-column TSV: `family_id<TAB>transcript_name`; `principal.fa` headers start with the family ID |
| `sample.ohoutrans.fasta.gene_trans_map` | Two-column TSV: `gene_id<TAB>transcript_name`, ready for downstream tools such as `regroup` |
| `sample.ohoutrans.longest.fa` | **Longest transcript per gene** (built-in ORF stage, ON by default; grouped by `gene_trans_map` gene_id, ties by transcript name) |
| `sample.ohoutrans.orf.transcripts.fa` | Selected **coding representative transcript** per gene (default: isoform with longest ORF; fallback longest; in `--ref` mode default reference-protein miniprot polish is applied; `--orf-longest-transcript` restores strict longest) |
| `sample.ohoutrans.orf.pep.fa` | Longest ORF protein on the coding representative (terminal `*` removed) |
| `sample.ohoutrans.orf.cds.fa` | Corresponding longest ORF CDS nucleotide (coding orientation; complete ORFs include terminal stop codon) |
| `sample.ohoutrans.orf.gff3` | `gene`/`mRNA`/`exon`/`CDS` on transcript sequences (partial CDS flagged `5_prime_partial`/`3_prime_partial`) |
| `sample.ohoutrans.orf.tsv` | Per-gene ORF audit table (lengths/n_isoforms/is_longest/polished/polish_edits/type/strand/coordinates/protein_len/start&stop) |

- With `--no-regroup`: only `.ohoutrans.fasta` and `.ohoutrans.fasta.gene_trans_map` are produced.
- **Extra guided-mode sidecars** (prefixed with `sample.ohoutrans.`):
  - `gene_manifest.tsv`: per-reference-gene summary (10-column TSV). Key column `status`: **`full`** = locus exonic coverage ≥90%; **`partial`** = covered but below `full`; **`missing`** = zero assigned transcripts and zero reference coverage. Other columns report transcript count, reference exonic length, coverage fraction, identity, placement sources, and recruited-read/contig support counts.
  - `placements.tsv`: which gene each contig segment placed to, strand, coordinate intervals, and placement channel source.
  - `novel.fa`: de novo contigs not placed to any reference locus and ≥ `--min_contig_length` (`novg000001`, …); **the sidecar always keeps the full set**. Merging into the main FASTA is controlled by `--contig-novel` (default `on`): by default it merges novel contigs with length ≥ `--novel-min-len` (600 bp) and 21-mer overlap < `--novel-max-main-overlap` (default 0.3) against reference-assigned transcripts, under matching `novg*` IDs (sequences 100% sample-derived). Use `off`/`--no-contig-novel` for sidecar only, or `auto` for the legacy >4% divergence rule.

### 2.4 BUSCO completeness benchmark (longest transcript per gene)

Every arm is reduced to the **longest transcript per gene** by the same rule (`ohoutrans` arms grouped by `gene_id` from `gene_trans_map`; StringTie grouped by `gene_id` from its GTF with `gffread -w` sequences) and evaluated with **BUSCO 6.1.0 `-m transcriptome`** (default Metaeuk + HMMER) on offline **`embryophyta_odb10`** (`n=1,614`). All guided arms run default `--guided-engine bin`, default `auto` recruitment, default rescue ON, default `--contig-bridge auto`, and default `--contig-novel on` (longest sets on all four tiers therefore include the filtered merged novel genes):

| Assembly source (same target sample) | Longest transcripts (genes) | N50 (bp) | C (complete) | S (single-copy) | D (duplicated) | F (fragmented) | M (missing) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Reference-free de novo (default multi-k) | 62,394 | 1,580 | 86.1% | 84.1% | 2.0% | 7.6% | 6.3% |
| **Guided, conspecific reference (`--ref`)** | 25,498 | 1,887 | **93.2%** | 91.3% | 1.9% | 3.7% | 3.1% |
| **Guided, close-relative reference A (`--ref`)** | 24,710 | 1,876 | **94.0%** | 91.8% | 2.2% | 3.5% | 2.5% |
| **Guided, close-relative reference B (`--ref`)** | 23,706 | 1,877 | **92.7%** | 90.6% | 2.0% | 4.2% | 3.2% |
| Guided, cross-genus outgroup reference C (`--ref`) | 23,382 | 1,989 | **89.5%** | 86.1% | 3.4% | 3.9% | 6.6% |
| HISAT2+StringTie (splice-aware alignment to target genome, baseline) | 22,792 | 2,103 | 95.4% | 93.1% | 2.3% | 3.2% | 1.4% |
| Conspecific official EviAnn annotation (reference ceiling) | 35,658 | 1,914 | 95.5% | 93.1% | 2.4% | 1.9% | 2.6% |

Key takeaways:
- **All four `--ref` tiers now beat de novo on BUSCO `C` (86.1%)**: conspecific and close relatives reach **92.7%–94.0%**, cutting missing BUSCOs from 101 down to **41–51** (50–60 more core conserved genes recovered), with `D` low at 1.9%–2.2%; cross-genus reaches **89.5%** with `M` 106. The conspecific/close gain comes from default `--contig-novel on`: reference GFFs lack gene models (CDS/protein) for some conserved genes whose full transcripts exist among unplaced contigs. Merging novel contigs of ≥600 bp with 21-mer overlap <0.3 to reference-assigned transcripts recovers **+17 / +20 / +32** extra complete BUSCOs (only +1 `D` each and only a 0.34–0.37pp `iprec` dip), with protein and BAM `id95` also slightly higher (+0.01 to +0.61pp).
- **Cross-genus `--ref` is competitive and highly complementary to de novo**: cross-genus `C` is **89.5%** (`S` 86.1% matches de novo, `F` 3.9% is well below de novo's 7.6%; `D` 3.4% and `M` 6.6% are slightly above de novo's 2.0% / 6.3%), with protein `id95` **77.14%** and BAM-supported `id95` **89.45%** (cross-genus `C/D/F/M` integers are identical to the previous release under the new overlap filter).
- **Complementarity and structure**: de novo and conspecific `--ref` complementarity improves further (50 unique to de novo, 164 unique to `--ref`, **union 1,554 / 96.3%**). Cross-genus `--ref` is also highly complementary to de novo (**154** unique complete in cross-genus `--ref`, **99** in de novo, **union 1,544 / 95.7%**). Conspecific exact reference-intron-chain share is **31.19%** (still above StringTie's 30.41%). Because longest sets now include filtered novel genes on all tiers, longest-set sizes are 23.4k–25.5k with N50 1,876–1,989 bp (natural sample length distribution). All four rows are cross-checked against both BUSCO JSON and `full_table.tsv`; mechanisms and ablations are in section 10 of [`docs/guided-benchmark.md`](docs/guided-benchmark.md).

### 2.5 Built-in pure-Rust ORF prediction (ON by default)

External Perl TransDecoder/ANNEVO predictors are no longer needed: ohoutrans natively includes a complete pure-Rust ORF stage (6-frame ORF enumeration + cross-isoform selection + `--ref` reference-protein polish), writing by default `<stem>.longest.fa`, `.orf.transcripts.fa`, `.orf.pep.fa`, `.orf.cds.fa`, `.orf.gff3`, and `.orf.tsv` without Perl TransDecoder, ANNEVO, or extra dependencies.

- ORF enumeration is compatible with TransDecoder LongOrfs conventions for comparison with legacy pipelines: 6 reading frames on both strands, partial/internal stop-to-stop ORFs allowed by default, default `--orf-min-aa 100` (same `-m` convention); it additionally provides cross-isoform selection and `--ref` reference-protein polish;
- **Default isoform-aware selection**: evaluate longest ORF across all isoforms per gene and pick the longest-ORF transcript as coding representative (`orf.transcripts.fa`); `longest.fa` still holds the true longest transcript. `--orf-longest-transcript` restores strict longest-transcript mode;
- **`--ref` reference-protein polish (default ON)**: runs `miniprot --trans` with the `RefCatalog` reference proteins, parses `cs:Z` in pure Rust to repair 1-2 bp frameshifts (F delete / G codon completion) and remove retained short introns >=20 bp, then recomputes the longest ORF on the repaired transcript; `--no-orf-polish` disables it. The Rust output is identical to the validated Python polish; across all 13 species protein BUSCO reaches **own-ref mean 93.88% (median 94.0%) / Atha-ref mean 92.04% (median 92.6%)** (up from 93.22%/90.62% without polish, above raw RefAnno 3-way merge 90.32%/89.72%, ANNEVO 89.16%/87.93% and Perl TransDecoder 77.22%/75.76%; own-ref close to transcript BUSCO 93.95%; brap 92.4%, chir 90.5%);
- Flags: `--no-orf`, `--orf-min-aa <N>`, `--orf-complete-only` (complete ATG..stop only), `--orf-longest-transcript`, `--orf-polish` / `--no-orf-polish` (default ON);
- Validation (`embryophyta_odb10` protein BUSCO): default isoform-aware selection without polish gives **13-species own-ref mean 93.22% / Atha-ref 90.62%**; adding the built-in `--ref` reference-protein polish gives **own-ref 93.88% (median 94.0%, range 89.8–97.1%) / Atha-ref 92.04% (median 92.6%, range 86.3–97.1%)**, both above raw RefAnno 3-way merge (90.32%/89.72%), ANNEVO (89.16%/87.93%) and Perl TransDecoder (77.22%/75.76%), with own-ref close to transcript BUSCO 93.95%; brap **92.4%** / chir **90.5%**. For exact Perl-TD equivalence with `--orf-longest-transcript`, protein sequences match Perl TD per-gene longest ORFs >99.96% (only same-length tie differences) and BUSCO matches raw longest (80.2/60.0) and polished (91.8/88.8);
- Note: LongOrfs-equivalent longest-ORF prediction (no Pfam filtering); partial ORFs are flagged in GFF/TSV. Full rules/outputs/validation: [`docs/orf-prediction.md`](docs/orf-prediction.md).

### 2.6 Optional advanced: external ANNEVO/RefAnno integration and independent audit (not required by default)

The default run already produces per-gene longest transcripts, coding representatives, and protein/CDS/GFF via the built-in ORF stage (including `--ref` reference-protein polish); **no external TransDecoder/ANNEVO/RefAnno predictor is needed**. The scripts below are only optional:

- `scripts/polish_transcripts.py`: independently audit/re-run the same rule as the built-in `--ref` polish (reference-protein miniprot `cs` repair of 1-2 bp frameshifts + default removal of retained introns >=20 bp; `--no-remove-introns` disables);
- `scripts/rescue_cds.py`: if you already have an external ANNEVO GFF, rescue its CDS boundaries (**partial ORFs allowed by default**, flagged with `5_prime_partial` / `3_prime_partial`; `--no-allow-partial` keeps complete ATG..stop ORFs only), with a per-mRNA audit TSV;
- Optional external-pipeline reference numbers: brap protein BUSCO rises from 88.0% (raw ANNEVO) to **92.6%** (external polish + rescue); chir from 83.6% to **89.6%**; the built-in default already reaches 92.4%/90.5%. Full commands/options/outputs: [`docs/transcript-polish.md`](docs/transcript-polish.md).

```bash
# optional: only when integrating an external ANNEVO pipeline
python3 scripts/polish_transcripts.py --transcripts longest.fa --ref-proteins ref.faa \
  --miniprot miniprot --out-fasta polished.fa
# run external ANNEVO on polished.fa to get predictions.gff / proteins.faa
python3 scripts/rescue_cds.py --fasta polished.fa --gff predictions.gff \
  --proteins proteins.faa --out-gff rescued.gff3 --out-proteins rescued.faa
```

Caveats: normal use only needs the built-in `.orf.*` outputs from `ohoutrans`; `miniprot` (0.18) is the optional external tool for `--ref` built-in polish and the scripts (if missing from PATH, built-in polish falls back/skips without affecting pure ORF outputs). G-token insertions choose a codon encoding the reference AA, so validate edits against reads for distant references/release use, and keep partial CDS flagged.

### 2.7 Resume and common pitfalls

- **Resume**: re-run the same command with the **same `--output`** (and **same `--scratch`** if you set one). Completed stages with `.ok` markers are skipped. `.ok` markers **do not check parameter changes** — use a fresh `--output` or remove stale checkpoints/intermediates when changing inputs or upstream settings (guided mode guards against mixing different `--ref`/`--gff`; recomputing rescue or local assembly reuses upstream placement and `bins/`).
- **Prefer an explicit `--scratch` on a real disk**: by default intermediates go under `${TMPDIR:-/tmp}` in a hash-named directory. If `/tmp` is tmpfs (RAM-backed), tens of GB of intermediates can trigger OOM. When you pass `--scratch` explicitly, ohoutrans trusts it (no space pre-check or automatic fallback directory).
- **`--max_memory` is not a hard RAM cap**: it accepts only a positive integer + `G` (e.g. `32G`; `1.5G` or `16000M` are rejected). It checks a minimum memory budget before normalization/k-mer counting and guides hash-table preallocation, but **cannot prevent OS OOM kills**. If OOM-killed, first check that scratch is not on tmpfs, then reduce `--CPU` while keeping normalization on, and resume.
- **Do not pass Trinity/bowtie flags**: `--no_bowtie`, `--no_salmon`, `--genome_guided`, `--JM`, etc. are unknown options and cause an immediate exit (code 1). Use `--ref` for reference-guided assembly.
- **k-mer flags**: single-k uses `--KMER_SIZE` (not `-K`), which implies single-k mode when given alone; it conflicts with `--multi-k`, `--no-multi-k`, and `--recursive`.
- **Never run two jobs concurrently with the same `--output`**: they share scratch and `.ok` files. Also, parallel seed tie-breaking makes byte-for-byte `diff`/`cmp` between two runs non-identical — compare sequence sets or metrics instead.

---

## 3. Recommended Parameters

**Which mode to pick**: `--ref` default now exceeds pure de novo on BUSCO `C` across all four reference tiers (89.5%–94.0% vs 86.1%) with strong complementarity (96.3% / 95.7% unions for conspecific and cross-genus). Prefer `--ref` whenever you have a conspecific or close-relative reference; for cross-genus references combining `--ref` with de novo is recommended, and reference-free de novo remains a good low-duplication control.

The defaults are already tuned as the recommended starting point. Change a setting below only for a specific scenario; run `ohoutrans --help` for every flag and advanced tuning knob.

### 3.1 General and resource settings

| Scenario | Recommended setting | Notes (default) |
|---|---|---|
| More threads | `--CPU 16` | Default `2`; IRKE threads follow it by default (`--inchworm_cpu` overrides). Sharded direct counting largely decouples counting memory from thread count, though other parallel stages can still use more RAM with more threads |
| Memory budget | `--max_memory 32G` | **Required**; set slightly below the memory allocated by your scheduler (the full sample above peaks at ~23.4 GiB across counting+IRKE at `--CPU 24`, for sizing reference) |
| Scratch location | `--scratch /data/big/scratch` | Strongly recommended on a real disk (avoid tmpfs RAM pressure) |
| Minimum transcript length | `--min_contig_length 200` | Default `200` (minimum allowed `100`); also the length cutoff for guided novel sidecars |
| k-mer strategy | Keep default `auto` | Auto multi-k from read length (top k capped at 63, e.g. `49,63` for 150 bp). Explicit list: `--multi-k 25,49,63` (strictly increasing, `15..=127`); single k only for special comparisons: `--KMER_SIZE 25` |
| Minimum k-mer count | `--min_kmer_count 1` | Default `1` (alias `--min_kmer_cov`); avoid raising blindly on very low-depth libraries |

### 3.2 De-redundancy (regroup, ON by default)

| Scenario | Recommended setting | Notes |
|---|---|---|
| Full isoform set only | `--no-regroup` | Only writes `.fasta` and `gene_trans_map` |
| Too few / too many short reps filtered out | `--principal-min-len 200 --principal-min-supp 2` | Default length gate `500`, vote gate `10` |
| Relax length only, keep read voting | `--principal-min-len 300` | Vote gate stays at `10` |
| No gates, longest sequence per family | `--principal-min-len 0 --principal-min-supp 0` | **Note**: `--principal-min-supp 0` also disables raw-read voting and picks longest sequences (skips scanning raw reads) |
| More permissive family merging | `--regroup-cov 0.6` | Default `0.7` (0–1); lower values merge more and yield fewer families |

Do not combine regroup tuning flags with `--no-regroup` (ignored with a warning or rejected for conflicting semantics).

### 3.3 Reference-guided (`--ref`) recommended settings

| Scenario | Recommended setting | Notes (default) |
|---|---|---|
| Standard conspecific / close-relative reference | Just `--ref` (+ `--gff`), plus `--no-regroup` if desired | Default `bin` engine, contig recruitment `auto`, unrecruited rescue ON, miniprot ON |
| Built-in protein/CDS/GFF output | No extra flags (`.orf.*` written automatically) | Built-in pure-Rust ORF stage: per-gene longest transcript + coding representative + longest ORF protein/CDS/GFF/TSV; `--no-orf` disables; `--orf-min-aa`/`--orf-complete-only`/`--orf-longest-transcript`/`--no-orf-polish` tune |
| Cross-species / distant reference | Use default `auto`; try `--contig-recruit on` for very divergent references | `auto` enables sample-contig-mediated vote recruitment when non-DNA-only placed contigs exceed 4% (measured ~10% on cross-genus references vs ~2% on conspecific/close ones). `--no-contig-recruit` forces off (conflicts with `--contig-recruit`) |
| Spliced-slice gap bridging on distant references | Keep default `--contig-bridge auto` | Default `auto` uses the same divergence signal as `--contig-recruit auto` (non-DNA-only placed contigs >4%: measured ~1.9% conspecific, ~2.0–2.4% close relatives, ~9.6% cross-genus). When on, full sample contigs placed at a locus are added to its local graph (`--guided-engine bin`) so slice gaps do not break internal k-mer connectivity; OFF uses zero extra memory and keeps exact Layer-1 outputs on conspecific/close references. Override with `on`/`off` or `--no-contig-bridge` |
| Unrecruited-read rescue | Keep default ON; pass `--no-unrec-rescue` to save ~half a minute | De novo assembly of unrecruited reads plus two-track miniprot decomposition and exon-block feedback into local graphs. `--unrec-min-contig` (default `120`, ≥60) sets minimum unitig length sent to miniprot |
| Include novel contigs in main FASTA | Keep default `--contig-novel on` | Default `on` merges novel contigs of length ≥ `--novel-min-len` (default `600`) and 21-mer overlap < `--novel-max-main-overlap` (default `0.3`; `1` disables filter) against reference-assigned transcripts into main FASTA and `gene_trans_map` under matching `novg*` IDs (sidecar always keeps all). `off`/`--no-contig-novel` = sidecar only; `auto` = legacy >4% divergence rule. Legacy `--guided-include-novel` keeps legacy behavior (length 0 and overlap 1 unless set) |
| Cap isoforms per gene | `--guided-max-isoforms 5` | Default `10` (≥1); clean-exon score ranking keeps clean isoforms first |
| Local graph sensitivity / memory guard | `--guided-local-k 31`, `--guided-min-cov 2` | Local de Bruijn k (default `31`, 15..=31) and minimum k-mer count (default `2`, ≥1); `--guided-max-reads-per-locus` (default `2000000`) caps per-locus reads |
| A/B test the `graph` engine | Add `--guided-engine graph` on the same `--output`/`--scratch` | Reference scaffold in graph + dual-evidence decoding with sample-witness gating (`bin` remains default). `--guided-ref-weight` (default `1.0`, `0` = sample-only prior) and `--guided-witness-cov` (default `2`). Both engines share upstream contigs, placements, and `bins/`, but use separate locus FASTA caches and `.ok` checkpoints, so switching engines never recomputes upstream stages or overwrites the other engine's cache |
| miniprot path or disable | `--miniprot-bin /path/to/miniprot` or `--no-miniprot` | Default `miniprot` in PATH; `--no-miniprot` skips the miniprot placement channel and unrecruited rescue. Also `--miniprot-max-intron` (200000), `--miniprot-min-contig` (300), `--miniprot-keep-frac` (0.5) |
| DNA/protein anchor fine-tuning | Defaults are recommended | `--guided-seed-k` (21), `--guided-min-anchors` (2), `--guided-min-margin` (2.0), `--guided-protein-k` (5, `0` turns protein anchors off), etc. — see `--help` for all |

**Guided-mode compatibility**: cannot be combined with `--recursive` or a non-`classic` `--path-engine` (`rnaspades`/`gtasm`) — both are usage errors. `--gap-close-spades`, `--graph-clean-rnaspades`, and `--stitch` are ignored with a warning in guided mode. Conversely, `--guided-*` flags passed without `--ref` only emit a warning and are ignored, leaving classic de novo untouched.

---

## 4. Capability Changes (Version History)

### Current mainline (main branch, v0.9.0)

- **Built-in pure-Rust ORF prediction (ON by default)**: every run writes per-gene longest transcript, selected coding representative, and longest-ORF protein/CDS/GFF/audit files (`.longest.fa`, `.orf.transcripts.fa`, `.orf.pep.fa`, `.orf.cds.fa`, `.orf.gff3`, `.orf.tsv`); default selects the coding isoform with the longest ORF across all isoforms (`--orf-longest-transcript` restores strict longest), giving 13-species own-ref **93.22%** / Atha **90.62%** before polish and **own-ref 93.88% (median 94.0%) / Atha-ref 92.04% (median 92.6%)** with default `--ref` polish (both above raw RefAnno 3-way merge 90.32%/89.72%, ANNEVO 89.16%/87.93% and Perl TransDecoder 77.22%/75.76%; own-ref close to transcript BUSCO 93.95%); brap 92.4% / chir 90.5%, ~2.4s for 235k brap isoforms; `--ref` mode additionally applies pure-Rust reference-protein miniprot polish by default (F/G frameshift repair + retained intron >=20bp removal; `--no-orf-polish` disables), raising brap to 92.4% / chir 90.5% (identical to validated Python polish); LongOrfs rule equivalence matches Perl TD >99.96% protein identity and identical BUSCO under `--orf-longest-transcript`. Details: [`docs/orf-prediction.md`](docs/orf-prediction.md).
- **Optional advanced scripts: external ANNEVO/RefAnno integration and audit (built-in default needs no external predictor)**: `scripts/polish_transcripts.py` (same rule as built-in polish for independent audit) and `scripts/rescue_cds.py` (external ANNEVO GFF CDS boundary rescue with partial ORFs allowed/flagged by default); the external pipeline reaches 88.0% -> **92.6%** on brap and 83.6% -> **89.6%** on chir versus raw ANNEVO, while regular use should take built-in `.orf.*` outputs directly (see [`docs/transcript-polish.md`](docs/transcript-polish.md)).
- **Project and output renaming**: binary, crates, and default output suffixes are now `ohoutrans` (`*.ohoutrans.fasta`, `*.ohoutrans.principal.fa`, replacing `.Trinity.*`). **Update hardcoded legacy paths** (v0.7.0 and earlier tagged binaries still write `.Trinity.*` names).
- **One-command Conda setup and CLI self-checks**: added `environment.yml` and `scripts/install_conda.sh` (with `--cn-mirror`); all release binaries support `--help` / `--version` with strict flag validation.
- **New non-Trinity reference-guided mode (`--ref`)**: supports genome+GFF3/GTF and reference transcript/CDS FASTA references; three placement channels (DNA locus-unique anchors, pure-Rust six-frame protein anchors, miniprot `cs` blocks) plus per-locus IRKE + unitig multi-isoform assembly on sample bases only. Produces a standard two-column `gene_trans_map`, runs `regroup` by default, and adds `gene_manifest.tsv` (`full`/`partial`/`missing`) and sidecars, with checkpoint resume and cross-reference guards.
- **Dual locus engines and steadily stronger cross-species performance**: `bin` engine improved continually alongside an optional `graph` engine (`--guided-engine graph`) with sample-witness gating (never outputs purely reference-unwitnessed bases). Followed by clean-exon candidate scoring, sample-contig-mediated recruitment (`auto`, +protein on cross-genus references), unrecruited-read de novo + miniprot rescue, and the latest **local projection end extrapolation + two-track unrecruited rescue** (strict long paths plus relaxed `cs` exon blocks fed into local graphs, fixing false breaking of overlapping unitigs due to unanchored flanks at cross-species divergence).
  - Current default (including micro-bubble cleanup below) measured on fresh end-to-end `auto` runs: expressed protein `id95_cov90` reaches **83.99%** (conspecific), **81.42%** (close-relative A), and **73.50%** (cross-genus C); BAM-supported `id95` reaches **96.53% / 93.72% / 85.33%**. Merging **1–2 bp frameshift micro-bubbles** before the isoform cap (keeping longest-ORF representatives) raises longest-transcript BUSCO completeness by **+2.7 to +3.6pp** across all four reference tiers (novel sidecars and peak memory unchanged; exact reference-intron-chain share dips ~1.3–1.8pp). New `--contig-bridge auto` (default) turns full-contig bridging into local graphs on diverged references (>4% non-DNA-only placements) while leaving conspecific/close outputs unchanged, lifting cross-genus protein `id95` by another +6.15pp and BUSCO `C` by +2.6pp. Adding relaxed miniprot secondary outputs in Stage 3c and clean default novel merging (`--contig-novel on` default, `--novel-min-len` default 600, `--novel-max-main-overlap` default 0.3) brings default expressed protein `id95` to **84.06% / 81.74% / 81.01% / 77.11%** and BAM `id95` to **96.58% / 94.04% / 93.17% / 89.45%** across the four tiers (conspecific / close A / close B / cross-genus C), with all four BUSCO `C` at **93.2% / 94.0% / 92.7% / 89.5%** (all above de novo 86.1%; `D` rises by at most +1 versus the novel-off baseline). Details in [`docs/guided-benchmark.md`](docs/guided-benchmark.md).
- **Full-thread IRKE default and another 37.4% cut in front-end peak RSS**: `--inchworm_cpu` now defaults to `--CPU` instead of a fixed 6 threads (~2.14× faster IRKE at 24 threads; explicit values are still honored and capped at `--CPU`). For `33 ≤ k ≤ 64`, counting and IRKE use **sharded narrow-key tables end-to-end**: the 512 shard maps are never merged into a single map, the IRKE concurrent catalog wraps the same shard maps in `RwLock`s with zero bucket copying (no `DashMap` copy), and the parallel assembly loop collects only `Some` contigs and drops the ~4.1 GiB seed-key array immediately after the loop (non-empty records keep their exact prior relative order). Other `k` values keep the wide-table path. On a full benchmark sample with default multi-k at `--CPU 24`, `VmHWM` peak across counting plus both IRKE rounds falls from **37.40 GiB to 23.40 GiB**; `TRM3` count multisets are 100% identical, and downstream guided protein `id95`, BAM `id95`, `R90`, and BUSCO stay within normal parallel-IRKE run-to-run variation ([`docs/benchmarks.md`](docs/benchmarks.md)).
- **VMA stability and flat-memory optimizations**: fixed VMA exhaustion (`vm.max_map_count`) during tens-of-millions read normalization caused by per-read heap allocations — contiguous buffers keep peak VMA around ~800–900 (limit 65,530), so **no root `sysctl` changes are needed**. Contiguous arenas for sequences, k-mer tables, and graph buffers also cut peak RSS and runtime substantially (early like-for-like tests dropped peak RSS from ~83 GB to ~21 GB depending on data and threads).

### Released tags (reverse chronological)

| Tag | Date | Main capability changes |
|---|---|---|
| `v0.9.0` | 2027-01-02 | **Built-in pure-Rust ORF prediction + reference-protein polish + optional downstream repair scripts**: every run writes per-gene longest transcript, selected coding representative, and longest-ORF protein/CDS/GFF/audit files (`.longest.fa` / `.orf.transcripts.fa` / `.orf.pep.fa` / `.orf.cds.fa` / `.orf.gff3` / `.orf.tsv`); default selects the longest-ORF coding isoform across all isoforms (`--orf-longest-transcript` restores strict longest); `--ref` mode adds pure-Rust reference-protein miniprot polish by default (F/G frameshift repair + retained intron >=20bp removal; `--no-orf-polish` disables). 13-species protein BUSCO (embryophyta_odb10): own-ref mean **93.88%** (median 94.0), Atha-ref mean **92.04%** (median 92.6), above raw RefAnno 3-way merge (90.32%/89.72%), ANNEVO (89.16%/87.93%) and Perl TransDecoder (77.22%/75.76%), with own-ref close to transcript BUSCO 93.95%; brap 92.4% / chir 90.5%; brap 235k isoforms ~2.4s pure ORF, ~14s with polish. External TransDecoder/ANNEVO are no longer required by default; optional advanced scripts `scripts/polish_transcripts.py`/`scripts/rescue_cds.py` remain for external ANNEVO/RefAnno integration and audit; see `docs/orf-prediction.md` and `docs/transcript-polish.md`. |
| `v0.8.1` | 2026-12-31 | **Thread-limit fix**: reference anchor index (`LocusIndex`) and protein anchor index (`ProteinIndex`) construction in `--ref` mode now run inside the `--CPU`-sized local rayon pool (`pool.install`), preventing rayon's default global pool from spawning host-wide worker threads (e.g., 128) that persist until process exit and exceed `--CPU`. Default output sequences and results are unchanged. |
| `v0.8.0` | 2026-12-29 | **Renamed to `ohoutrans` with new reference-guided mode `--ref` (recommended)**: three-channel placement, read recruitment, per-locus assembly, unrecruited rescue, and clean default novel merging give **89.5%–94.0%** BUSCO `C` across four reference tiers (conspecific/close relatives 92.7%–94.0%, cross-genus 89.5%), all above de novo 86.1%; ships `gene_manifest.tsv`, `gene_trans_map`, optional `graph` engine, `.ohoutrans.*` output suffixes, and one-command Conda setup. **Speed and memory**: `--inchworm_cpu` defaults to `--CPU` (~2.14× IRKE speedup at 24 threads), and `33..=64` sharded narrow-key direct counting with zero-copy IRKE catalog cuts peak RSS across counting plus both IRKE rounds from **37.40 GiB to 23.40 GiB (−37.4%)**. |
| `v0.7.0` | 2026-10-29 | **De-redundancy (`regroup`) ON by default**: family splitting plus raw-read voting for representatives delivers both `principal.fa` and the full set; tunable via `--no-regroup` and friends. (This tagged binary still writes legacy `.Trinity.*` suffixes.) |
| `v0.6.0` | 2026-09-06 | Multi-k `auto` with confident-contig injection and multi-value k-mer index for read assignment become standard; 256-bit k-mer keys (explicit k up to 127, `auto` top k capped at 63 to protect low-expression recall); major speed/memory improvements and packed component storage to cut NFS small-file overhead. |
| `v0.5.0` | 2026-09-01 | **Multi-k iterative assembly ON by default** (lower-k contig fragments injected into later rounds); parallelized graph building, read assignment, and zero-copy normalization lift full-length recall well above single-k baselines. |
| `v0.4.0` | 2026-08-27 | I/O overhaul: packed component files, introduction of `--scratch` with space pre-check and fallback, direct FASTA output from normalization, global mimalloc — large end-to-end speedups. |
| `v0.3.0` | 2026-08-26 | First major end-to-end speedup (binary in-memory handoff after counting, faster read assignment); initial `--recursive` partitioned re-assembly mode and benchmark tooling. |
| `v0.2.0` | 2026-08-22 | Early POG / flow-decomposition experimental engines and initial `--recursive` exploration. (Note: `pogflow`/`flow` were later retired; `--path-engine` now only accepts `classic`, `rnaspades`, `gtasm`.) |
| `v0.0.1` | 2026-08-20 | First complete single-binary pipeline: native Inchworm, Chrysalis, and Butterfly stages plus normalization and k-mer counting in Rust, dropping Perl/Java/external counter runtime dependencies (single-k default k=25 at the time). |

---

## 5. Troubleshooting & Developer Docs

- **Killed by OS OOM**: (1) check whether `--scratch` (or default `/tmp`) is tmpfs (`df -T /tmp`) and move scratch to a physical disk; (2) halve `--CPU`; (3) set `--max_memory` to a realistic budget slightly below available RAM (e.g. `--max_memory 60G` on a 64 GB allocation) and keep normalization enabled.
- **Why don't two runs `diff` byte-for-byte?** Parallel contig tie-breaking and output iteration order vary slightly, changing a few terminal trims or record order. Compare sequence sets, BUSCO, or expression metrics instead.
- **Scope limits**: designed for short-read RNA-seq; not for long-read or DNA genome assembly or Trinity's bowtie `--genome_guided` (use `--ref` instead).
- **Stage-level debugging binaries**: four companion binaries (`ohoutrans-kmer`, `ohoutrans-inchworm`, `ohoutrans-chrysalis`, `ohoutrans-butterfly`) are built by `cargo build --release`. All support `--help` and `--version` (for `ohoutrans-butterfly`, use `--version` — `-V` there is log verbosity).
- **Developers**: run `cargo test --workspace` (and `cargo test -p ohoutrans --release` after core changes). Further design and raw benchmark records: [`docs/guided-benchmark.md`](docs/guided-benchmark.md) (guided and cross-species benchmarks), [`docs/benchmarks.md`](docs/benchmarks.md) (performance), [`docs/opt-log.md`](docs/opt-log.md) (optimization log), [`docs/implementation-map.md`](docs/implementation-map.md) (implementation map), and [`docs/setup.md`](docs/setup.md) (development cross-validation setup — not needed for normal builds).
