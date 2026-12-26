# ohoutrans

English | **[中文](README.md)**

**ohoutrans** is an independent, Rust-native **de novo transcriptome assembler** for RNA-seq. Give it paired-end or single-end short reads, and one program runs the entire pipeline — read normalization, assembly, and transcript output — plus an optional de-redundancy step that is **on by default**, handing you a ready-to-use "one representative per gene family" sequence set.

**Why ohoutrans**

- **One binary, start to finish**: no Perl, no Java, and no external jellyfish, bowtie, salmon, or seqtk tools to install.
- **Multi-k assembly out of the box**: automatically picks k-mer sizes based on your read length, covering both low-expression regions and complex alternative splicing. You usually don't need to tune K by hand.
- **Assembly + de-redundancy in a single run**: outputs both the complete transcript set (all isoforms) and a de-redundant representative set ready for gene-level analysis.
- **Built for large datasets**: normalization of tens of millions of reads no longer exhausts the kernel's memory map limit (`vm.max_map_count`) and crashes with `ENOMEM`. Runs as a normal user — **no root `sysctl` changes needed**.
- **Checkpoint resume**: if a run gets interrupted, rerun the same command and finished stages are skipped automatically.

> Repository: https://github.com/shengxinzhuan/ohoutrans

---

## Installation

### Requirements

- **Operating system**: Linux (x86_64 is the primary target). Running ohoutrans does not require root.
- **Build toolchain** (only needed when compiling from source):
  - Rust **1.87 or newer** (including cargo), stable channel recommended — install via [rustup](https://rustup.rs/);
  - A C compiler (`gcc` or `clang`) — ohoutrans's built-in mimalloc allocator compiles a small bundled C source file;
  - Network access to crates.io (or a configured cargo mirror) during the build.
- **The compiled binary has zero runtime dependencies** on Rust, gcc, Perl, or Java. You can copy it to another machine with the same CPU architecture and run it directly.

### Option 1: One-command Conda deployment (easiest for beginners)

ohoutrans **compiles into a single standalone binary with zero runtime dependencies**. The bundled [`environment.yml`](environment.yml) installs only what is needed *to compile it* (Rust ≥ 1.87, a C compiler, git) into an isolated Conda environment, and the install script places `ohoutrans` into that environment's `bin/`. Afterwards you just run `conda activate ohoutrans` in any terminal and invoke `ohoutrans` from any directory — no `target/release/...` paths to remember and nothing installed system-wide.

Prerequisite: `conda` or `mamba` on your machine (any Miniconda / Anaconda / Miniforge installation works). If typing `conda` gives `command not found`, install Miniforge into `$HOME/miniforge3` (no root needed):

```bash
# Only needed if you have no conda at all yet:
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh
bash Miniforge3-Linux-x86_64.sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
```

Then, from inside the cloned repository, run one command (it creates/updates the environment, compiles, and installs into the env's `bin/`):

```bash
git clone https://github.com/shengxinzhuan/ohoutrans.git
cd ohoutrans

# Standard (uses official conda-forge):
bash scripts/install_conda.sh

# For networks in China where conda.anaconda.org is very slow (~tens of KB/s):
# temporarily pulls conda packages from the USTC mirror WITHOUT touching ~/.condarc
bash scripts/install_conda.sh --cn-mirror
```

On subsequent runs (for example after `git pull` to install newer code), if the `ohoutrans` environment already exists with Rust installed, the script **reuses it directly and just rebuilds/reinstalls** (no network metadata refresh, and it never prunes other tools you added to the environment). Pass `--update-env` if you explicitly want to update environment packages from `environment.yml` first. Run `bash scripts/install_conda.sh --help` to see all script options.

Verify and use it:

```bash
conda activate ohoutrans
ohoutrans --version        # should print e.g. ohoutrans 0.7.0

# Run assembly directly with ohoutrans on PATH:
ohoutrans --seqType fq --left R1.fq.gz --right R2.fq.gz \
  --CPU 16 --max_memory 32G --output /data/results/sample
```

**Prefer to run the steps manually (or with mamba yourself)?** Identical result:

```bash
# Classic conda recommended (some mamba 2 versions solve this toolchain combo very slowly)
conda env create -f environment.yml --strict-channel-priority
conda activate ohoutrans
bash scripts/install_conda.sh --in-current-env
```

To remove the environment later: `conda env remove -n ohoutrans`.

**Four common Conda hiccups and how to fix them:**

1. **`conda activate` fails with `CommandNotFoundError: Your shell has not been properly configured`**: your shell hasn't been initialized for conda. For the current terminal, run `source "$(conda info --base)/etc/profile.d/conda.sh"` first, then `conda activate ohoutrans`. For a permanent setup, run `conda init bash` once and open a new terminal. (The automatic `install_conda.sh` mode handles activation internally, so it doesn't hit this.)
2. **Env creation sits on `Solving environment` for minutes (CPU at 100%)**: two usual causes — either your `~/.condarc` uses `channel_priority: flexible` (conda's default), where the multi-version gcc toolchain from `c-compiler` plus `rust` triggers heavy version backtracking; or some **mamba 2** versions are simply slow at solving this toolchain + `rust` combination. Use classic `conda` with `--strict-channel-priority` (as in the manual command above). Our one-command script uses classic `conda` and exports `CONDA_CHANNEL_PRIORITY=strict` internally by default (if you know your mamba is fast, you can opt in with `OHOUTRANS_USE_MAMBA=1 bash scripts/install_conda.sh`).
3. **Slow or timing-out conda package downloads**: `environment.yml` uses `conda-forge` only and includes `nodefaults` (avoiding Anaconda's commercial `defaults` channel and institutional license issues). For slow official-source connections in China, just use `bash scripts/install_conda.sh --cn-mirror`. For manual `conda env create` with a mirror, add `channel_alias: https://mirrors.ustc.edu.cn/anaconda/cloud` to `~/.condarc` first and pass `--strict-channel-priority`.
4. **Environment builds fine, but cargo hangs fetching crates.io**: Conda supplies the compiler; Rust library dependencies (`rayon`, `flate2`, etc. — all pure Rust, no system C library dependencies) come from crates.io. If crates.io is slow or blocked on your network, add a cargo registry mirror to `~/.cargo/config.toml` (create the file if missing), then rerun `bash scripts/install_conda.sh --in-current-env` to continue building (already-downloaded crates are reused):

   ```toml
   [source.crates-io]
   replace-with = 'rsproxy-sparse'
   [source.rsproxy-sparse]
   registry = "sparse+https://rsproxy.cn/index/"
   ```

What is inside `environment.yml`: just four entries — `rust >=1.87` (bundles cargo on conda-forge), `c-compiler` (conda-forge gcc + sysroot, which sets `CC` on activation), `git`, and `ca-certificates`. The install script compiles and installs `ohoutrans` plus the four stage tools (`ohoutrans-kmer`, `ohoutrans-inchworm`, `ohoutrans-chrysalis`, `ohoutrans-butterfly`) into the environment's `bin/`.

### Option 2: Manual cargo build (machine already has Rust ≥ 1.87)

```bash
git clone https://github.com/shengxinzhuan/ohoutrans.git
cd ohoutrans

# Build just the main assembler binary (fastest and all you need for assembly)
cargo build --release --bin ohoutrans

# Binary location: target/release/ohoutrans
```

Running `cargo build --release` builds the main binary plus four standalone stage tools. Normal assembly only needs `ohoutrans`; the other four (`ohoutrans-kmer`, `ohoutrans-inchworm`, `ohoutrans-chrysalis`, `ohoutrans-butterfly`) run individual stages on their own and are mainly for testing and debugging.

### Option 3: Package a tarball for another machine

```bash
bash scripts/release.sh
```

This builds the release binaries and produces `dist/ohoutrans-<version>-<commit>-<target>.tar.gz` (with a `.sha256` checksum file). Copy the tarball to your target Linux machine, extract it, and run `bin/ohoutrans` inside it.

### Verify installation and get help

Once built or installed, run these two commands first to confirm the binary works and matches the version you expect (for manual cargo builds use `./target/release/ohoutrans`; Conda users with an activated environment can just type `ohoutrans`):

```bash
./target/release/ohoutrans --version   # Conda users: ohoutrans --version
./target/release/ohoutrans --help      # Conda users: ohoutrans --help
```

`--help` writes to standard output (stdout), so `./target/release/ohoutrans --help | less` or piping into `grep` works directly. Running with no arguments, or passing an unknown flag or malformed value, exits with code 1 and prints an error on stderr pointing you to `ohoutrans --help`. On every real run startup, ohoutrans also prints the effective k-mer sequence and key settings to stderr — check those first lines to confirm your settings took effect.

All four stage tools shipped in the release tarball's `bin/` directory (`ohoutrans-kmer`, `ohoutrans-inchworm`, `ohoutrans-chrysalis`, `ohoutrans-butterfly`) also support `--help` / `-h` and `--version` (for example, `ohoutrans-kmer --version` prints `ohoutrans-kmer 0.7.0`). **One exception**: inside `ohoutrans-butterfly`, `-V` is the log-verbosity option (e.g. `-V 10`), so use `--version` (long form only) to check its version. For the other four binaries (including main `ohoutrans`), both `-V` and `--version` work.

---

## Quick start

### 1. Paired-end reads (most common)

```bash
./target/release/ohoutrans \
  --seqType fq \
  --left sample_R1.fq.gz \
  --right sample_R2.fq.gz \
  --CPU 16 \
  --max_memory 32G \
  --output /data/results/sample
```

### 2. Single-end reads

```bash
./target/release/ohoutrans \
  --seqType fq \
  --single sample.fq.gz \
  --CPU 8 \
  --max_memory 16G \
  --output /data/results/sample_se
```

### 3. Multiple files from one library / strand-specific libraries

If the same library was sequenced across multiple files (for example, several lanes), pass them as a comma-separated list. For strand-specific libraries, add `--SS_lib_type`:

```bash
# Multiple PE files: separate with commas, NO spaces; left and right lists must match order one-to-one
./target/release/ohoutrans \
  --seqType fq \
  --left lane1_R1.fq.gz,lane2_R1.fq.gz \
  --right lane1_R2.fq.gz,lane2_R2.fq.gz \
  --SS_lib_type RF \
  --CPU 16 \
  --max_memory 64G \
  --output /data/results/merged
```

- **Input formats**: `--seqType fq` (FASTQ) or `--seqType fa` (FASTA). Gzip compression is detected automatically from file contents (not the filename extension), so both `.gz` and plain-text files work directly.
- **Strand-specific libraries (`--SS_lib_type`)**:
  - Paired-end accepts only `FR` or `RF`; single-end accepts only `F` or `R`. Mismatched combinations fail immediately with a clear error.
  - For paired-end `RF`, R1 is reverse-complemented; for `FR`, R2 is reverse-complemented — aligning both mates to the same transcript orientation.
  - If you are unsure whether your library is stranded, **leave it unset**; the default is unstranded.

### Coming from other assembly pipelines? Watch out for these 4 things

1. **`--max_memory` is required and accepts only a positive integer plus `G`**: for example `32G` or `64G` (`g` works too; interpreted as multiples of 1024³ bytes). Values like `0G`, `1.5G`, or `16000M` are rejected with a message showing a valid example and pointing to `--help`. It is a memory *budget guardrail*, not a hard OS-level memory cap (see [FAQ](#faq-and-limitations)).
2. **Don't pass `--no_bowtie`, `--no_salmon`, or `--JM` out of habit**: ohoutrans never invokes bowtie or salmon, and doesn't take external hash-table sizing flags. Unknown flags fail immediately with `do not understand option: ...` (exit code 1) before any computation starts.
3. **Use `--KMER_SIZE` (not `-K`) to set a single k-mer size**: giving `--KMER_SIZE` by itself switches the run to single-k mode (with a warning). See [Choosing k-mer sizes](#choosing-k-mer-sizes) for exact rules.
4. **Know where output files land**: final outputs are written **next to** the `--output` path, using its full name as a filename prefix — not inside the `--output` folder. Details below.

---

## Output files

Suppose you ran with `--output /data/results/sample`. Here is what you get:

**Pay attention to the path**: the directory `/data/results/sample/` is created, but by default the main products are written **beside** it in `/data/results/`, prefixed with `sample.`:

| File (in the same directory as `--output`) | What it contains | When to use it |
|---|---|---|
| `sample.ohoutrans.principal.fa` | **De-redundant representative set (recommended default)**. Groups highly similar transcripts from the same gene into families (`rg000001`, `rg000002`, …) and picks the most reliable representative for each family using k-mer votes from your original reads. By default, only representatives with **length ≥ 500 bp and ≥ 10 read votes** are kept | Gene-set statistics, BUSCO completeness checks, functional annotation, gene-family analysis, sequence submission — anywhere you want "one representative per gene/family" |
| `sample.ohoutrans.fasta` | **Full transcript set (not de-redundant)**. Every assembled transcript, including alternative isoforms and paralog candidates, with no family merging or length/vote filtering | Building indices for expression quantification, differential expression, alternative splicing analysis — anything that **needs the full isoform set** |
| `sample.ohoutrans.family_map` | Family-to-member mapping table (tab-separated, two columns: `family_id` and `transcript_name`, e.g. first column `rg000001`, second column `c0_g1_i1`). Lists every transcript in the full set | Tracing a representative in `principal.fa` back to all member transcripts in the full set. A representative header looks like `rg000001_c0_g1_i1`: the `rg000001` part is the family ID, and everything after the first underscore (`c0_g1_i1`) is the transcript name used in `family_map` and `sample.ohoutrans.fasta` |
| `sample.ohoutrans.fasta.gene_trans_map` | Gene (assembly component) to transcript mapping table (two tab-separated columns: `gene_id` and `transcript_id`, e.g. `c0_g1` and `c0_g1_i1`) | Grouping isoforms by gene, counting isoforms per gene, or gene-level summaries |

Good to know:

- **Why isn't `ohoutrans.fasta` the de-redundant file?** To keep naming predictable: `*.ohoutrans.fasta` always holds the full transcript set, and the de-redundant representatives go into the companion `*.ohoutrans.principal.fa`. So **for the default de-redundant deliverable, look for `principal.fa`**. Keep the full set around too — `family_map` and the `principal.fa` names reference transcript names from it.
- **Want pure assembly with no de-redundancy at all?** Add `--no-regroup`. That produces only `sample.ohoutrans.fasta` and `sample.ohoutrans.fasta.gene_trans_map`.
- **Watch the summary line printed at the end of a run**: ohoutrans prints regroup statistics — total transcripts, how many families were formed, and how many representatives were dropped by the length/vote gates. If `principal.fa` looks much smaller than the full set, it's usually the default 500 bp / 10-vote filter doing its job, not lost assemblies.

---

## Tuning de-redundancy (regroup)

De-redundancy runs automatically after full-set assembly. The default recipe is: **strict family splitting + raw-read voting to pick representatives + a 500 bp / 10-vote threshold**.

Common adjustments:

| What you want | How to run it |
|---|---|
| Turn off de-redundancy entirely | `--no-regroup` |
| `principal.fa` feels too small; keep shorter or lower-support representatives | e.g. `--principal-min-len 200 --principal-min-supp 2` |
| Keep one representative per family, with no length or vote cutoffs | `--principal-min-len 0 --principal-min-supp 0` (**note**: setting votes to 0 also turns off raw-read voting, so representatives are simply the longest sequence in each family) |
| Keep the 500 bp length gate, but ignore vote counts | `--principal-min-supp 0` (again, no voting means no raw-read scan, and longest sequence is picked as representative) |
| Keep read voting, just relax the length gate | e.g. `--principal-min-len 300` (vote threshold stays at the default 10) |
| Families are split too finely; merge more aggressively | `--regroup-cov 0.6` (default `0.7`, range 0–1; lower values merge more readily and produce fewer families) |

Things to keep in mind:

- **The default vote threshold of 10 already runs raw-read voting.** Additionally, whenever you explicitly pass a `--principal-min-supp` value greater than 0, voting is turned on automatically (with a NOTE printed to stderr). Voting requires an extra scan and k-mer matching pass over your original reads, which costs extra time and disk I/O.
- Regroup tuning options only apply when regroup is enabled. Combining `--no-regroup` with conflicting flags (like `--principal-min-supp 5` or `--regroup`) is treated as a contradictory command line and fails with an error, while a few others (like `--regroup-cov`) are ignored with a warning. Simple rule: **if you are tuning regroup options, leave `--no-regroup` off**.

---

## Choosing k-mer sizes

By default, ohoutrans runs **multi-k iterative assembly**: it first builds linear contigs with a smaller k to capture low-coverage, easily fragmented regions, then feeds the k-mers from those contigs into the next, larger-k round as trusted evidence. Compared with a single fixed k, this recovers noticeably more low-expression transcripts on longer reads and complex transcriptomes.

**You don't have to compute any formula.** ohoutrans samples the first 1,000 reads from each input file to estimate read length and picks the k sequence for you. At startup, stderr shows exactly what was chosen, for example:

- 76 bp reads: `multi-k: auto → [29, 37]`
- 150 bp reads: `multi-k: auto → [49, 63]`

There are only four related flags:

| Option | Behavior and rules |
|---|---|
| (nothing) or `--multi-k auto` | **Default**. Computes a sequence of odd k values from the sampled read length (usually 1–2 values, e.g. `[29,37]` or `[49,63]`). In `auto` mode, the top k is capped at 63 |
| `--multi-k 29,49,63` | **Explicit k list**. Comma-separated integers that must be **strictly increasing**, each in **15..=127**. Two or three values are usually plenty. Cannot be combined with `--KMER_SIZE`, `--no-multi-k`, or `--recursive` |
| `--no-multi-k` | **Single-k mode**. Uses `--KMER_SIZE` (or 25 if you didn't specify `--KMER_SIZE`) |
| `--KMER_SIZE 31` (alias `__KMER_SIZE`) | Allowed range **1..=127**, default 25. **Heads-up**: passing `--KMER_SIZE` alone (without `--no-multi-k` or `--multi-k`) implicitly switches to single-k mode and prints a WARNING. To ask for single-k cleanly, write `--no-multi-k --KMER_SIZE 31` so the logs are unambiguous |

Practical recommendations:

- **Typical RNA-seq (50–150 bp reads)**: leave everything at default (`auto`).
- **150 bp real data with missing low-expression transcripts**: try an explicit `--multi-k 29,49,63` (the extra small k=29 round helps bridge low-coverage tails). Explicit lists are not bound by the auto cap of 63, but bigger k is not automatically better — check assembly quality (e.g. BUSCO or a reference alignment) before adopting a custom list.
- **Very short reads (<50 bp) or unusual library prep**: single-k via `--no-multi-k --KMER_SIZE <k>` is a reasonable thing to experiment with.

---

## Option reference

In a terminal, run `ohoutrans --help` (or `-h`) for a quick option summary and `ohoutrans --version` (or `-V`) for the version number. Common options grouped by task:

### Input and output

| Option | Default | Description |
|---|---|---|
| `--seqType` | **Required** | `fq` (FASTQ) or `fa` (FASTA); gzip is auto-detected |
| `--left` / `--right` | Required for PE | Paired-end R1 / R2 paths; multiple files separated by commas in matching order |
| `--single` | Required for SE | Single-end read paths; comma-separated lists supported. Cannot be mixed with `--left`/`--right` |
| `--SS_lib_type` | Unset (unstranded) | `FR` or `RF` (PE only); `F` or `R` (SE only) |
| `--output` | **Required** | Output path prefix. Final files land next to it with this prefix; the directory itself is also created |

### Compute resources and runtime control

| Option | Default | Description |
|---|---|---|
| `--CPU` | `2` | Number of worker threads. More threads is not always better — memory use climbs with thread count (see [Performance](#performance-reference)) |
| `--max_memory` | **Required** | Memory budget, formatted as a positive integer plus `G` (e.g. `32G`). Checked before normalization and k-mer counting: too small fails early with a suggested minimum. In later stages a tight budget only prints a warning |
| `--scratch <dir>` | Auto under `${TMPDIR:-/tmp}` | Where intermediate files are written. Explicit `--scratch` skips the startup disk-space check. Strongly recommended to point to a large disk (see [Intermediates and resume](#intermediates-and-checkpoint-resume)) |
| `--no_cleanup` | Off (some large temp files are deleted on success) | Keeps all large intermediates (`both.fa`, `left.fa`, `right.fa`, k-mer count caches, etc.). For FASTQ input, also writes out the normalized `.fq` alongside `.fa` |
| `--inchworm_cpu` | `min(6, CPU)` | Thread count for the linear contig extension (inchworm) stage; rarely needs changing |
| `--bfly_stack_mb` | `256` | Worker thread stack size limit (MB) for path search; increase only if you hit stack overflows on unusually huge components |

### Assembly and filtering basics

| Option | Default | Description |
|---|---|---|
| `--min_contig_length` | `200` | Minimum length (bp) of transcripts in the final output. Must be at least `100` |
| `--min_kmer_count` (alias `--min_kmer_cov`) | `1` | Minimum k-mer count to keep. Setting `2` can help suppress sequencing errors; avoid raising it on shallow datasets or graphs will fragment |
| `--no_normalize_reads` | Off (normalization is on by default) | Skip in silico read normalization. Normalization shrinks extreme depth and saves substantial downstream memory and runtime — **recommended to keep it on** |
| `--normalize_max_read_cov` | `200` | Maximum k-mer coverage kept during normalization; excess coverage is subsampled away |
| `--group_pairs_distance` | `500` | Read-pair grouping distance (bp); rarely needs changing |
| `--max_reads_per_graph` | `200000` | Maximum reads assigned to a single graph component; adjust only if pathological components blow up |

---

## Intermediates and checkpoint resume

### Where do intermediate files go?

Plenty of runs fail because `/tmp` fills up. Please read this part:

- **Without `--scratch`**: all intermediates (normalization outputs, k-mer counts, graph and path-search directories, `.ok` checkpoint markers) go to **`${TMPDIR:-/tmp}/ohoutrans-<hash of output path>/`**. The hash is computed from the absolute `--output` path, so **rerunning with the same `--output` always lands on the same directory**.
- **Startup disk-space check**: before starting, ohoutrans estimates disk demand as roughly **6× the total size of your input files**, with a minimum of 4 GB. If the default temp directory isn't writable or doesn't have enough free space, it prints a `WARNING` and **falls back to writing intermediates inside the `--output` directory**.
- **When you MUST pass `--scratch` explicitly**:
  - On clusters where `/tmp` is tiny, or where `/tmp` is a **tmpfs (RAM disk)** — files written to tmpfs consume physical RAM!
  - If `/tmp` is tmpfs and intermediates write tens of gigabytes into it, you can trigger an out-of-memory (OOM) kill **even if `--max_memory` is set modestly**.
  - For real production runs, point `--scratch` at a big physical disk:
    ```bash
    --scratch /data/bigdisk/ohoutrans_scratch
    ```
    Intermediates then go into `/data/bigdisk/ohoutrans_scratch/<last component of --output>/`. When you specify `--scratch` yourself, ohoutrans trusts you know your storage: **it skips the space pre-check and never falls back to another directory**.

### Resuming after a crash or kill

ohoutrans writes a `.ok` marker file into the working directory after completing each major stage.

- **How to resume**: rerun the exact same command with the **same `--output`** (and, if you used `--scratch`, the **same `--scratch`**). Stages that already have their `.ok` marker are skipped.
- **Be careful when changing parameters**: `.ok` markers only record "this stage finished" — **they do not verify that your parameters match the previous run**. So:
  - If you swap input read files, change `--seqType` or `--SS_lib_type`, or alter upstream settings and want them to actually take effect, **use a fresh `--output`** (or manually delete the old intermediate directory / its `.ok` files first).
  - Changing `--output` (even just the folder name) changes the default intermediate hash, which starts a completely fresh run.
- **Scratch is not auto-deleted after success**: graph and butterfly intermediates plus `.ok` files stay on disk (they can be sizable) so you can inspect or resume. Once you're happy with the results, you can manually delete the `ohoutrans-<hash>` directory.
- **Never run two jobs with the same `--output` at the same time**: they share the same intermediate directory and `.ok` files and will corrupt each other's work. Give concurrent samples distinct `--output` paths.

---

## FAQ and limitations

### How does `--max_memory` actually work?

Many users expect `--max_memory 32G` to act like a Linux cgroup limit that guarantees the process never exceeds 32 GB. **It does not.** It has three concrete effects:

1. **Pre-flight budget floor checks (hard checks)**: before read normalization and k-mer counting, ohoutrans estimates that memory must be at least **1.2×** the relevant input size to hold the input plus hash tables. If `--max_memory` is below that floor, it exits immediately with an error telling you what minimum value to use (e.g. `Please increase --max_memory (e.g. --max_memory 32G)`). Normalization compares against 1.2× your **total raw input file size** (compressed size for `.gz` files); k-mer counting compares against 1.2× the **uncompressed merged FASTA size**.
2. **Soft warnings later on**: in graph construction, quantification, and butterfly path search, a tight budget only triggers a `WARNING` and continues (because those stages process one component at a time, and peak memory is driven by your largest component, not total file size). Hash-table pre-allocation also uses `--max_memory` as a sizing hint.
3. **It does not prevent the OS OOM killer**: real peak memory still depends on `--CPU` (thread-local buffers), transcriptome complexity, and component sizes. On memory-constrained machines, **lower `--CPU` and leave headroom under your physical or scheduler RAM limit**. If a job is OOM-killed, check your budget and thread count, then resume.

### My job got OOM-killed. What should I do?

Work through this checklist in order:

1. **Check where scratch lives**: run `df -T /tmp` (or your scratch mount). If the filesystem type is `tmpfs`, your intermediate files are eating RAM directly. Switch to a `--scratch` on a real disk and resume.
2. **Reduce `--CPU`**: concurrent k-mer counting buffers grow with thread count. Halving threads (say 32 → 16) often cuts peak RSS substantially while only moderately increasing runtime.
3. **Keep normalization on**: default read normalization drastically cuts redundant read volume entering assembly. Only use `--no_normalize_reads` if you specifically know you need raw, unnormalized depth.
4. **Set `--max_memory` honestly**: give it your real RAM budget (for example, if your scheduler allocates 64 GB, pass `--max_memory 60G`) rather than an inflated number like `500G`.

### Why doesn't rerunning the same input produce byte-identical files?

This is normal for parallel assembly:

- During parallel contig extension, ties between equally scoring seeds can be broken in different orders from run to run. This causes slight differences in the end lengths of a small fraction of transcripts.
- The order of records in the output FASTA is not fixed either.

So don't compare two ohoutrans runs (or two versions) using `cmp` or byte-level `diff`. Compare them by **sequence sets / clustering overlap / BUSCO / downstream expression metrics**. Two runs of the same version agree very closely overall, and minor end-truncation differences won't distort downstream statistics.

### What is supported, and what isn't?

**Supported**:

- Paired-end (PE) and single-end (SE) short-read RNA-seq;
- FASTQ and FASTA inputs with transparent gzip decompression;
- Unstranded and strand-specific libraries (`FR`, `RF`, `F`, `R`);
- Multi-k iterative assembly, family splitting and de-redundancy output, checkpoint resume;
- Optional partitioned re-assembly (`--recursive`) and alternative path-search engines (see [Advanced options](#advanced-options)).

**Not supported (flags are rejected with an error or explicitly warned about)**:

- Long reads (PacBio / ONT) or hybrid long+short-read assembly (`--long_read` does not exist);
- Reference-guided / genome-guided assembly (`--genome_guided`) or DNA genome assembly;
- Internal read alignment or abundance estimation (there is no bowtie or salmon step — `--no_bowtie` and `--no_salmon` are unnecessary and rejected);
- Jaccard-clipped read clustering;
- Mixing single-end and paired-end libraries in one command (`--single` and `--left`/`--right` are mutually exclusive).

---

## Advanced options

All of these flags exist in the current version, but **the defaults are already the best-tested overall configuration**. Keep them at default unless you have a specific reason to change them.

| Option | Default | Description |
|---|---|---|
| `--path-engine classic\|rnaspades\|gtasm` | `classic` | Path-search engine inside each component. `classic` is the main engine. `rnaspades` is a rule-based path-extension engine (higher precision, more conservative recall; works with default multi-k). `gtasm` is experimental: it requires `--gt-weights <path>` (fails without it); it has only been validated on k=25 single-k graphs, so without explicit `--multi-k` it forces single-k with a warning, and with explicit `--multi-k` it warns that the combination is unvalidated. Neither `gtasm` nor `rnaspades` can be combined with `--recursive` |
| `--recursive` | Off | Partitioned re-assembly: partitions reads first, runs a mini assembly pipeline on each partition independently, and merges results. Can help on very deep datasets. Currently **does not support multi-k** — `--recursive` alone falls back to single-k with a warning (set k with `--KMER_SIZE`); combining `--recursive` with explicit `--multi-k` is an error |
| `--gap-close-spades` | Off | After graph building, tries to close tip-to-tip gaps using paired-end evidence. Only works on PE data (warns and skips for SE); ignored under `--recursive` |
| `--graph-clean-rnaspades` | Off | Runs an extra round of relative-coverage graph cleanup (removing tips, low-support branches, etc.) after graph building, in the spirit of rnaSPAdes; ignored under `--recursive` |
| `--stitch` | Off | Post-harvest stitching: scans raw reads to link contig ends covered by the same read, aiming to rejoin transcripts broken into pieces. Off by default; adds an extra raw-read scanning pass |
| `--weld-min-glue <int>` | `auto` (when omitted) | Minimum read support for joining components. Auto depends on read length: `1` when read length ≥ 150 bp, `2` for shorter reads. Passing an explicit integer overrides auto |
| `--weld-glue-factor` | `0.05` | Controls how readily cross-component welds are accepted; lower values allow looser joins |
| `--cluster-max-size` | `25` | Maximum cluster size during BubbleUp clustering |
| `--no-rtt-multi-kmer` | Off (multi-value index is on by default) | Disables the multi-value k-mer index used during read assignment (which by default preserves cross-component read bridges). Usually best left on |

Other flags — `--gtasm-bulge-dual`, `--gtasm-pair-support`, `--gtasm-frag-merge`, `--no-gtasm-visited-walk` — only apply when `--path-engine gtasm` is selected, and `--bfly-no-path-merging` and `--bfly-empty-retry` are experimental switches inside path search. All are off by default and unnecessary for standard runs.

---

## Performance reference

Wall-clock time and peak memory depend heavily on transcriptome complexity, CPU model, thread count, and disk speed (local NVMe/SSD vs network filesystems). Here are real measurements to give you a sense of scale; raw logs are in [`docs/benchmarks.md`](docs/benchmarks.md) and [`docs/opt-log.md`](docs/opt-log.md).

- **Large dataset end-to-end (real 150 bp dataset QM4, ~21.35M PE pairs, ~32-thread test tier)**:
  - In the v0.6.0 benchmark of the default multi-k chain, end-to-end wall time was **~25–28 minutes** with peak RSS around **21.1 GB** (when multi-k was first introduced, the same workload took ~34–35 minutes and ~83 GB peak RSS).
  - The current default chain also runs family splitting and raw-read voting *after* assembly; budget extra time for that post-processing step on large datasets.
- **Recall benefit of multi-k (same QM4 data)**: measuring full-length reference transcript recovery (≥95% length covered at ≥95% identity), single k=25 recovered **31.5%**, while the default multi-k chain reached **~44–45%**.
- **Effect of the default `principal.fa` (QM4, BUSCO eudicots_odb10 protein mode, `n=2326`, translated with TransDecoder)**:

  | Output set | Sequences | Complete (C) | Single-copy (S) | Duplicated (D) |
  |---|---|---|---|---|
  | Full set `ohoutrans.fasta` | 146,234 | 88.0% | 47.0% | 41.0% |
  | Default `principal.fa` (len≥500 & supp≥10) | 44,522 | 81.3% | 72.4% | 8.8% |

  De-redundancy cuts BUSCO duplication from 41% down to 8.8% and raises single-copy completeness from 47% to 72.4%, while overall completeness (C) dips from 88.0% to 81.3% — mainly because some complete ORFs happen to live only on a non-representative isoform. **That trade-off is exactly why you use `principal.fa` for gene-set statistics and BUSCO, and the full `ohoutrans.fasta` for quantification.**
- **Threads vs. speed and memory (historical single-k benchmark on 10M PE pairs, v0.4.0 — illustrative of scaling behavior)**:

  | `--CPU` | End-to-end time | Peak RSS |
  |---|---|---|
  | 8 | 11m 20s | 22.7 GB |
  | 16 | 9m 12s | 28.5 GB |
  | 32 | 8m 00s | 33.7 GB |
  | 64 | 7m 37s | 37.2 GB |

  Takeaway: going from 32 to 64 threads saves only ~23 seconds (~5%), while adding ~3.5 GB of peak RAM and ~27% more total CPU work. **8–32 threads is usually the sweet spot**; reduce threads first when RAM is tight rather than throwing more cores at the job.

---

## Release history / version log

A chronological (newest-first) record of major version changes, kept so users can see how behavior and defaults evolved. **If you're running a current build, you only need the "Current main" section and the latest tag.** Entries below older tags describe options and filenames as they were *at that time*, which may differ from today's CLI.

### Current main branch (after v0.7.0, no new tag yet — 2026-12-26)

- **Project renamed to `ohoutrans`** across the board: repository moved to `shengxinzhuan/ohoutrans`; Rust crate names and binaries renamed to `ohoutrans` and `ohoutrans-*`.
  - The main executable changed from the legacy `trinity` / `trinity-cli` names to **`ohoutrans`**.
  - Output filename suffixes changed from the legacy `*.Trinity.fasta` / `*.Trinity.principal.fa` / `*.Trinity.family_map` to **`*.ohoutrans.fasta` / `*.ohoutrans.principal.fa` / `*.ohoutrans.family_map`** (and the gene-to-transcript map is now `*.ohoutrans.fasta.gene_trans_map`). **Update any downstream scripts with hardcoded old filenames.**
- **Fixed VMA exhaustion during normalization of huge read sets (critical stability fix)**:
  - Root cause: converting FASTQ to FASTA allocated a tiny buffer per read. With ~20M reads and the mimalloc allocator (64 KB small slices mapped per slice), process VMA count climbed past Linux's default `vm.max_map_count` (65,530), causing `mmap(..., 65536, ...) = -1 ENOMEM` — failing to allocate ~4 GB of RAM even when 220+ GB of RAM was free.
  - Fix: compute exact output length first, allocate **one contiguous buffer**, and fill blocks in parallel directly into disjoint slices. Also eliminated hidden per-record and per-task allocations elsewhere in the normalization pipeline — including Rayon unindexed `collect()` chains that silently allocated Vec + LinkedList nodes per task, per-record coverage stats strings, and per-hit strings during record extraction.
  - Verified on 2M read pairs (4M reads) with all reads selected: peak VMA count stayed at **816** (limit 65,530) with ~1.79 GB peak RSS. **No root `sysctl` changes needed.** Allocation-counting regression tests now lock this in.
- **Memory layout overhaul across the whole pipeline**: FASTA sequence parsing (flat sequence arenas), the non-redundant k-mer template table, graph construction crossover/event buffers, transcript k-mer indices in regroup, compact coverage stats rows, and read-name hash sets now store data in contiguous flat buffers instead of millions of individual `Vec<u8>` / `String` heap objects, further reducing peak memory and allocator pressure.
- **Docs**: clarified that the default deliverable set is the de-redundant `principal.fa` alongside the full `ohoutrans.fasta`, and rewrote both READMEs from scratch around real user workflows.
- **One-command Conda deployment**: added root `environment.yml` (`conda-forge` + `nodefaults`, installing only `rust >=1.87`, `c-compiler`, `git`, `ca-certificates`) and `scripts/install_conda.sh` — defaults to classic `conda` with strict channel priority (avoiding solver backtracking stalls seen with mamba 2 / flexible priority on this toolchain combo), compiles all five binaries, and installs them into the environment's `bin/`. Supports `--cn-mirror` (USTC mirror downloads without touching `~/.condarc`), `--in-current-env` (build into an already-activated environment), and `--update-env` (existing environments are reused by default for fast rebuilds; this flag updates packages first). Verified across all four execution paths on real Conda environments plus a real end-to-end assembly smoke run.
- **CLI usability polish**: the main binary now supports `--help` / `-h` (full option and output summary) and `--version` / `-V`. All five release binaries (`ohoutrans` plus `ohoutrans-kmer`, `ohoutrans-inchworm`, `ohoutrans-chrysalis`, `ohoutrans-butterfly`) uniformly print `--help` / `-h` to stdout with exit code 0 and `--version` as `<binary-name> <version>` (`-V` also works for version on the four tools where `-V` is not taken; `ohoutrans-butterfly` keeps `-V` as verbosity and uses `--version` only). Fixed stale `inchworm` / `butterfly` program names in stage-tool help text; passing `--help` after a subcommand (e.g. `ohoutrans-kmer count --help`) also shows help cleanly. Also fixed a bug in `ohoutrans-chrysalis chrysalis-all` that checked for leftover arguments before reading `-multi_kmer` / `-glue_factor` / `-min_glue` / `-max_cluster_size`, causing those flags to be rejected as unknown options; they are now listed in its help text too.
- Running main `ohoutrans` with no arguments, unknown flags, or malformed option values prints a `Run 'ohoutrans --help' for usage.` hint on stderr. Invalid `--max_memory` errors now state the "positive integer + G" format, echo the offending value and a `32G` example, and also reject `0G` and byte-count overflow (removing legacy jellyfish wording from the message); the k-mer counting stage log label changed from `Jellyfish count` to `k-mer count` (internal `.ok` checkpoint filenames are unchanged, so existing resumes keep working).

### v0.7.0 (2026-10-29)

- **De-redundancy chain (regroup) promoted to default ON**: one run now delivers both the full transcript set and a per-family representative set.
  - Strict sequence-evidence family splitting distinguishes alternative splicing isoforms from paralogs.
  - Representatives are chosen by k-mer voting from original reads, suppressing long but unsupported sequence extensions.
  - Default `principal.fa` gates: representative length ≥500 bp and ≥10 read votes. `--no-regroup` turns the whole chain off; `--principal-min-len`, `--principal-min-supp`, and `--regroup-cov` tune it.
- BUSCO benchmarks on QM4 showed family splitting and representative selection cutting duplicate BUSCOs sharply, with the length/vote-gated set bringing sequence counts much closer to reference annotation scales.
- *Note: the v0.7.0 tag itself still used `.Trinity.*` output suffixes (e.g. `<out>.Trinity.fasta`); `.ohoutrans.*` arrived on main after the project rename.*

### v0.6.0 (2026-09-06)

- **Default assembly chain refinements**: multi-k `auto` with trusted contig k-mer injection became the stable default; a multi-value k-mer index in read assignment (preserving read bridges across component boundaries) turned on by default; minimum weld read support (`weld-min-glue`) became read-length aware (`1` for reads ≥150 bp, `2` for shorter).
- **Wider k-mer keys and auto top-k cap**: internal k-mer keys widened to 256 bits, allowing explicit k up to **127**. However, because `auto` top-k values above 63 lost low-expression recall in testing, `auto` caps its top k at 63 (explicit `--multi-k` lists are not subject to this cap).
- **Two memory/speed optimization passes**: shared sharded normalization count tables, narrow-key (u64/u128) counting paths avoiding full-width table materialization, fewer full-table copies, flat graph-building arenas, and staged release of large tables cut QM4 end-to-end time from ~34:57 to ~25–28 minutes and peak RSS from **83 GB to ~21.1 GB**. Also set mimalloc `PURGE_DELAY=0` in-process to prevent freed-page retention from causing OOM spikes during large hash-table growth.
- **Packed intermediate storage**: per-component small files were replaced with per-bin packed stores (`graphs.pack`, `butterfly.pack`, plus `.idx` files), eliminating ~100k tiny files on large datasets and dramatically reducing metadata overhead on NFS.

### v0.5.0 (2026-09-01)

- **Multi-k iterative assembly enabled by default** (as `--multi-k auto` at the time): earlier small-k rounds assemble linear contigs whose k-mers are injected presence-only (count=1, not disturbing coverage-based pruning) into subsequent rounds, with the final round running the complete pipeline. k-mer keys widened to u128 (supporting k ≤ 63 at that release).
- **Hotspot parallelization and zero-copy improvements**: parallel/hash-based graph construction (GraphFromFasta), faster ReadsToTranscripts query structures, and parallel zero-copy normalization counting brought QM4 (150 bp, 21.35M pairs) down from ~137 minutes to ~31 minutes, lifting full-length recall (R_full) from 31.5% (single k=25) to 43.9% with two k values (~45.3% with three).

### v0.4.0 (2026-08-27)

- **I/O and system-overhead overhaul**: packed per-component outputs (eliminating ~140k small files and sharply reducing butterfly stage time); `--scratch` introduced and defaulted to a local temp directory with a disk-space check and fallback to `--output`; hard links instead of duplicate writes for normalization convenience names; FASTQ normalization writing FASTA directly without materializing `norm.fq` and re-converting; global switch to the mimalloc allocator.
- Under the single-k default of that era, end-to-end time on Arabidopsis real data (10M PE, 8 threads) dropped from ~54 minutes in v0.0.1 to ~11.3 minutes. Benchmarks identified 16–32 threads as the sweet spot for runtime vs. memory.

### v0.3.0 (2026-08-26)

- **First major end-to-end speedup**: eliminated text k-mer dump files between counting and assembly (direct binary in-memory handoff), accelerated the ReadsToTranscripts query structure (~16×), sped up normalization (~3.6×), and streamlined component partition output. Arabidopsis real data at 8 threads dropped from ~54 minutes to ~17 minutes (-69%) with unchanged assembly metrics relative to baseline.
- Added `--recursive` partitioned re-assembly mode and companion benchmark/sweep tooling.

### v0.2.0 (2026-08-22)

- Introduced experimental POG (partial order graph) flow-decomposition and read-support-weighted path-filtering engines, where `pogflow` edged past classic on F1 on the dev1 test set of that period (15.1% vs 14.9%); a pure flow-decomposition engine was also evaluated.
- First version of `--recursive` partitioned re-assembly and parameter sweep benchmarks.
- *Note: the early `pogflow` and `flow` engines were later retired from the main line. **Current `--path-engine` accepts only `classic`, `rnaspades`, or `gtasm`** — do not copy `pogflow` from old notes.*

### v0.0.1 (2026-08-20, first release tag)

- First end-to-end working release: in-house linear contig extension (Inchworm stage), graph construction and clustering (Chrysalis stage), and path search (Butterfly stage), plus read normalization and k-mer counting — all consolidated into a single Rust binary without Perl, Java, or external k-mer counter processes.
- Single-k only at that time (default k=25, maximum k=32, u64 k-mer keys). Later releases built multi-k, memory compaction, family de-redundancy, and today's independent ohoutrans identity on top of that foundation.

---

## Developer notes

For contributors modifying ohoutrans or running cross-checks — regular users can skip this section.

### Running tests

```bash
cargo test --workspace
```

The suite includes per-crate unit tests, component-level equivalence tests, and dedicated heap-allocation regression tests (`crates/ohoutrans-kmer/tests/alloc_regression.rs` and `crates/ohoutrans-chrysalis/tests/alloc_regression.rs`, which count live allocations to guard against per-read heap allocation regressions). Run both debug and `--release` test profiles after non-trivial changes.

### Repository layout

| Crate / directory | Responsibility |
|---|---|
| `crates/ohoutrans` | Main binary entry point, CLI parsing, pipeline orchestration, `.ok` checkpoints, multi-k round scheduling, regroup output |
| `crates/ohoutrans-kmer` | k-mer counting (layered narrow keys / sharded tables), read normalization (diginorm), coverage stats, FASTQ→FASTA conversion |
| `crates/ohoutrans-inchworm` | Linear contig extension from k-mer seeds |
| `crates/ohoutrans-chrysalis` | k-mer graph construction, sequence clustering, read-to-component assignment, graph quantification and partitioning |
| `crates/ohoutrans-butterfly` | Component-level de Bruijn graph path search and transcript emission (`classic` / `rnaspades` / `gtasm` engines) |
| `crates/ohoutrans-common` | Shared utilities: 2-bit k-mer encoding, FASTA/FASTQ I/O (with gzip), hashing, timers, CLI token parser |
| `xtask` | Developer task runner (benchmark harness, wrappers for cross-checking against external reference tools) |

### Cross-validation and development docs

`xtask` provides developer-only commands (`cargo xtask xcheck-upstream`, `eval-upstream`, etc.) for comparing output against an external reference assembly toolchain. **These are strictly for development** — they require a separately installed reference source tree (pointed to by the `TRINITY_SRC` environment variable) plus tools like jellyfish and Java. None of that is needed to build or run ohoutrans itself. See [`docs/setup.md`](docs/setup.md) for the reference environment details.

Further technical records:

- [`docs/benchmarks.md`](docs/benchmarks.md): raw stage-level and thread-scaling benchmark logs
- [`docs/opt-log.md`](docs/opt-log.md): full experiment log of multi-k, memory/speed, and de-redundancy tuning
- [`docs/implementation-map.md`](docs/implementation-map.md): module-by-module implementation and behavioral difference notes
