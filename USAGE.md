# `ultimaC4walker` — Usage Guide

Complete reference for the v1.1.0 `c4walker` engine and the three run modes.
For an overview, see [`README.md`](README.md).

---

## Contents

1. [Subcommands](#subcommands)
2. [`run` — the full pipeline](#run--the-full-pipeline)
3. [Sample sheet schema](#sample-sheet-schema)
4. [Configuration reference](#configuration-reference)
5. [Per-assay behaviour](#per-assay-behaviour)
6. [Run modes (local / SLURM / PBS)](#run-modes-local--slurm--pbs)
7. [Output directory layout](#output-directory-layout)
8. [Running via Docker](#running-via-docker)
9. [Running via Apptainer](#running-via-apptainer)
10. [Running via Nextflow](#running-via-nextflow)
11. [Environment variables](#environment-variables)
12. [Recipes](#recipes)
13. [Exit behaviour](#exit-behaviour)

---

## Subcommands

| Subcommand | Purpose |
|------------|---------|
| `run`      | End-to-end pipeline: align → filter → peaks → QC → reports |
| `report`   | Rebuild MultiQC, the summary table and the dashboard from existing results |
| `check`    | Validate a config + sample sheet without running anything |
| `version`  | Print the version |
| `help`     | Show usage |

```text
c4walker run    -c CONFIG -s SAMPLES [--run-single ID] [--resume] [--dry-run]
c4walker report -c CONFIG -s SAMPLES
c4walker check -c CONFIG -s SAMPLES
c4walker version
```

---

## `run` — the full pipeline

| Flag | Description |
|------|-------------|
| `-c, --config FILE`  | YAML config (see [config/config.yaml](config/config.yaml)) — **required** |
| `-s, --samples FILE` | Tab-delimited sample sheet — **required** |
| `--run-single ID`    | Process only one `SAMPLE_ID` (used internally by HPC job scripts) |
| `--resume`           | Skip the steps already completed with the same version, sheet row and config (`threads` may change) |
| `--local`            | Run in this shell whatever `run_mode` says (used by the HPC job scripts) |
| `--dry-run`          | Print every command instead of executing it (no tools required) |
| `-h, --help`         | Show help |

Controls are processed first, whatever the order of the sheet. Per sample, `run`
performs:

1. **FastQC** on each FASTQ.
2. **BWA-MEM** alignment (read group attached) → coordinate-sorted, indexed BAM.
   If the reads are shorter than 50 bp, `-k 15` and `-T` = 60% of the read
   length (minimum 15) are used: with the default `-T 30`, `bwa mem` never
   reports reads shorter than 30 bp. `bwa_opts` replaces this rule. Adapters are
   not trimmed; `bwa mem` soft-clips them.
3. **Filtering**: optional chromosome whitelist, mitochondrial removal, removal
   of unmapped / secondary / supplementary / QC-fail records, MAPQ threshold,
   ENCODE-blacklist subtraction. Paired-end data are filtered as pairs: only
   properly paired reads whose mate also passed are kept.
4. **Library complexity**, on the filtered BAM before duplicate removal:
   NRF / PBC1 / PBC2, Picard duplication metrics, **preseq** extrapolation.
5. **Duplicates**: `samtools markdup` (removed, or only marked with
   `remove_duplicates: 0`), then `idxstats`, `flagstat`, `stats`.
6. **MACS3** peak calling (assay-aware, see below; MACS2-compatible — set
   `macs2:` in the config to force MACS2) + **FRiP**.
7. **bigWig** coverage track (deepTools `bamCoverage`).
8. **Fragment size** (paired-end, deepTools), **TSS enrichment** (if `tss_bed` is
   set), **phantompeakqualtools** cross-correlation (NSC/RSC; ChIP-seq only, read 1
   of pairs, at most `phantompeak_reads` reads).

After all samples: a **MultiQC** report, `summary/summary.tsv`,
`summary/summary_long.tsv` (each value with its source file) and
`summary/dashboard.html`. Tab-separated files placed in `summary/tables/` are
added to the dashboard by `c4walker report` (`# title:` and `# note:` lines set
the heading and text).

Optional tools (Picard, preseq, deepTools, phantompeak, MultiQC, python3) are
logged and skipped if absent. If an optional QC step fails, the run continues with
a warning and an entry in `logs/optional_failures.tsv`. The five required tools are
`bwa`, `samtools`, `bedtools`, `macs3` (or `macs2`), `fastqc` (checks are skipped
under `--dry-run`).

---

## Sample sheet schema

Tab-delimited, header required:

```tsv
SAMPLE_ID	FASTQ1	FASTQ2	ASSAY	MARK	CONTROL_ID	LIBTYPE
```

| Column | Values / meaning |
|--------|------------------|
| `SAMPLE_ID`  | Unique sample name (used for all output paths); letters, digits, `.`, `_`, `-` |
| `FASTQ1`     | Path to R1 FASTQ (gzip OK) |
| `FASTQ2`     | Path to R2 FASTQ, or `-` for single-end |
| `ASSAY`      | `CHIPSEQ` \| `CUTRUN` \| `CUTTAG` \| `ATAC` (case-insensitive) |
| `MARK`       | Antibody / target, e.g. `H3K27me3`, `CTCF`, `IgG`, `NA` |
| `CONTROL_ID` | `SAMPLE_ID` of the input/IgG control, the path of an already filtered `.bam`, or `None` |
| `LIBTYPE`    | `PE` \| `SE` (case-insensitive) |

`check` reports all problems at once: invalid ASSAY or LIBTYPE, duplicate IDs, a
FASTQ2 that does not match LIBTYPE, an unknown CONTROL_ID, a control with another
LIBTYPE or with a control of its own, and shell metacharacters (quotes, `$`, `;`,
`&`, `<`, `>`, pipes, backslashes). `run` also stops if an input file does not exist.

---

## Configuration reference

Flat `key: value` YAML — nested maps and lists are intentionally unsupported.
CLI flags override config. Full annotated example:
[config/config.yaml](config/config.yaml).

| Key | Default | Meaning |
|-----|---------|---------|
| `project_name` | `c4walker` | Label used in HPC job names |
| `outdir` | `./c4walker_out` | Output root |
| `run_mode` | `local` | `local` \| `slurm` \| `pbs` |
| `threads` | `4` | Threads per step |
| `bwa_index` | — | BWA index prefix (**required to align**) |
| `genome_size` | `hs` | MACS2 `-g` (`hs`/`mm`/`ce`/`dm` or a number) |
| `mito_chr` | `chrM` | Mitochondrial contig to drop (empty = keep) |
| `bwa_opts` | — | Extra `bwa mem` options; replaces the short-read rule |
| `tss_bed` | — | BED6 of transcription start sites (enables TSS enrichment) |
| `chroms_keep_list` | — | File of chromosomes to keep (one per line) |
| `blacklist_bed` | — | ENCODE blacklist BED to subtract |
| `min_mapq` | `30` | Minimum mapping quality |
| `remove_duplicates` | `1` | `1` remove, `0` keep (marked) |
| `keep_intermediates` | `0` | `1` keeps the filtered BAM from before duplicate removal |
| `macs2_qval` | `0.01` | Narrow-peak q-value |
| `macs2_broad_qval` | `0.1` | Broad-mark cutoff |
| `macs_bdg` | `1` | `0` omits the MACS bedGraph files |
| `atac_peak_input` | `cutsites` | Paired-end ATAC: `cutsites` or `fragments` |
| `cuttag_peak_input` | `fragments` | Paired-end CUT&Tag: `fragments` or `cutsites` |
| `se_extsize` | `200` | Extension for single-end ChIP-seq/CUT&RUN when MACS cannot build a model |
| `shift_extend_cuttag` | `--nomodel --shift -75 --extsize 150` | CUT&Tag Tn5 params (single-end or `cutsites`) |
| `shift_extend_atac` | `--nomodel --shift -100 --extsize 200` | ATAC Tn5 params (single-end or `cutsites`) |
| `shift_extend_cutrun` | `""` | Extra CUT&RUN MACS params (single-end) |
| `bigwig_norm` | `RPKM` | deepTools normalization |
| `bigwig_binsize` | `25` | bigWig bin size |
| `bigwig_extend` | `150` for ATAC/CUT&Tag | Read extension for single-end tracks; paired-end tracks show fragments |
| `picard_java_opts` | `-Xmx4g` | Java options for Picard |
| `phantompeak_reads` | `15000000` | Maximum number of reads given to `run_spp.R` |
| `macs3` / `macs2` | `macs3` | MACS binary (MACS3 preferred; set `macs2:` to force MACS2) |
| `bwa`/`samtools`/`bedtools`/`fastqc`/`bamcoverage`/`multiqc`/`picard`/`rscript` | bare name | Tool paths/overrides |
| `phantompeak_rscript` | `""` | Path to `run_spp.R` (enables NSC/RSC) |
| `slurm_partition`/`slurm_time`/`slurm_mem` | `general`/`24:00:00`/`32G` | SLURM defaults |
| `pbs_queue`/`pbs_time`/`pbs_mem` | `batch`/`24:00:00`/`32gb` | PBS defaults |

---

## Per-assay behaviour

| Assay | Control | Paired-end MACS input | Single-end MACS input |
|-------|---------|-----------------------|-----------------------|
| `CHIPSEQ` | input (if set) | fragments (`-f BAMPE`) | `-f BAM`, MACS model, else `--extsize 200` |
| `CUTRUN`  | IgG (if set)   | fragments (`-f BAMPE`) | `-f BAM`, MACS model, else `--extsize 200` |
| `CUTTAG`  | IgG (if set)   | fragments (`-f BAMPE`) | `-f BAM --nomodel --shift -75 --extsize 150` |
| `ATAC`    | **never**      | 5' ends of both mates (`-f BED --nomodel --shift -100 --extsize 200`) | `-f BAM --nomodel --shift -100 --extsize 200` |

MACS ignores `--shift` and `--extsize` in BAMPE mode, so they are only passed
where they act. All calls use `--keep-dup all`, because duplicates were already
handled by the filtering step.

Marks matched as **broad** (→ `--broad`, any letter case): `H3K27me3`,
`H3K9me1/2/3`, `H3K36me2/3`, `H3K79me2/3`, `H3K4me1`, `H4K20me*`.

### QC definitions

| Value | Definition |
|-------|------------|
| FRiP | reads of the final BAM overlapping a peak by ≥ 1 bp / reads of the final BAM |
| NRF | distinct fragment locations / fragments, before duplicate removal |
| PBC1, PBC2 | locations seen once / distinct locations; locations seen once / seen twice |
| TSS enrichment | highest 10-bp bin of the read 5'-end profile within ±2 kb of the TSSs / mean of the outer 100 bp on each side |

A location is leftmost position + template length (paired-end) or position +
strand + CIGAR (single-end). Other tools define TSS enrichment differently;
compare values only within this pipeline.

---

## Run modes (local / SLURM / PBS)

* **local** — processes every sample in the current shell, then writes the reports.
* **slurm** — writes `outdir/jobs/slurm/<sample>.slurm.sh` per sample and
  `sbatch`-submits each; each job re-invokes `c4walker run --local --run-single`.
  A sample with a control waits for the control's job (`afterok`), and a last job
  runs `c4walker report` once all samples have succeeded.
* **pbs** — same with `outdir/jobs/pbs/<sample>.pbs.sh` and `qsub`.

Job submission is tested with stub `sbatch`/`qsub` programs, not on a cluster.

Set the mode in config (`run_mode:`). Combine with `--dry-run` to preview the
exact `sbatch`/`qsub` commands and inspect the generated job scripts.

---

## Output directory layout

```
outdir/
├── align/<sample>/    *.sorted.bam, intermediate + *.filtered[.nodup].bam(.bai)
├── peaks/<sample>/    <sample>_peaks.narrowPeak|broadPeak, *.xls, *.bdg, summits
├── bigwig/<sample>/   <sample>.<norm>.bw
├── qc/<sample>/       *_fastqc.*, raw.*/predup.*/final idxstats, flagstat, stats,
│                      markdup, complexity, picard metrics, preseq, frip,
│                      fragsize, tss_profile, spp (NSC/RSC)
├── logs/              HPC stdout/stderr, optional_failures.tsv
├── jobs/{slurm,pbs}/  generated job scripts (HPC modes)
├── multiqc/           multiqc_report.html
└── summary/           summary.tsv, summary_long.tsv, dashboard.html
```

---

## Running via Docker

```bash
docker build -t ultimac4walker:1.1.0 .
docker run --rm -v "$PWD":/data ultimac4walker:1.1.0 \
    run -c /data/config/config.container.yaml -s /data/config/samples.tsv
```

The image bundles every tool; only your data and genome resources need mounting.

---

## Running via Apptainer

```bash
apptainer build c4walker.sif docker-daemon://ultimac4walker:1.1.0
apptainer run -B "$PWD":/data c4walker.sif \
    run -c /data/config/config.container.yaml -s /data/config/samples.tsv
```

See [containers/README.md](containers/README.md).

---

## Running via Nextflow

```bash
nextflow run nextflow/main.nf \
    --samplesheet samples.csv --fasta genome.fa \
    --blacklist hg38-blacklist.bed --genome_size hs \
    --outdir results -profile docker
```

The Nextflow sample sheet is CSV
(`sample,assay,mark,fastq_1,fastq_2`, optional `control`). See
[nextflow/README.md](nextflow/README.md).

---

## Environment variables

| Variable | Effect |
|----------|--------|
| `C4_LIBDIR` | Override the `lib/` location (set in the container) |
| `C4_NO_COLOR` | Disable coloured log output |
| `PHANTOMPEAK_RSCRIPT` | Path to `run_spp.R` when `phantompeak_rscript` is not set (set in the container) |
| `C4WALKER_BIN` | Path to the `c4walker` binary used by `example/run_example.sh` |

---

## Recipes

### CUT&Tag H3K27me3 (broad, Tn5)

```tsv
SAMPLE_ID	FASTQ1	FASTQ2	ASSAY	MARK	CONTROL_ID	LIBTYPE
k27_r1	k27_R1.fq.gz	k27_R2.fq.gz	CUTTAG	H3K27me3	None	PE
```

```bash
c4walker run -c config/config.yaml -s samples.tsv
```

### ChIP-seq TF with input control (single-end)

```tsv
ctcf	ctcf_R1.fq.gz	-	CHIPSEQ	CTCF	input	SE
input	input_R1.fq.gz	-	CHIPSEQ	Input	None	SE
```

### ATAC-seq (paired-end, no control)

```tsv
atac_r1	atac_R1.fq.gz	atac_R2.fq.gz	ATAC	NA	None	PE
```

### Preview an HPC submission

```bash
# set run_mode: slurm in the config
c4walker run -c config/config.yaml -s samples.tsv --dry-run
```

### Continue after an interruption

```bash
c4walker run -c config/config.yaml -s samples.tsv --resume
```

### Re-run one failed sample

```bash
c4walker run -c config/config.yaml -s samples.tsv --run-single atac_r1
```

---

## Exit behaviour

`c4walker` runs under `set -euo pipefail`: any tool failure aborts the run with
a non-zero exit and a `[FAIL]` message. Validation problems (bad ASSAY/LIBTYPE,
missing files, missing controls, unknown run mode) fail fast before any work begins. Optional-tool
absences are warnings, not errors.
