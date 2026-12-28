# Changelog

All notable changes to ultimaC4walker are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project adheres
to [Semantic Versioning](https://semver.org/).

## [Unreleased]

Version string 1.1.0. Results differ from 1.0.0: reprocess samples rather than
mixing outputs of the two versions.

### Fixed

- **Controls**: a control listed after its treatment in the sample sheet was
  dropped with a warning and peaks were called without it. Controls are now
  processed first, and an unknown or missing control is an error.
- **Failure handling**: a failing command during filtering did not stop the run.
- **Paired-end filtering**: MAPQ and blacklist filters worked on single reads, so
  orphans, improper pairs and secondary alignments reached the final BAM. Pairs
  are now kept or removed as a whole.
- **ATAC-seq, paired-end**: `--shift/--extsize` had no effect, because MACS ignores
  them with `-f BAMPE`. Peaks are now called on the 5' ends of both mates
  (`-f BED`). `atac_peak_input: fragments` restores the 1.0.0 behaviour.
- **CUT&Tag, paired-end**: still called on fragments, as 1.0.0 effectively did; the
  ignored shift options are no longer passed. `cuttag_peak_input: cutsites` uses
  them.
- **Duplicates**: MACS removed duplicates again, even with `remove_duplicates: 0`;
  `--keep-dup all` is now passed.
- **Library complexity**: preseq now reads the BAM that still contains duplicates,
  in coordinate order. It previously failed and the error was hidden.
- **Reads shorter than 50 bp**: `bwa mem` options are adapted; reads shorter than
  30 bp were never aligned.
- **Single-end ChIP-seq/CUT&RUN**: the run no longer aborts when MACS cannot build
  its shift model.
- **SLURM/PBS**: job scripts lacked the `run` subcommand, so every job failed. Jobs
  now run locally on the node, wait for their control, and a report job follows.
- **Nextflow**: controls can be given (`control` column) and are used; single-end
  samples are recognised; the MultiQC data directory name is right; outputs are
  published directly under `outdir/`; the `conda` profile is set up.
- FastQC 0.13 (`--outdir`), empty `mito_chr`, `bigwig_norm: RPGC`, empty cells in
  the sample sheet, `run_spp.R` on a second run, `--run-single` with an unknown ID.
- The bundled example runs for real with `macs3`; it only looked for `macs2`.

### Changed

- H3K4me1, H3K9me1/2, H3K36me2 and H3K79me2/3 are now called with `--broad`, and
  marks are matched in any letter case.
- Paired-end bigWigs show fragment coverage for every assay.
- Cross-correlation runs on ChIP-seq samples only, on read 1 of pairs.
- The sample sheet is checked more strictly (see USAGE.md), and config values with
  shell metacharacters are rejected.
- Intermediate BAMs are removed (`keep_intermediates: 1` keeps the filtered BAM
  from before duplicate removal).

### Added

- `--resume`, `--local` and the `report` subcommand.
- Unfiltered-BAM statistics, NRF/PBC1/PBC2, TSS enrichment (`tss_bed`).
- `summary/summary.tsv`, `summary_long.tsv` and a self-contained dashboard.
- Config keys `bwa_opts`, `tss_bed`, `keep_intermediates`, `macs_bdg`,
  `atac_peak_input`, `cuttag_peak_input`, `se_extsize`, `picard_java_opts`,
  `phantompeak_reads`; `CONTROL_ID` may be the path of a filtered BAM.
- Nextflow `standalone` profile and `--engine_config`.
- Tests with the real tools on synthetic data of known composition, for the engine
  and for Nextflow, run in CI.

## [1.0.0] — 2026-06-16

First public release — a ground-up refactor of the `cccTeqy` prototype into a
modular, testable, multi-runtime workflow.

### Added

- **Four-assay engine** (`bin/c4walker`): ChIP-seq, CUT&RUN, CUT&Tag and
  **ATAC-seq** (new), single- or paired-end, each with the correct MACS2
  strategy — input/IgG controls, Tn5 shift for CUT&Tag (`--shift -75 --extsize
  150`) and ATAC (`--shift -100 --extsize 200`, never a control), and automatic
  `--broad` mode for repressive marks (H3K27me3/H3K9me3/H3K36me3/H4K20me).
- **Modular library** (`lib/`): `align`, `filter`, `peaks`, `signal`, `qc`,
  `hpc` and shared `common` helpers — replacing the single monolithic script.
- **Full pipeline**: FastQC → BWA-MEM → coordinate sort/index → chromosome /
  mitochondrial / MAPQ / ENCODE-blacklist filtering → `samtools markdup`
  deduplication → MACS2 peaks → FRiP → deepTools bigWig → fragment-size,
  preseq library-complexity and phantompeakqualtools (NSC/RSC) QC → MultiQC.
- **Three run modes, one code path**: standalone Bash, Docker / Apptainer
  images bundling the whole toolchain, and a Nextflow pipeline that wraps the
  same engine — so all three execute byte-identical commands.
- **HPC support**: `local`, `slurm` and `pbs` run modes; HPC modes emit one
  job script per sample and submit with `sbatch` / `qsub`.
- **Tool-free `--dry-run`**: prints every command without executing, enabling a
  pure-Bash test suite (`tests/test_c4walker.sh`, 19 assertions) that verifies
  the orchestration on a bare runner.
- **Safe config layer**: flat YAML loaded via `printf -v` (no `eval`), with
  per-key defaults and CLI override; `check` subcommand validates config +
  sample sheet up front.
- **Reproducible deployment**: single-image `Dockerfile` (engine + bioconda
  toolchain), Apptainer definition, `environment.yml`, and a `Makefile`.
- **Runnable example**: a synthetic genome with enriched CUT&Tag and ATAC reads
  (`example/`), auto-falling back to dry-run when tools are absent.
- **CI**: shellcheck + dry-run suite + Nextflow `-stub`; container and Apptainer
  build/publish workflows (Docker Hub + GHCR).
- **Documentation**: README, USAGE, ROADMAP, CONTRIBUTING, SECURITY and a
  published docs site.

### Changed (from `cccTeqy`)

- Monolithic `run.sh` → modular `bin/c4walker` + `lib/*.sh`.
- Duplicate handling moved to a correct name-sort → fixmate → coord-sort →
  `markdup` chain.
- Bash-3.2 portability throughout (indirect expansion instead of associative
  arrays), so the tool runs unchanged on stock macOS bash.

### Heritage

ultimaC4walker began as the `cccTeqy` ChIP-seq/CUT&RUN/CUT&Tag prototype and was
consolidated, hardened, extended with ATAC-seq, made testable, and packaged for
three runtimes for this release.
