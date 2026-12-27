# Container images

Both images bundle **c4walker** plus the full toolchain (bwa, samtools,
bedtools, MACS3, FastQC, Picard, preseq, deepTools, phantompeakqualtools,
MultiQC), so a single container runs the entire **FASTQ → peaks/QC** workflow
for ChIP-seq, CUT&RUN, CUT&Tag and ATAC-seq.

## Docker

```bash
# Build (from the repository root)
docker build -t ultimac4walker:1.1.0 .

# Run on your data (mount the working dir at /data)
docker run --rm -v "$PWD":/data ultimac4walker:1.1.0 \
    run -c /data/config.container.yaml -s /data/samples.tsv

# Dry-run (prints commands; no tools invoked)
docker run --rm -v "$PWD":/data ultimac4walker:1.1.0 \
    run -c /data/config.container.yaml -s /data/samples.tsv --dry-run
```

Published image (built when engine files change on `main`): `ghcr.io/ebareke/ultimac4walker:1.1.0`.

## Apptainer / Singularity (HPC)

```bash
# Option A — from the published image
apptainer build c4walker.sif containers/c4walker.def

# Option B — from a locally-built Docker image, no registry needed
docker build -t ultimac4walker:1.1.0 .
apptainer build c4walker.sif docker-daemon://ultimac4walker:1.1.0

# Run
apptainer run -B "$PWD":/data c4walker.sif \
    run -c /data/config.container.yaml -s /data/samples.tsv
```

## Image contents

| Tool | Purpose |
|------|---------|
| c4walker | Workflow driver |
| bwa | Short-read alignment |
| samtools | BAM sort/index/filter/markdup |
| bedtools | Blacklist subtraction, cut sites, FRiP and TSS intersects |
| MACS3 | Peak calling |
| FastQC | Read-level QC |
| Picard | Duplication metrics |
| preseq | Library complexity |
| deepTools | bigWig coverage, fragment size |
| phantompeakqualtools | NSC / RSC cross-correlation |
| MultiQC | Aggregate report |

`environment.yml` sets lower bounds, not exact versions. To list the versions in an
image: `docker run --rm --entrypoint micromamba IMAGE list -n base`.

The driver is plain Bash; you can also run it outside the container with the
matching tools installed (see `environment.yml`).
