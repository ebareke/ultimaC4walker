#!/usr/bin/env bash
# ===========================================================================
# tests/test_nextflow.sh — runs the Nextflow route with the real tools
#
# Uses the synthetic libraries of tests/make_test_data.py and `-profile standalone`
# (tools on PATH, no container). Checks what a -stub run cannot: controls reach
# MACS, single-end samples stay single-end, the last step finds its outputs.
# `C4_TEST_DIR` keeps the outputs in that directory.
# ===========================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ -n "${C4_TEST_DIR:-}" ]; then W="$C4_TEST_DIR"; mkdir -p "$W"
else W="$(mktemp -d)"; trap 'rm -rf "$W"' EXIT; fi

FAIL=0
check() { if eval "$2"; then echo "  ok   $1"; else echo "  FAIL $1"; FAIL=$((FAIL+1)); fi; }

for t in nextflow bwa samtools bedtools macs3 fastqc multiqc python3; do
  command -v "$t" >/dev/null 2>&1 || { echo "missing tool: $t"; exit 1; }
done

D="$W/data"
python3 "$HERE/make_test_data.py" "$D" || exit 1
{
  echo "sample,assay,mark,fastq_1,fastq_2,control"
  echo "cutrun25,cutrun,H3K4me3,$D/cutrun25_R1.fastq.gz,$D/cutrun25_R2.fastq.gz,igg"
  echo "chip_se,chipseq,CTCF,$D/chip_se_R1.fastq.gz,,input_se"
  echo "atac,atac,NA,$D/atac_R1.fastq.gz,$D/atac_R2.fastq.gz,"
  echo "igg,cutrun,IgG,$D/igg_R1.fastq.gz,$D/igg_R2.fastq.gz,"
  echo "input_se,chipseq,Input,$D/input_se_R1.fastq.gz,,"
} > "$W/samples.csv"
printf 'macs2_qval: 0.02\nbigwig_norm: CPM\n' > "$W/engine.yaml"
cat > "$W/small.config" <<EOF
process.resourceLimits = [ cpus: 2, memory: '6.GB', time: '1.h' ]
EOF

echo "== c4walker Nextflow test =="
cd "$W" || exit 1
nextflow -c small.config run "$HERE/../nextflow/main.nf" -profile standalone -ansi-log false \
  --samplesheet samples.csv --fasta "$D/ref.fa" --blacklist "$D/blacklist.bed" \
  --genome_size 500000 --engine_config engine.yaml --outdir "$W/results" > "$W/nf.log" 2>&1
rc=$?
check "pipeline exits 0" "[ $rc -eq 0 ]"
[ "$rc" -eq 0 ] || { tail -40 "$W/nf.log"; exit 1; }

R="$W/results"
check "CUT&RUN peaks used the IgG"        "grep -q 'control file = .*igg' '$R/peaks/cutrun25/cutrun25_peaks.xls'"
check "ChIP-seq peaks used the input"     "grep -q 'control file = .*input_se' '$R/peaks/chip_se/chip_se_peaks.xls'"
check "ATAC peaks used no control"        "! grep -q 'control file = .*bam' '$R/peaks/atac/atac_peaks.xls'"
check "single-end sample is single-end"   "[ \"\$(samtools view -c -f 1 '$R/align/chip_se/chip_se.filtered.nodup.bam')\" = 0 ]"
check "--engine_config reaches the engine" "grep -q -- '-q 0.02' '$R/peaks/atac/atac_peaks.xls' && [ -s '$R/bigwig/atac/atac.CPM.bw' ]"
for s in cutrun25 chip_se atac; do
  check "$s: peaks in all planted windows" \
    "[ \"\$(bedtools intersect -u -a '$D/peaks.bed' -b '$R/peaks/$s/${s}_peaks.narrowPeak' | wc -l | tr -d ' ')\" = 18 ]"
done
check "MultiQC report published"          "[ -s '$R/multiqc/multiqc_report.html' ]"

echo "== $FAIL failed =="
[ "$FAIL" -eq 0 ]
