#!/usr/bin/env bash
# ===========================================================================
# tests/test_real_tools.sh — runs the pipeline with the real tools
#
# Synthetic libraries of known composition (tests/make_test_data.py) go through
# all four assays, and the outputs are compared with that composition. Takes
# about a minute. Needs the environment of environment.yml; exits 1 if a
# required tool is absent. `C4_TEST_DIR` keeps the outputs in that directory.
# ===========================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
C4="$HERE/../bin/c4walker"
if [ -n "${C4_TEST_DIR:-}" ]; then W="$C4_TEST_DIR"; mkdir -p "$W"
else W="$(mktemp -d)"; trap 'rm -rf "$W"' EXIT; fi

PASS=0; FAIL=0
ok()  { printf '  ok   %s\n' "$1"; PASS=$((PASS+1)); }
bad() { printf '  FAIL %s\n' "$1"; FAIL=$((FAIL+1)); }
# check DESC AWK_CONDITION — e.g. check "x is 3" "$x == 3"
check() { if awk "BEGIN { exit !($2) }"; then ok "$1 [$2]"; else bad "$1 [$2]"; fi; }

for t in bwa samtools bedtools macs3 fastqc bamCoverage multiqc python3; do
  command -v "$t" >/dev/null 2>&1 || { echo "missing tool: $t"; exit 1; }
done

python3 "$HERE/make_test_data.py" "$W/data" || exit 1
bwa index -p "$W/data/ref" "$W/data/ref.fa" 2>/dev/null || exit 1

cat > "$W/config.yaml" <<EOF
project_name: real_tools_test
outdir: $W/out
threads: 2
bwa_index: $W/data/ref
genome_size: 500000
blacklist_bed: $W/data/blacklist.bed
tss_bed: $W/data/tss.bed
bigwig_norm: CPM
EOF
row() { printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$@"; }
D="$W/data"
{
  row SAMPLE_ID FASTQ1 FASTQ2 ASSAY MARK CONTROL_ID LIBTYPE
  row atac     "$D/atac_R1.fastq.gz"     "$D/atac_R2.fastq.gz"     ATAC    NA      None     PE
  row cuttag   "$D/cuttag_R1.fastq.gz"   "$D/cuttag_R2.fastq.gz"   CUTTAG  H3K4me1 None     PE
  row cutrun25 "$D/cutrun25_R1.fastq.gz" "$D/cutrun25_R2.fastq.gz" CUTRUN  H3K4me3 igg      PE
  row chip_se  "$D/chip_se_R1.fastq.gz"  ""                        CHIPSEQ CTCF    input_se SE
  row igg      "$D/igg_R1.fastq.gz"      "$D/igg_R2.fastq.gz"      CUTRUN  IgG     None     PE
  row input_se "$D/input_se_R1.fastq.gz" ""                        CHIPSEQ Input   None     SE
} > "$W/samples.tsv"

echo "== c4walker real-tools test =="
if C4_NO_COLOR=1 "$C4" run -c "$W/config.yaml" -s "$W/samples.tsv" > "$W/run.log" 2>&1; then
  ok "pipeline exits 0"
else
  bad "pipeline exits 0"; tail -30 "$W/run.log"; exit 1
fi

O="$W/out"
# metric SAMPLE COLUMN — value from summary.tsv
metric() {
  awk -F'\t' -v s="$1" -v c="$2" 'NR==1 { for (i=1;i<=NF;i++) if ($i==c) k=i; next } $1==s { print $k }' "$O/summary/summary.tsv"
}
# hits SAMPLE EXT — how many of the 18 planted windows a peak overlaps
hits() { bedtools intersect -u -a "$D/peaks.bed" -b "$O/peaks/$1/$1_peaks.$2" | wc -l | tr -d ' '; }

# ATAC: 6000+6000 unique fragments + 900 copies + 1500 chrM + 300 blacklisted
check "ATAC: every read is counted"             "$(metric atac reads_total) == 29400"
check "ATAC: chrM share is reported"            "$(metric atac mito_pct) > 10.0 && $(metric atac mito_pct) < 10.4"
F="$(metric atac reads_filtered)"
check "ATAC: chrM and blacklisted pairs removed, others kept" "$F == 25800"
N="$(metric atac reads_final)"
check "ATAC: planted copies removed as duplicates" "$N == 24000"
check "ATAC: NRF matches the planted copies"    "$(metric atac nrf) > 0.920 && $(metric atac nrf) < 0.940"
check "ATAC: peaks in the 18 planted windows"   "$(hits atac narrowPeak) == 18"
check "ATAC: TSS enrichment at planted TSSs"    "$(metric atac tss_enrichment) > 3"
B="$O/align/atac/atac.filtered.nodup.bam"
check "ATAC: no chrM read left"                 "$(samtools view -c "$B" chrM) == 0"
check "ATAC: no unpaired or improper read left" "$(samtools view -c -f 2 -F 3852 "$B") == $N"
check "ATAC: read 1 count equals read 2 count"  "$(samtools view -c -f 64 "$B") == $(samtools view -c -f 128 "$B")"
check "ATAC: fragment histogram holds every pair" "2 * $(awk -F'\t' '$1=="IS" { n+=$3 } END { print n+0 }' "$O/qc/atac/atac.stats.txt") == $N"

check "CUT&Tag: H3K4me1 gives broad peaks in all windows" "$(hits cuttag broadPeak) == 18"

# 25-bp reads: bwa mem reports none of them with its default threshold
check "CUT&RUN 25 bp: reads align"              "$(metric cutrun25 mapped_pct) > 98"
check "CUT&RUN 25 bp: peaks in all windows"     "$(hits cutrun25 narrowPeak) == 18"
check "CUT&RUN: MACS used the IgG listed later" "$(grep -c 'ChIP-seq file = .*cutrun25' "$O/peaks/cutrun25/cutrun25_peaks.xls") == 1 && $(grep -c 'control file = .*igg' "$O/peaks/cutrun25/cutrun25_peaks.xls") == 1"

check "ChIP SE: peaks in all windows"           "$(hits chip_se narrowPeak) == 18"
ENDS="$(python3 -c "import json; print(json.load(open('$D/truth.json'))['chip_se']['five_prime_ends'])")"
check "ChIP SE: one read left per 5' end"       "$(metric chip_se reads_final) == $ENDS"
check "input without a MACS model completes"    "$(metric input_se peaks) >= 0"
check "FRiP: enriched above control"            "$(metric chip_se frip) > 3 * $(metric input_se frip)"

for s in atac cuttag cutrun25 chip_se igg input_se; do
  [ -s "$O/bigwig/$s/$s.CPM.bw" ] || bad "bigWig for $s"
  [ ! -e "$O/align/$s/$s.predup.bam" ] || bad "intermediate left for $s"
done
[ -s "$O/multiqc/multiqc_report.html" ] && [ -d "$O/multiqc/multiqc_report_data" ] || bad "MultiQC report"
grep -q '"id": "cutrun25"' "$O/summary/dashboard.html" || bad "dashboard holds the samples"

if C4_NO_COLOR=1 "$C4" run --resume -c "$W/config.yaml" -s "$W/samples.tsv" > "$W/resume.log" 2>&1; then
  check "--resume realigns nothing" "$(grep -c '^\[RUN\] bwa' "$W/resume.log") == 0"
else
  bad "--resume run"
fi

printf '== %d passed, %d failed ==\n' "$PASS" "$FAIL"
[ "$FAIL" -eq 0 ]
