# shellcheck shell=bash
# ---------------------------------------------------------------------------
# lib/align.sh — read alignment (BWA-MEM) + coordinate sort + index
# ---------------------------------------------------------------------------

# c4_read_length FASTQ -> longest read among the first 1000 (empty if unreadable)
c4_read_length() {
  [ -r "$1" ] || return 0
  # awk stops early, so gzip/cat may receive SIGPIPE: pipefail is off here only.
  ( set +o pipefail
    case "$1" in *.gz) gzip -dc "$1" ;; *) cat "$1" ;; esac 2>/dev/null \
      | awk 'NR%4==2 { if (length($0)>m) m=length($0) } NR>=4000 { exit } END { if (m) print m }' )
}

# c4_bwa_opts FASTQ1 -> extra bwa mem options.
# bwa mem reports only alignments scoring >= 30 (-T), so reads shorter than 30 bp
# are never reported and reads slightly longer lose any alignment with a mismatch.
# For reads under 50 bp the threshold becomes 60% of the read length (minimum 15)
# and the seed length 15. `bwa_opts` in the config replaces this rule.
c4_bwa_opts() {
  local opts len t
  opts="$(cfg BWA_OPTS)"
  if [ -n "$opts" ]; then printf '%s' "$opts"; return 0; fi
  len="$(c4_read_length "$1")"
  if [ -n "$len" ] && [ "$len" -lt 50 ]; then
    t=$((len * 3 / 5)); [ "$t" -ge 15 ] || t=15
    printf -- '-k 15 -T %s' "$t"
  fi
}

# c4_align SAMPLE_ID FASTQ1 FASTQ2 LIBTYPE OUT_BAM
# Aligns with bwa mem, attaches a read group, sorts and indexes.
c4_align() {
  local sample_id="$1" fastq1="$2" fastq2="$3" libtype="$4" out_bam="$5"

  local bwa samtools threads index rg opts reads
  bwa="$(cfg BWA bwa)"
  samtools="$(cfg SAMTOOLS samtools)"
  threads="$(cfg THREADS 4)"
  index="$(cfg BWA_INDEX)"

  [ -n "$index" ] || die "bwa_index not set in config; cannot align $sample_id"

  rg="@RG\tID:${sample_id}\tSM:${sample_id}\tPL:ILLUMINA\tLB:${sample_id}"
  opts="$(c4_bwa_opts "$fastq1")"
  reads="'$fastq1'"
  [ "$libtype" = "PE" ] && reads="$reads '$fastq2'"

  run_cmd "$bwa mem -M -t $threads $opts -R '$rg' '$index' $reads \
    | $samtools sort -@ $threads -T '$out_bam.tmp' -O BAM -o '$out_bam.part' -"
  run_cmd "mv '$out_bam.part' '$out_bam'"
  run_cmd "$samtools index -@ $threads '$out_bam'"
}
