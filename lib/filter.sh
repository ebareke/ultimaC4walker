# shellcheck shell=bash
# ---------------------------------------------------------------------------
# lib/filter.sh — post-alignment filtering
#
# Contig selection (whitelist, mitochondrion) + SAM flags + MAPQ -> ENCODE
# blacklist -> mate repair -> duplicate marking/removal (samtools markdup).
#
# Paired-end data are filtered as pairs: when one mate fails a filter, fixmate
# clears the proper-pair flag of the other and the second flag filter drops it.
# ---------------------------------------------------------------------------

# c4_final_bam SAMPLE_ID ALIGN_DIR -> path of the BAM used downstream
c4_final_bam() {
  if [ "$(cfg REMOVE_DUPLICATES 1)" = "1" ]; then
    printf '%s' "$2/$1.filtered.nodup.bam"
  else
    printf '%s' "$2/$1.filtered.bam"
  fi
}

# c4_predup_bam SAMPLE_ID ALIGN_DIR -> filtered BAM before duplicate handling.
# Intermediate: needed by the library-complexity steps, then deleted.
c4_predup_bam() { printf '%s' "$2/$1.predup.bam"; }

# c4_filter SAMPLE_ID IN_BAM ALIGN_DIR QC_DIR LIBTYPE
c4_filter() {
  local sample_id="$1" in_bam="$2" align_dir="$3" qc_dir="$4" libtype="$5"

  local samtools bedtools threads
  samtools="$(cfg SAMTOOLS samtools)"
  bedtools="$(cfg BEDTOOLS bedtools)"
  threads="$(cfg THREADS 4)"

  local chroms_keep mito_chr blacklist min_mapq
  chroms_keep="$(cfg CHROMS_KEEP_LIST)"
  mito_chr="$(cfg_set MITO_CHR chrM)"
  blacklist="$(cfg BLACKLIST_BED)"
  min_mapq="$(cfg MIN_MAPQ 30)"

  if [ "${DRYRUN:-0}" -ne 1 ]; then
    [ -z "$chroms_keep" ] || [ -f "$chroms_keep" ] || die "chroms_keep_list not found: $chroms_keep"
    [ -z "$blacklist" ]   || [ -f "$blacklist" ]   || die "blacklist_bed not found: $blacklist"
  fi

  # Contigs to keep, as a BED file.
  local keep_bed="$align_dir/${sample_id}.keep.bed" keep_list="${chroms_keep:-/dev/null}"
  run_cmd "$samtools idxstats '$in_bam' | awk -v OFS='\t' -v mito='$mito_chr' -v list='$keep_list' \
    'BEGIN { while ((getline l < list) > 0) { sub(/[ \t\r].*/, \"\", l); if (l != \"\") { w[l]=1; n++ } } } \
     \$1 != \"*\" && \$1 != mito && (!n || (\$1 in w)) { print \$1, 0, \$2 }' > '$keep_bed'"
  [ "${DRYRUN:-0}" -eq 1 ] || [ -s "$keep_bed" ] \
    || die "no contig left for $sample_id: check chroms_keep_list and mito_chr against the reference names"

  # Drop unmapped, secondary, QC-fail and supplementary alignments; for pairs
  # also a missing mate and anything not properly paired.
  local flags="-F 2820" repair
  [ "$libtype" = "PE" ] && flags="-F 2828 -f 2"

  local bl=""
  [ -n "$blacklist" ] && bl="| $bedtools intersect -v -ubam -abam stdin -b '$blacklist'"

  local predup; predup="$(c4_predup_bam "$sample_id" "$align_dir")"
  if [ "$libtype" = "PE" ]; then
    repair="| $samtools sort -n -@ $threads -u -T '$predup.tmpn' - \
      | $samtools fixmate -m -u - - \
      | $samtools view -u $flags -"
  else
    repair=""
  fi
  run_cmd "$samtools view -u -@ $threads $flags -q $min_mapq -L '$keep_bed' '$in_bam' $bl $repair \
    | $samtools sort -@ $threads -T '$predup.tmpc' -O BAM -o '$predup' -"
  run_cmd "$samtools index -@ $threads '$predup'"
  run_cmd "$samtools flagstat -@ $threads '$predup' > '$qc_dir/${sample_id}.predup.flagstat.txt'"

  # Duplicates: removed, or only flagged when remove_duplicates is 0.
  local final remove=""
  final="$(c4_final_bam "$sample_id" "$align_dir")"
  [ "$(cfg REMOVE_DUPLICATES 1)" = "1" ] && remove="-r"
  run_cmd "$samtools markdup $remove -s -f '$qc_dir/${sample_id}.markdup.txt' -@ $threads \
    -T '$final.tmpd' '$predup' '$final.part'"
  run_cmd "mv '$final.part' '$final'"
  run_cmd "$samtools index -@ $threads '$final'"
  run_cmd "rm -f '$keep_bed'"
}

# c4_filter_cleanup SAMPLE_ID ALIGN_DIR — drop the pre-dedup intermediate
c4_filter_cleanup() {
  [ "$(cfg KEEP_INTERMEDIATES 0)" = "1" ] && return 0
  local predup; predup="$(c4_predup_bam "$1" "$2")"
  run_cmd "rm -f '$predup' '$predup.bai'"
}
