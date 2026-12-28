# shellcheck shell=bash
# ---------------------------------------------------------------------------
# lib/qc.sh — quality-control modules
#
# FastQC, samtools statistics before and after filtering, library complexity
# (NRF/PBC, Picard, preseq — all on the BAM that still holds duplicates),
# fragment sizes, TSS enrichment, cross-correlation, and the final reports.
# Optional tools that are absent are logged and skipped; optional steps that
# fail are recorded by run_opt.
# ---------------------------------------------------------------------------

# c4_fastqc FASTQ1 FASTQ2 LIBTYPE QC_DIR
c4_fastqc() {
  local fastq1="$1" fastq2="$2" libtype="$3" qc_dir="$4"
  local fastqc threads files="'$1'"
  fastqc="$(cfg FASTQC fastqc)"
  threads="$(cfg THREADS 4)"
  [ "$libtype" = "PE" ] && files="'$fastq1' '$fastq2'"
  # --outdir, not -o: FastQC 0.13 dropped the short form.
  run_cmd "$fastqc -t $threads --outdir '$qc_dir' $files"
}

# c4_raw_qc SAMPLE_ID SORTED_BAM QC_DIR — statistics of the unfiltered alignment
c4_raw_qc() {
  local sample_id="$1" bam="$2" qc_dir="$3" samtools threads
  samtools="$(cfg SAMTOOLS samtools)"
  threads="$(cfg THREADS 4)"
  run_cmd "$samtools flagstat -@ $threads '$bam' > '$qc_dir/${sample_id}.raw.flagstat.txt'"
  run_cmd "$samtools idxstats '$bam' > '$qc_dir/${sample_id}.raw.idxstats.txt'"
}

# c4_align_qc SAMPLE_ID FINAL_BAM QC_DIR  (samtools stats + idxstats)
c4_align_qc() {
  local sample_id="$1" final_bam="$2" qc_dir="$3"
  local samtools threads
  samtools="$(cfg SAMTOOLS samtools)"
  threads="$(cfg THREADS 4)"
  run_cmd "$samtools idxstats '$final_bam' > '$qc_dir/${sample_id}.idxstats.txt'"
  run_cmd "$samtools flagstat -@ $threads '$final_bam' > '$qc_dir/${sample_id}.flagstat.txt'"
  # -m 1: without it the insert-size histogram omits the longest 1% of pairs.
  run_cmd "$samtools stats -m 1 -@ $threads '$final_bam' >'$qc_dir/${sample_id}.stats.txt'"
}

# c4_complexity SAMPLE_ID PREDUP_BAM LIBTYPE QC_DIR
#   NRF  = distinct locations / total fragments
#   PBC1 = locations seen once / distinct locations
#   PBC2 = locations seen once / locations seen twice
# A location is the leftmost position plus template length (PE), or the position
# plus strand and CIGAR (SE), of each fragment of the filtered, pre-dedup BAM.
c4_complexity() {
  local sample_id="$1" bam="$2" libtype="$3" qc_dir="$4" samtools key
  samtools="$(cfg SAMTOOLS samtools)"
  # shellcheck disable=SC2016  # awk program text, expanded by awk
  if [ "$libtype" = "PE" ]; then key='$9 <= 0 { next } { k = $9 }'
  else key='{ k = (int($2 / 16) % 2) ":" $6 }'; fi
  run_cmd "$samtools view '$bam' | awk -v OFS='\t' -v id='$sample_id' '
    function flush(  i) { for (i in n) { tot += n[i]; d++; if (n[i]==1) one++; if (n[i]==2) two++ } split(\"\", n) }
    $key
    \$3 != c || \$4 != p { flush(); c = \$3; p = \$4 }
    { n[k]++ }
    END { flush(); print \"sample\", \"total\", \"distinct\", \"one\", \"two\", \"NRF\", \"PBC1\", \"PBC2\"
          print id, tot+0, d+0, one+0, two+0, (tot ? sprintf(\"%.6f\", d/tot) : \"NA\"),
                (d ? sprintf(\"%.6f\", one/d) : \"NA\"), (two ? sprintf(\"%.6f\", one/two) : \"NA\") }
    ' > '$qc_dir/${sample_id}.complexity.tsv'"

  local picard; picard="$(cfg PICARD picard)"
  if [ "${DRYRUN:-0}" -eq 1 ] || have_tool "${picard%% *}"; then
    run_opt "picard:$sample_id" "$picard $(cfg PICARD_JAVA_OPTS -Xmx4g) MarkDuplicates I='$bam' O=/dev/null \
      M='$qc_dir/${sample_id}.picard_dup_metrics.txt' ASSUME_SORTED=true VALIDATION_STRINGENCY=SILENT QUIET=true"
  else
    log_info "picard not found; skipping Picard duplication metrics for $sample_id"
  fi

  if [ "${DRYRUN:-0}" -eq 1 ] || have_tool preseq; then
    # preseq needs duplicates and coordinate order; it can fail on small or
    # saturated libraries, for which no extrapolation exists.
    local pe=""; [ "$libtype" = "PE" ] && pe="-P"
    run_opt "preseq:$sample_id" "preseq lc_extrap -B $pe -o '$qc_dir/${sample_id}.preseq_lc_extrap.txt' '$bam'"
  else
    log_info "preseq not found; skipping library-complexity extrapolation for $sample_id"
  fi
}

# c4_fragment_size SAMPLE_ID FINAL_BAM LIBTYPE QC_DIR (PE only; deepTools)
c4_fragment_size() {
  local sample_id="$1" final_bam="$2" libtype="$3" qc_dir="$4"
  [ "$libtype" = "PE" ] || return 0
  if [ "${DRYRUN:-0}" -ne 1 ] && ! have_tool bamPEFragmentSize; then
    log_info "bamPEFragmentSize not found; skipping fragment-size QC for $sample_id"
    return 0
  fi
  local threads; threads="$(cfg THREADS 4)"
  run_opt "fragment_size:$sample_id" "bamPEFragmentSize -b '$final_bam' \
    --histogram '$qc_dir/${sample_id}.fragsize.png' \
    -T '${sample_id} fragment size' --samplesLabel '$sample_id' \
    -p $threads --outRawFragmentLengths '$qc_dir/${sample_id}.fragsize.tsv' \
    > '$qc_dir/${sample_id}.fragsize.summary.txt'"
}

# c4_tss SAMPLE_ID FINAL_BAM QC_DIR — profile of read 5' ends around TSSs.
# Needs `tss_bed` (BED6; the TSS is the start of + and the end of - records).
# Counts in 10-bp bins over +/-2 kb, divided by the mean of the outer 100 bp on
# each side. TSS enrichment = highest normalised bin.
c4_tss() {
  local sample_id="$1" final_bam="$2" qc_dir="$3" tss samtools bedtools
  tss="$(cfg TSS_BED)"
  if [ -z "$tss" ]; then
    log_info "tss_bed not configured; skipping TSS enrichment for $sample_id"
    return 0
  fi
  [ "${DRYRUN:-0}" -eq 1 ] || [ -f "$tss" ] || die "tss_bed not found: $tss"
  samtools="$(cfg SAMTOOLS samtools)"
  bedtools="$(cfg BEDTOOLS bedtools)"
  local win="$qc_dir/${sample_id}.tss_windows.bed"
  run_cmd "awk -v OFS='\t' '{ t = (\$6 == \"-\") ? \$3 - 1 : \$2; if (t >= 2000) print \$1, t - 2000, t + 2000, t, 0, \$6 }' '$tss' \
    | sort -k1,1 -k2,2n -u > '$win'"
  run_cmd "$samtools view -u -L '$win' '$final_bam' | $bedtools bamtobed -i stdin \
    | awk -v OFS='\t' '{ p = (\$6 == \"-\") ? \$3 - 1 : \$2; print \$1, p, p + 1 }' \
    | $bedtools intersect -a stdin -b '$win' -wa -wb \
    | awk -v OFS='\t' '{ d = (\$9 == \"-\") ? \$7 - \$2 : \$2 - \$7; b = int((d + 2000) / 10); if (b >= 0 && b < 400) n[b]++ }
        END { for (i = 0; i < 10; i++) f += n[i] + n[399 - i]
              f /= 20; print \"distance\", \"count\", \"normalised\"
              for (i = 0; i < 400; i++) print i * 10 - 1995, n[i] + 0, (f ? sprintf(\"%.4f\", n[i] / f) : \"NA\") }' \
    > '$qc_dir/${sample_id}.tss_profile.tsv'"
  run_cmd "rm -f '$win'"
}

# c4_phantompeak SAMPLE_ID FINAL_BAM LIBTYPE QC_DIR ASSAY
# NSC/RSC strand cross-correlation, ChIP-seq only. Uses one read per fragment
# (read 1 of pairs) and at most `phantompeak_reads` reads.
c4_phantompeak() {
  local sample_id="$1" final_bam="$2" libtype="$3" qc_dir="$4" assay="$5"
  local rscript run_spp threads samtools
  [ "$assay" = "CHIPSEQ" ] || return 0
  rscript="$(cfg RSCRIPT Rscript)"
  run_spp="$(cfg PHANTOMPEAK_RSCRIPT "${PHANTOMPEAK_RSCRIPT:-}")"
  threads="$(cfg THREADS 4)"
  samtools="$(cfg SAMTOOLS samtools)"
  [ -n "$run_spp" ] || { log_info "phantompeak_rscript not configured; skipping cross-correlation for $sample_id"; return 0; }
  if [ "${DRYRUN:-0}" -ne 1 ] && ! have_tool "$rscript"; then
    log_info "Rscript not found; skipping cross-correlation for $sample_id"
    return 0
  fi

  local out="$qc_dir/${sample_id}.spp.txt" pdf="$qc_dir/${sample_id}.spp.pdf"
  local sub="$qc_dir/${sample_id}.spp_input.bam" max total=0 r1="" frac=""
  max="$(cfg PHANTOMPEAK_READS 15000000)"
  [ "$libtype" = "PE" ] && r1="-f 64"
  if [ "${DRYRUN:-0}" -ne 1 ]; then
    # shellcheck disable=SC2086  # r1 is an option pair
    total="$($samtools view -c $r1 "$final_bam")" || die "cannot count reads in $final_bam"
  fi
  [ "$total" -gt "$max" ] && frac="-s $(awk -v m="$max" -v t="$total" 'BEGIN{printf "%.6f", 11 + m/t}')"
  run_cmd "$samtools view -b -@ $threads $r1 $frac -o '$sub' '$final_bam'"
  # run_spp.R appends to an existing table.
  run_cmd "rm -f '$out'"
  run_opt "phantompeak:$sample_id" "$rscript '$run_spp' -c='$sub' -p=$threads -savp='$pdf' -out='$out' -rf"
  run_cmd "rm -f '$sub'"
}

# c4_reports OUTDIR SAMPLES — MultiQC, then the summary table and dashboard
c4_reports() {
  local outdir="$1" samples="$2" multiqc python
  multiqc="$(cfg MULTIQC multiqc)"
  if [ "${DRYRUN:-0}" -eq 1 ] || have_tool "$multiqc"; then
    run_cmd "$multiqc '$outdir' -o '$outdir/multiqc' -n multiqc_report -f"
  else
    log_info "multiqc not found; skipping aggregate report"
  fi
  python="$(cfg PYTHON python3)"
  if [ "${DRYRUN:-0}" -eq 1 ] || have_tool "$python"; then
    run_cmd "$python '$LIBDIR/c4report.py' --outdir '$outdir' --samples '$samples' \
      --mito '$(cfg_set MITO_CHR chrM)' --title '$(cfg PROJECT_NAME c4walker)' --version '$C4_VERSION'"
  else
    log_info "python3 not found; skipping summary table and dashboard"
  fi
}
