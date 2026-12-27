# shellcheck shell=bash
# ---------------------------------------------------------------------------
# lib/peaks.sh — assay-aware MACS peak calling + FRiP scoring
#
# What MACS is given depends on the assay and the library type:
#
#   paired-end, fragments (-f BAMPE)  CHIPSEQ, CUTRUN, CUTTAG
#       The sequenced fragment itself is piled up. MACS ignores --shift and
#       --extsize in this mode, so none is passed.
#   paired-end, cut sites (-f BED)    ATAC
#       Both mates' 5' ends (Tn5 insertion sites) are used as independent tags
#       with --nomodel --shift -100 --extsize 200. BAMPE would instead pile up
#       whole fragments, including nucleosome-spanning ones.
#   single-end (-f BAM)
#       CUTTAG and ATAC: the Tn5 shift/extend options. CHIPSEQ and CUTRUN: the
#       MACS shift model, with a fixed extension if no model can be built.
#
# `atac_peak_input` / `cuttag_peak_input` (cutsites|fragments) change the
# paired-end choice. ATAC never uses a control.
# ---------------------------------------------------------------------------

# c4_macs_bin -> resolve the MACS binary. Prefers MACS3 (maintained,
# MACS2-compatible CLI); honours an explicit `macs3:`/`macs2:` config override.
c4_macs_bin() {
  local m
  m="$(cfg MACS3 "$(cfg MACS2 "")")"
  if [ -n "$m" ]; then printf '%s' "$m"; return 0; fi
  if have_tool macs3; then printf 'macs3'
  elif have_tool macs2; then printf 'macs2'
  else printf 'macs3'; fi
}

# c4_is_broad MARK — true for histone marks that form broad domains
c4_is_broad() {
  case "$(printf '%s' "$1" | tr '[:lower:]' '[:upper:]')" in
    *H3K27ME3*|*H3K9ME[123]*|*H3K36ME[23]*|*H3K79ME[23]*|*H3K4ME1*|*H4K20ME*) return 0 ;;
  esac
  return 1
}

# c4_peak_input ASSAY LIBTYPE -> single | fragments | cutsites
c4_peak_input() {
  local v=fragments
  if [ "$2" = "SE" ]; then printf 'single'; return 0; fi
  case "$1" in
    ATAC)   v="$(cfg ATAC_PEAK_INPUT cutsites)" ;;
    CUTTAG) v="$(cfg CUTTAG_PEAK_INPUT fragments)" ;;
  esac
  case "$v" in
    fragments|cutsites) printf '%s' "$v" ;;
    *) die "atac_peak_input/cuttag_peak_input must be cutsites or fragments (got '$v')" ;;
  esac
}

# c4_macs2_opts ASSAY MARK LIBTYPE  -> echoes the MACS option string
c4_macs2_opts() {
  local assay="$1" mark="$2" libtype="$3"

  local input format extra=""
  input="$(c4_peak_input "$assay" "$libtype")"
  case "$input" in
    fragments) format=BAMPE ;;
    cutsites)  format=BED ;;
    *)         format=BAM ;;
  esac

  if [ "$input" != "fragments" ]; then
    case "$assay" in
      CUTTAG) extra="$(cfg_set SHIFT_EXTEND_CUTTAG "--nomodel --shift -75 --extsize 150")" ;;
      ATAC)   extra="$(cfg_set SHIFT_EXTEND_ATAC   "--nomodel --shift -100 --extsize 200")" ;;
      CUTRUN) extra="$(cfg SHIFT_EXTEND_CUTRUN "")" ;;
    esac
    # Without a fixed extension MACS builds a shift model and exits with an
    # error when it cannot (controls, small libraries).
    [ -n "$extra" ] || extra="--fix-bimodal --extsize $(cfg SE_EXTSIZE 200)"
  fi

  # Duplicates were already handled by the filtering step, as configured.
  local common
  common="-f $format -g $(cfg GENOME_SIZE hs) --keep-dup all"
  [ "$(cfg MACS_BDG 1)" = "1" ] && common="$common --bdg"

  if c4_is_broad "$mark"; then
    printf -- '%s --broad --broad-cutoff %s %s' "$common" "$(cfg MACS2_BROAD_QVAL 0.1)" "$extra"
  else
    printf -- '%s -q %s %s' "$common" "$(cfg MACS2_QVAL 0.01)" "$extra"
  fi
}

# c4_has_control CONTROL_ID — false for the "no control" spellings
c4_has_control() {
  case "$1" in ''|None|none|NONE|NA|-) return 1 ;; esac
  return 0
}

# c4_control_bam CONTROL_ID OUTDIR -> path of the control BAM. CONTROL_ID is a
# SAMPLE_ID of the sheet or the path of an already filtered BAM (*.bam).
c4_control_bam() {
  case "$1" in
    *.bam) printf '%s' "$1" ;;
    *)     c4_final_bam "$1" "$2/align/$1" ;;
  esac
}

# c4_cutsites BAM OUT — one BED record per read of a paired-end BAM. MACS reads
# the 5' end of each record, i.e. the Tn5 insertion site.
c4_cutsites() {
  run_cmd "$(cfg BEDTOOLS bedtools) bamtobed -i '$1' | gzip -1 > '$2'"
}

# c4_callpeak SAMPLE_ID FINAL_BAM ASSAY MARK CONTROL_ID LIBTYPE OUTDIR PEAKS_DIR
c4_callpeak() {
  local sample_id="$1" final_bam="$2" assay="$3" mark="$4"
  local control_id="$5" libtype="$6" outdir="$7" peaks_dir="$8"

  local macs opts control="" control_arg="" treat="$final_bam" tmp=""
  macs="$(c4_macs_bin)"
  opts="$(c4_macs2_opts "$assay" "$mark" "$libtype")"

  if [ "$assay" != "ATAC" ] && c4_has_control "$control_id"; then
    control="$(c4_control_bam "$control_id" "$outdir")"
    if [ "${DRYRUN:-0}" -ne 1 ] && [ ! -f "$control" ]; then
      die "control BAM for $sample_id not found: $control (process '$control_id' first)"
    fi
  fi

  if [ "$(c4_peak_input "$assay" "$libtype")" = "cutsites" ]; then
    treat="$peaks_dir/${sample_id}.cutsites.bed.gz"; tmp="'$treat'"
    c4_cutsites "$final_bam" "$treat"
    if [ -n "$control" ]; then
      c4_cutsites "$control" "$peaks_dir/${sample_id}.control_cutsites.bed.gz"
      control="$peaks_dir/${sample_id}.control_cutsites.bed.gz"; tmp="$tmp '$control'"
    fi
  fi
  [ -n "$control" ] && control_arg="-c '$control'"

  # Peaks from an earlier run with another mark or setting must not survive.
  run_cmd "rm -f '$peaks_dir/${sample_id}_peaks.narrowPeak' '$peaks_dir/${sample_id}_peaks.broadPeak'"
  run_cmd "$macs callpeak -t '$treat' $control_arg -n '$sample_id' \
    $opts --outdir '$peaks_dir'"
  if [ -n "$tmp" ]; then run_cmd "rm -f $tmp"; fi
}

# c4_peak_file SAMPLE_ID PEAKS_DIR MARK -> path of the peak file MACS writes
c4_peak_file() {
  if c4_is_broad "$3"; then printf '%s' "$2/$1_peaks.broadPeak"
  else printf '%s' "$2/$1_peaks.narrowPeak"; fi
}

# c4_frip SAMPLE_ID FINAL_BAM PEAKS_DIR QC_DIR MARK
# FRiP = reads overlapping a peak by >= 1 bp / reads in the final BAM.
c4_frip() {
  local sample_id="$1" final_bam="$2" peaks_dir="$3" qc_dir="$4" mark="$5"
  local samtools bedtools peaks
  samtools="$(cfg SAMTOOLS samtools)"
  bedtools="$(cfg BEDTOOLS bedtools)"
  peaks="$(c4_peak_file "$sample_id" "$peaks_dir" "$mark")"

  if [ "${DRYRUN:-0}" -eq 1 ]; then
    run_cmd "compute FRiP for $sample_id -> $qc_dir/${sample_id}.frip.txt"
    return 0
  fi
  [ -f "$peaks" ] || die "MACS wrote no peak file for $sample_id: $peaks"

  local total in_peaks frip
  total="$($samtools view -c "$final_bam")" || die "cannot count reads in $final_bam"
  in_peaks="$($bedtools intersect -u -ubam -abam "$final_bam" -b "$peaks" | $samtools view -c -)" \
    || die "cannot count reads in peaks for $sample_id"
  [ "$total" -gt 0 ] || die "no reads left after filtering for $sample_id"
  frip="$(awk -v a="$in_peaks" -v b="$total" 'BEGIN{printf "%.6f", a/b}')"
  {
    printf 'sample\ttotal_reads\treads_in_peaks\tFRiP\n'
    printf '%s\t%s\t%s\t%s\n' "$sample_id" "$total" "$in_peaks" "$frip"
  } > "$qc_dir/${sample_id}.frip.txt"
  log_ok "FRiP($sample_id) = $frip"
}
