# shellcheck shell=bash
# ---------------------------------------------------------------------------
# lib/signal.sh — coverage tracks (deepTools bamCoverage)
# ---------------------------------------------------------------------------

# c4_effective_genome_size -> number for deepTools RPGC. MACS shortcuts are
# mapped to the deepTools values for GRCh38, GRCm38, WBcel235 and dm6.
c4_effective_genome_size() {
  local g; g="$(cfg GENOME_SIZE hs)"
  case "$g" in
    hs) printf '2913022398' ;;
    mm) printf '2652783500' ;;
    ce) printf '100286401' ;;
    dm) printf '142573017' ;;
    *)  awk -v g="$g" 'BEGIN{printf "%.0f", g}' ;;
  esac
}

# c4_bigwig SAMPLE_ID FINAL_BAM ASSAY BW_DIR LIBTYPE
# Paired-end tracks show fragment coverage. Single-end CUT&Tag/ATAC reads are
# extended to `bigwig_extend`; single-end ChIP-seq/CUT&RUN reads are extended
# only if that key is set.
c4_bigwig() {
  local sample_id="$1" final_bam="$2" assay="$3" bw_dir="$4" libtype="$5"
  local bamcov threads norm extra="" ext
  bamcov="$(cfg BAMCOVERAGE bamCoverage)"
  threads="$(cfg THREADS 4)"
  norm="$(cfg BIGWIG_NORM RPKM)"

  if [ "${DRYRUN:-0}" -ne 1 ] && ! have_tool "$bamcov"; then
    log_info "bamCoverage not found; skipping bigWig for $sample_id"
    return 0
  fi

  if [ "$libtype" = "PE" ]; then
    extra="--extendReads"
  else
    ext="$(cfg BIGWIG_EXTEND)"
    case "$assay" in ATAC|CUTTAG) ext="${ext:-150}" ;; esac
    [ -n "$ext" ] && extra="--extendReads $ext"
  fi
  [ "$norm" = "RPGC" ] && extra="$extra --effectiveGenomeSize $(c4_effective_genome_size)"

  local bw="$bw_dir/${sample_id}.${norm}.bw"
  run_cmd "$bamcov -b '$final_bam' -o '$bw' --normalizeUsing $norm \
    --binSize $(cfg BIGWIG_BINSIZE 25) -p $threads $extra"
}
