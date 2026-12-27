#!/usr/bin/env bash
# ===========================================================================
# tests/test_c4walker.sh — tool-free test suite for ultimaC4walker
#
# Exercises the full orchestration (config + sample-sheet parsing, per-assay
# MACS flag selection, SE/PE routing, control resolution, HPC job emission,
# validation failures) WITHOUT any bioinformatics tools installed, by asserting
# on `--dry-run` output; failure handling, resume and job submission are checked
# with stub programs. Pure bash; runs on bash 3.2+.
# tests/test_real_tools.sh runs the real tools on synthetic data.
#
# Assertions take the haystack as an ARGUMENT (not stdin) so all tallying stays
# in the parent shell — a piped subshell would silently swallow failures.
# ===========================================================================
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
C4="$ROOT/bin/c4walker"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

PASS=0; FAIL=0
ok()  { printf '  \033[32mok\033[0m   %s\n' "$1"; PASS=$((PASS+1)); }
bad() { printf '  \033[31mFAIL\033[0m %s\n' "$1"; FAIL=$((FAIL+1)); }

# assert_contains DESC NEEDLE HAYSTACK
assert_contains() {
  case "$3" in *"$2"*) ok "$1" ;; *) bad "$1"; printf '       expected: %s\n' "$2" ;; esac
}
# assert_absent DESC NEEDLE HAYSTACK
assert_absent() {
  case "$3" in *"$2"*) bad "$1"; printf '       unexpected: %s\n' "$2" ;; *) ok "$1" ;; esac
}
lines() { grep "$@" || true; }   # grep that never trips set -e via pipefail

# ---- fixtures -------------------------------------------------------------
CFG="$TMP/config.yaml"
cat > "$CFG" <<EOF
project_name: TestRun
outdir: $TMP/out
run_mode: local
threads: 4
bwa_index: /ref/idx
genome_size: mm
mito_chr: chrM
min_mapq: 20
remove_duplicates: 1
macs2_qval: 0.01
EOF

SAMPLES="$TMP/samples.tsv"
{
  printf 'SAMPLE_ID\tFASTQ1\tFASTQ2\tASSAY\tMARK\tCONTROL_ID\tLIBTYPE\n'
  printf 'k27\t/d/k27_R1.fq.gz\t/d/k27_R2.fq.gz\tCUTTAG\tH3K27me3\tNone\tPE\n'
  printf 'k4\t/d/k4_R1.fq.gz\t/d/k4_R2.fq.gz\tCUTRUN\tH3K4me3\tigg\tPE\n'
  printf 'igg\t/d/igg_R1.fq.gz\t/d/igg_R2.fq.gz\tCUTRUN\tIgG\tNone\tPE\n'
  printf 'tf\t/d/tf_R1.fq.gz\t-\tCHIPSEQ\tCTCF\tinp\tSE\n'
  printf 'inp\t/d/inp_R1.fq.gz\t-\tCHIPSEQ\tInput\tNone\tSE\n'
  printf 'atac\t/d/atac_R1.fq.gz\t/d/atac_R2.fq.gz\tATAC\tNA\tNone\tPE\n'
} > "$SAMPLES"

DRY="$("$C4" run -c "$CFG" -s "$SAMPLES" --dry-run 2>&1)"; rm -rf "$TMP/out"
MACS="$(printf '%s\n' "$DRY" | lines 'callpeak')"

echo "== c4walker dry-run test suite =="

# 1. CLI basics
assert_contains "version prints" "v1.1.0" "$("$C4" version)"
assert_contains "check passes" "sample sheet OK (6 sample(s))" "$("$C4" check -c "$CFG" -s "$SAMPLES" 2>&1)"

# 2. CUT&Tag: broad mark, paired-end fragments. MACS ignores --shift/--extsize
#    with BAMPE, so they must not be passed (1.0.0 passed them, without effect).
K27="$(printf '%s\n' "$MACS" | lines " -n 'k27'")"
assert_contains "CUTTAG H3K27me3 -> --broad"        "--broad"                    "$K27"
assert_absent   "CUTTAG paired-end -> no --shift"   "--shift"                    "$K27"
assert_contains "CUTTAG paired-end -> BAMPE"        "-f BAMPE"                   "$K27"

# 3. CUT&RUN: narrow with IgG control
K4="$(printf '%s\n' "$MACS" | lines " -n 'k4'")"
assert_contains "CUTRUN k4 -> narrow -q"            "-q 0.01"                        "$K4"
assert_contains "CUTRUN k4 -> uses IgG control"     "-c '$TMP/out/align/igg/igg.filtered" "$K4"

# 4. ChIP-seq: single-end format + input control
assert_absent   "ChIP SE -> single FASTQ only"      "tf_R2"  "$(printf '%s\n' "$DRY" | lines 'bwa mem' | lines 'tf_R1')"
TF="$(printf '%s\n' "$MACS" | lines " -n 'tf'")"
assert_contains "ChIP SE -> -f BAM (not BAMPE)"     "-f BAM " "$TF"
assert_contains "ChIP -> uses input control"        "-c '$TMP/out/align/inp/inp.filtered" "$TF"

# 5. ATAC: Tn5 shift, narrow, NEVER a control
ATAC="$(printf '%s\n' "$MACS" | lines " -n 'atac'")"
assert_contains "ATAC -> shift -100/200"            "--shift -100 --extsize 200" "$ATAC"
assert_contains "ATAC paired-end -> cut sites as BED" "-f BED "                  "$ATAC"
assert_absent   "ATAC -> no -c control"             "-c '"                        "$ATAC"
assert_contains "ATAC bigWig -> extendReads"        "--extendReads" "$(printf '%s\n' "$DRY" | lines 'bamCoverage' | lines 'atac')"

# 6. config values propagate
assert_contains "config genome_size propagates"     "-g mm"  "$ATAC"
assert_contains "config min_mapq propagates"        "-q 20"  "$(printf '%s\n' "$DRY" | lines -- '-q 20')"

# 7. HPC: SLURM emits per-sample job scripts that re-invoke the tool
SLURM_CFG="$TMP/slurm.yaml"; sed 's/run_mode: local/run_mode: slurm/' "$CFG" > "$SLURM_CFG"
SLURM_OUT="$("$C4" run -c "$SLURM_CFG" -s "$SAMPLES" --dry-run 2>&1)"
assert_contains "SLURM mode emits sbatch" "sbatch --parsable $TMP/out/jobs/slurm/k27.slurm.sh" "$SLURM_OUT"
if [ -f "$TMP/out/jobs/slurm/k27.slurm.sh" ]; then
  assert_contains "SLURM job re-invokes c4walker" 'run-single "k27"' "$(cat "$TMP/out/jobs/slurm/k27.slurm.sh")"
else
  bad "SLURM job re-invokes c4walker"
fi
rm -rf "$TMP/out"

# 8. validation: a bad ASSAY must fail
BAD="$TMP/bad.tsv"
{
  printf 'SAMPLE_ID\tFASTQ1\tFASTQ2\tASSAY\tMARK\tCONTROL_ID\tLIBTYPE\n'
  printf 'x\t/d/x.fq.gz\t-\tWHATEVER\tH3\tNone\tSE\n'
} > "$BAD"
if "$C4" run -c "$CFG" -s "$BAD" --dry-run >/dev/null 2>&1; then bad "invalid ASSAY rejected"; else ok "invalid ASSAY rejected"; fi
rm -rf "$TMP/out"

# 9. --run-single processes exactly one sample
SINGLE="$("$C4" run -c "$CFG" -s "$SAMPLES" --run-single atac --dry-run 2>&1)"; rm -rf "$TMP/out"
assert_contains "--run-single runs one sample" "1" "$(printf '%s\n' "$SINGLE" | grep -c 'sample completed' | tr -d ' ')"

# ---------------------------------------------------------------------------
# Regression tests for defects found in 1.0.0
# ---------------------------------------------------------------------------

# sheet FILE ROW... — write a sample sheet; "|" separates cells
sheet() {
  local out="$1" row; shift
  printf 'SAMPLE_ID\tFASTQ1\tFASTQ2\tASSAY\tMARK\tCONTROL_ID\tLIBTYPE\n' > "$out"
  for row in "$@"; do printf '%s\n' "$row" | tr '|' '\t' >> "$out"; done
}
# dry SHEET [CONFIG] — dry-run output
dry() { "$C4" run -c "${2:-$CFG}" -s "$1" --dry-run 2>&1; }
# with_cfg FILE LINE... — the base config plus extra lines
with_cfg() {
  local out="$1"; shift
  { cat "$CFG"; printf '%s\n' "$@"; } > "$out"
}
# rejects DESC MESSAGE ROW... — the sheet must fail with MESSAGE
rejects() {
  local desc="$1" msg="$2" out rc=0; shift 2
  sheet "$TMP/r.tsv" "$@"
  out="$(dry "$TMP/r.tsv")" || rc=$?
  if [ "$rc" -eq 0 ]; then bad "$desc (accepted)"; else assert_contains "$desc" "$msg" "$out"; fi
}

# 10. single-end Tn5 assays keep the documented shift; SE ChIP has a fallback
#     extension for when MACS cannot build its model
sheet "$TMP/se.tsv" "ct|/d/ct.fq.gz|-|CUTTAG|H3K4me3|None|SE" "ch|/d/ch.fq.gz|-|CHIPSEQ|CTCF|None|SE"
SE="$(dry "$TMP/se.tsv" | lines callpeak)"
assert_contains "CUTTAG single-end -> shift -75/150" "--shift -75 --extsize 150" "$(printf '%s\n' "$SE" | lines "'ct'")"
assert_contains "ChIP SE -> --fix-bimodal fallback" "--fix-bimodal --extsize 200" "$(printf '%s\n' "$SE" | lines "'ch'")"
assert_contains "MACS does not remove duplicates again" "--keep-dup all" "$SE"

# 11. peak input can be switched
with_cfg "$TMP/pi.yaml" "atac_peak_input: fragments" "cuttag_peak_input: cutsites"
PI="$(dry "$SAMPLES" "$TMP/pi.yaml" | lines callpeak)"
assert_contains "atac_peak_input: fragments -> BAMPE" "-f BAMPE" "$(printf '%s\n' "$PI" | lines " -n 'atac'")"
assert_contains "cuttag_peak_input: cutsites -> BED"  "-f BED "  "$(printf '%s\n' "$PI" | lines " -n 'k27'")"

# 12. broad marks: case-insensitive, extended list
sheet "$TMP/b.tsv" "a|/d/a.fq|-|CHIPSEQ|h3k27ME3|None|SE" "b|/d/b.fq|-|CHIPSEQ|H3K4me1|None|SE" \
                   "c|/d/c.fq|-|CHIPSEQ|H3K27ac|None|SE"
B="$(dry "$TMP/b.tsv" | lines callpeak)"
assert_contains "h3k27ME3 -> broad" "--broad" "$(printf '%s\n' "$B" | lines "'a'")"
assert_contains "H3K4me1 -> broad"  "--broad" "$(printf '%s\n' "$B" | lines "'b'")"
assert_absent   "H3K27ac -> narrow" "--broad" "$(printf '%s\n' "$B" | lines "'c'")"

# 13. controls are processed before the samples that use them
ORDER="$(printf '%s\n' "$DRY" | sed -n 's/.*sample completed: //p' | tr '\n' ' ')"
assert_contains "controls first, then sheet order" "igg inp k27 k4 tf atac " "$ORDER"

# 14. paired-end data are filtered as pairs
FILT_PE="$(printf '%s\n' "$DRY" | lines 'k4.keep.bed.*fixmate')"
FILT_SE="$(printf '%s\n' "$DRY" | lines 'view -u.*tf.keep.bed')"
assert_contains "PE filter requires proper pairs" "view -u -@ 4 -F 2828 -f 2" "$FILT_PE"
assert_contains "PE filter drops orphans after mate repair" "| samtools view -u -F 2828 -f 2" "${FILT_PE#*fixmate}"
assert_contains "SE filter drops secondary/supplementary" "-F 2820 " "$FILT_SE"
assert_absent   "SE filter has no pair flag" "-f 2 " "$FILT_SE"

# 15. complexity tools see duplicates; preseq -P only for pairs
PS="$(printf '%s\n' "$DRY" | lines 'preseq lc_extrap')"
assert_contains "preseq reads the pre-dedup BAM" "atac.predup.bam" "$PS"
assert_absent   "preseq never reads the dedup BAM" "nodup.bam" "$PS"
assert_absent   "preseq SE -> no -P" " -P " "$(printf '%s\n' "$PS" | lines 'tf.predup')"

# 16. FastQC long option (the short one was removed in FastQC 0.13)
assert_contains "FastQC --outdir" "fastqc -t 4 --outdir" "$DRY"

# 17. empty mito_chr keeps the mitochondrion
sed 's/^mito_chr:.*/mito_chr: ""/' "$CFG" > "$TMP/mito.yaml"
assert_contains "mito_chr empty -> kept" "mito=''" "$(dry "$SAMPLES" "$TMP/mito.yaml")"

# 18. RPGC gets an effective genome size
with_cfg "$TMP/rpgc.yaml" "bigwig_norm: RPGC"
assert_contains "RPGC -> effective genome size" "--effectiveGenomeSize 2652783500" "$(dry "$SAMPLES" "$TMP/rpgc.yaml")"

# 19. sample-sheet and config validation
rejects "duplicate SAMPLE_ID" "duplicate SAMPLE_ID: x" "x|/d/a|-|CHIPSEQ|A|None|SE" "x|/d/b|-|CHIPSEQ|A|None|SE"
rejects "unknown CONTROL_ID"  "CONTROL_ID 'ghost' is not" "x|/d/a|-|CHIPSEQ|A|ghost|SE"
rejects "PE without FASTQ2"   "FASTQ2 is empty" "x|/d/a|-|CHIPSEQ|A|None|PE"
rejects "SE with FASTQ2"      "FASTQ2 is set" "x|/d/a|/d/b|CHIPSEQ|A|None|SE"
rejects "control of another LIBTYPE" "same LIBTYPE" "x|/d/a|/d/b|CHIPSEQ|A|c|PE" "c|/d/c|-|CHIPSEQ|Input|None|SE"
rejects "control with its own control" "has a CONTROL_ID itself" \
  "x|/d/a|-|CHIPSEQ|A|c|SE" "c|/d/c|-|CHIPSEQ|Input|e|SE" "e|/d/e|-|CHIPSEQ|Input|None|SE"
rejects "quote in a path"     "shell metacharacter" "x|/d/a'b|-|CHIPSEQ|A|None|SE"
rejects "space in SAMPLE_ID"  "SAMPLE_ID may contain only" "x y|/d/a|-|CHIPSEQ|A|None|SE"
sheet "$TMP/e.tsv" "x|/d/a.fq||CHIPSEQ|CTCF||SE"
assert_contains "empty cells do not shift columns" "assay=CHIPSEQ mark=CTCF libtype=SE control=None" "$(dry "$TMP/e.tsv")"
with_cfg "$TMP/meta.yaml" "bigwig_norm: RPKM; echo x"
if META="$(dry "$SAMPLES" "$TMP/meta.yaml")"; then bad "config metacharacter rejected"
else assert_contains "config metacharacter rejected" "contains a shell metacharacter" "$META"; fi

# 20. failures are not reported as success
if "$C4" run -c "$CFG" -s "$SAMPLES" --run-single nope --dry-run >/dev/null 2>&1; then
  bad "--run-single unknown ID rejected"; else ok "--run-single unknown ID rejected"; fi
if MISS="$("$C4" run -c "$CFG" -s "$SAMPLES" 2>&1)"; then bad "missing FASTQ stops the run"
else assert_contains "missing FASTQ stops the run" "tf: /d/tf_R1.fq.gz" "$MISS"; fi

# Stub tools: enough to walk through a run; `samtools markdup` fails on demand.
STUB="$TMP/stub"; mkdir -p "$STUB"
cat > "$STUB/samtools" <<'EOS'
#!/usr/bin/env bash
sub="$1"; out=""; last=""
while [ $# -gt 0 ]; do [ "$1" = "-o" ] && out="$2"; last="$1"; shift; done
case "$sub" in
  idxstats) printf 'chr1\t1000\t5\t0\nchrM\t100\t5\t0\n' ;;
  markdup)  [ -z "${STUB_FAIL:-}" ] || { echo "markdup: disk full" >&2; exit 1; }; echo bam > "$last" ;;
  view)     [ "$last" != "-" ] || cat > /dev/null; if [ -n "$out" ]; then echo bam > "$out"; else echo 10; fi ;;
  sort)     cat > /dev/null; [ -z "$out" ] || echo bam > "$out" ;;
esac
exit 0
EOS
cat > "$STUB/macs3" <<'EOS'
#!/usr/bin/env bash
while [ $# -gt 0 ]; do case "$1" in -n) n="$2" ;; --outdir) d="$2" ;; esac; shift; done
printf 'chr1\t1\t100\n' > "$d/${n}_peaks.narrowPeak"
EOS
printf '#!/usr/bin/env bash\necho x\n' > "$STUB/bwa"
printf '#!/usr/bin/env bash\necho x\n' > "$STUB/bedtools"
printf '#!/usr/bin/env bash\nexit 0\n' > "$STUB/fastqc"
chmod +x "$STUB"/*
echo x > "$TMP/s.fq"
sheet "$TMP/one.tsv" "s|$TMP/s.fq|-|CHIPSEQ|CTCF|None|SE"
with_cfg "$TMP/stub.yaml" "picard: absent_tool" "bamcoverage: absent_tool" "multiqc: absent_tool" "python: absent_tool"
stub_run() { PATH="$STUB:/usr/bin:/bin" "$C4" run -c "$TMP/stub.yaml" -s "$TMP/one.tsv" "$@" 2>&1; }

if OUT="$(STUB_FAIL=1 stub_run)"; then bad "a failing filter command stops the run"
else assert_contains "a failing filter command stops the run" "command failed" "$OUT"; fi
if OUT="$(stub_run)"; then ok "stub run completes"; else bad "stub run completes"; printf '%s\n' "$OUT" | tail -5; fi

# 21. --resume skips finished steps, and reruns them when the config changes
OUT="$(stub_run --resume)"
assert_contains "--resume skips a finished step" "resume: s/align already complete" "$OUT"
assert_absent   "--resume does not align again" "bwa mem" "$OUT"
sed 's/^min_mapq.*/min_mapq: 21/' "$TMP/stub.yaml" > "$TMP/stub2.yaml" && mv "$TMP/stub2.yaml" "$TMP/stub.yaml"
assert_contains "--resume reruns after a config change" "bwa mem" "$(stub_run --resume)"

# 22. HPC: jobs run the engine locally, wait for controls, and a report job ends
FAKE="$TMP/fake"; mkdir -p "$FAKE"
for prog in sbatch qsub; do
  {
    printf '#!/usr/bin/env bash\n'
    printf 'echo "$*" >> "%s/calls"\nwc -l < "%s/calls" | tr -d " "\n' "$FAKE" "$FAKE"
  } > "$FAKE/$prog"
  chmod +x "$FAKE/$prog"
done
sheet "$TMP/hpc.tsv" "tf|$TMP/s.fq|-|CHIPSEQ|CTCF|inp|SE" "inp|$TMP/s.fq|-|CHIPSEQ|Input|None|SE"
for sched in slurm pbs; do
  : > "$FAKE/calls"
  sed "s/run_mode: local/run_mode: $sched/" "$CFG" > "$TMP/$sched.yaml"
  PATH="$FAKE:$PATH" "$C4" run -c "$TMP/$sched.yaml" -s "$TMP/hpc.tsv" >/dev/null 2>&1 || bad "$sched submission"
  assert_contains "$sched: control submitted first" "inp.$sched.sh" "$(sed -n 1p "$FAKE/calls")"
  assert_contains "$sched: sample waits for its control" "afterok:1 " "$(sed -n 2p "$FAKE/calls")"
  assert_contains "$sched: report job waits for all" "afterok:1:2 " "$(sed -n 3p "$FAKE/calls")"
  sed 's/ --run-single/ --dry-run&/' "$TMP/out/jobs/$sched/tf.$sched.sh" > "$TMP/job.sh"
  : > "$FAKE/calls"
  OUT="$(PBS_O_WORKDIR="$TMP" PATH="$FAKE:$PATH" bash "$TMP/job.sh" 2>&1)" || bad "$sched job script runs"
  assert_contains "$sched job processes its sample" "sample completed: tf" "$OUT"
  assert_absent   "$sched job does not submit again" ".sh" "$(cat "$FAKE/calls")"
done

echo
printf '== %d passed, %d failed ==\n' "$PASS" "$FAIL"
[ "$FAIL" -eq 0 ]
