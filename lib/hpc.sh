# shellcheck shell=bash
# ---------------------------------------------------------------------------
# lib/hpc.sh — HPC job-script generation (SLURM + PBS)
#
# In `slurm` / `pbs` run modes the driver does not process samples itself: it
# writes one job script per sample, which re-invokes `c4walker run --local
# --run-single`, and submits it. A sample with a control waits for the control's
# job (afterok), and a last job builds the reports once every sample succeeded.
# ---------------------------------------------------------------------------

# "sample=jobid" lines of the jobs submitted so far (bash 3.2: no maps).
C4_JOBS=""

# c4_job_id SAMPLE_ID -> job id submitted for that sample, or empty
c4_job_id() { printf '%s\n' "$C4_JOBS" | awk -F= -v s="$1" '$1 == s { print $2; exit }'; }

# c4_submit_job SCHEDULER NAME DEPENDENCIES C4WALKER_ARGS
# DEPENDENCIES: colon-separated job ids, or empty.
c4_submit_job() {
  local sched="$1" name="$2" deps="$3" args="$4"
  local jobdir="$OUTDIR/jobs/$sched" jobfile jobid cmd project resume=""
  mkdir -p "$jobdir"
  jobfile="$jobdir/${name}.${sched}.sh"
  project="$(cfg PROJECT_NAME c4walker)"
  [ "${RESUME:-0}" -eq 1 ] && resume=" --resume"

  {
    printf '#!/usr/bin/env bash\n'
    if [ "$sched" = "slurm" ]; then
      cat <<EOF
#SBATCH --job-name=${project}_${name}
#SBATCH --partition=$(cfg SLURM_PARTITION general)
#SBATCH --cpus-per-task=$(cfg THREADS 4)
#SBATCH --time=$(cfg SLURM_TIME 24:00:00)
#SBATCH --mem=$(cfg SLURM_MEM 32G)
#SBATCH --output=$OUTDIR/logs/${name}.slurm.out
#SBATCH --error=$OUTDIR/logs/${name}.slurm.err

EOF
    else
      cat <<EOF
#PBS -N ${project}_${name}
#PBS -q $(cfg PBS_QUEUE batch)
#PBS -l walltime=$(cfg PBS_TIME 24:00:00)
#PBS -l mem=$(cfg PBS_MEM 32gb)
#PBS -l nodes=1:ppn=$(cfg THREADS 4)
#PBS -o $OUTDIR/logs/${name}.pbs.out
#PBS -e $OUTDIR/logs/${name}.pbs.err

cd "\$PBS_O_WORKDIR"
EOF
    fi
    printf 'set -euo pipefail\n'
    printf '"%s" %s -c "%s" -s "%s"%s\n' "$C4_SELF" "$args" "$CONFIG_YAML" "$SAMPLES" "$resume"
  } > "$jobfile"

  if [ "$sched" = "slurm" ]; then
    cmd="sbatch --parsable${deps:+ --dependency=afterok:$deps} '$jobfile'"
  else
    cmd="qsub${deps:+ -W depend=afterok:$deps} '$jobfile'"
  fi

  if [ "${DRYRUN:-0}" -eq 1 ]; then
    log_info "[DRY] ${cmd//\'/}"
    jobid="<$name>"
  else
    log_info "$cmd"
    jobid="$(eval "$cmd")" || die "job submission failed for $name"
    jobid="${jobid%%;*}"                       # sbatch --parsable: id[;cluster]
    [ -n "$jobid" ] || die "scheduler returned no job id for $name"
  fi
  C4_JOBS="${C4_JOBS}${name}=${jobid}
"
}

# c4_submit_sample SCHEDULER SAMPLE_ID CONTROL_ID ASSAY
c4_submit_sample() {
  local dep=""
  if [ "$4" != "ATAC" ] && c4_has_control "$3"; then dep="$(c4_job_id "$3")"; fi
  c4_submit_job "$1" "$2" "$dep" "run --local --run-single \"$2\""
}

# c4_submit_report SCHEDULER
c4_submit_report() {
  local deps
  deps="$(printf '%s' "$C4_JOBS" | awk -F= 'NF { printf "%s%s", s, $2; s=":" }')"
  c4_submit_job "$1" "c4walker_report" "$deps" "report"
}
