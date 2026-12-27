# shellcheck shell=bash
# ---------------------------------------------------------------------------
# lib/common.sh — shared helpers for ultimaC4walker
#
# Logging, command execution (dry-run aware), step bookkeeping, tool discovery,
# and a small flat YAML reader. Sourced by bin/c4walker and the other lib/*.sh
# modules. Written to run on bash 3.2+ (no associative arrays).
# ---------------------------------------------------------------------------

# Colours only on a TTY (and never under C4_NO_COLOR).
if [ -t 2 ] && [ -z "${C4_NO_COLOR:-}" ]; then
  C4_RED=$'\033[31m'; C4_YEL=$'\033[33m'; C4_GRN=$'\033[32m'
  C4_BLU=$'\033[34m'; C4_DIM=$'\033[2m'; C4_RST=$'\033[0m'
else
  C4_RED=''; C4_YEL=''; C4_GRN=''; C4_BLU=''; C4_DIM=''; C4_RST=''
fi

log_info() { printf '%s[INFO]%s %s\n'  "$C4_BLU" "$C4_RST" "$*" >&2; }
log_ok()   { printf '%s[ OK ]%s %s\n'  "$C4_GRN" "$C4_RST" "$*" >&2; }
log_warn() { printf '%s[WARN]%s %s\n'  "$C4_YEL" "$C4_RST" "$*" >&2; }
log_err()  { printf '%s[FAIL]%s %s\n'  "$C4_RED" "$C4_RST" "$*" >&2; }
die()      { log_err "$*"; exit 1; }

# run_cmd "command string" — execute, or just print under --dry-run. A failing
# command ends the run. DRYRUN is exported by the CLI (1 = dry run, 0 = execute).
run_cmd() {
  local cmd="$1"
  if [ "${DRYRUN:-0}" -eq 1 ]; then
    printf '%s[DRY]%s %s\n' "$C4_DIM" "$C4_RST" "$cmd" >&2
  else
    printf '%s[RUN]%s %s\n' "$C4_DIM" "$C4_RST" "$cmd" >&2
    eval "$cmd" || die "command failed (exit $?): $cmd"
  fi
}

# run_opt LABEL "command string" — like run_cmd, for optional QC only: a failure
# is reported and recorded in $OUTDIR/logs/optional_failures.tsv, and the run
# continues. Never use it for a step whose output feeds the results.
run_opt() {
  local label="$1" cmd="$2" rc=0
  if [ "${DRYRUN:-0}" -eq 1 ]; then run_cmd "$cmd"; return 0; fi
  printf '%s[RUN]%s %s\n' "$C4_DIM" "$C4_RST" "$cmd" >&2
  eval "$cmd" || rc=$?
  if [ "$rc" -ne 0 ]; then
    log_warn "optional step '$label' failed (exit $rc); its output is missing from the report"
    printf '%s\t%s\n' "$label" "$rc" >> "$OUTDIR/logs/optional_failures.tsv"
  fi
}

# c4_step SAMPLE STEP FUNCTION [ARGS...] — run one pipeline step. With --resume,
# a step is skipped when it completed earlier under the same configuration
# (C4_SIGNATURE) and no earlier step of this sample had to be rerun.
c4_step() {
  local sid="$1" name="$2" marker
  shift 2
  marker="$OUTDIR/.state/$sid.$name"
  if [ "${DRYRUN:-0}" -eq 1 ]; then "$@"; return 0; fi
  if [ "${RESUME:-0}" -eq 1 ] && [ "${C4_RERUN:-0}" -eq 0 ] && [ -f "$marker" ] \
     && [ "$(cat "$marker")" = "$C4_SIGNATURE" ]; then
    log_info "resume: $sid/$name already complete"
    return 0
  fi
  C4_RERUN=1
  mkdir -p "$OUTDIR/.state"
  printf 'incomplete' > "$marker"
  "$@"
  printf '%s' "$C4_SIGNATURE" > "$marker"
}

# require_tool "display-name" "binary" — fail unless binary is on PATH.
# Skipped under --dry-run so the orchestration can be exercised tool-free.
require_tool() {
  local name="$1" bin="${2:-$1}"
  if [ "${DRYRUN:-0}" -eq 1 ]; then return 0; fi
  command -v "$bin" >/dev/null 2>&1 \
    || die "required tool '$name' ('$bin') not found on PATH"
}

# have_tool "binary" — true if present (optional tools).
have_tool() { command -v "$1" >/dev/null 2>&1; }

# has_shell_meta STRING — true if it holds a character that could end or alter a
# quoted argument in a command string.
has_shell_meta() {
  case "$1" in
    *[\'\"\`\$\;\|\&\<\>\\]*|*$'\n'*) return 0 ;;
  esac
  return 1
}

# ---------------------------------------------------------------------------
# YAML config loader (scalar `key: value` pairs only).
#
# Each key becomes a variable C4_<UPPERCASE_KEY> set with `printf -v`. Values are
# later placed in shell command strings, so shell metacharacters are rejected
# here. Nested mappings and lists are intentionally unsupported.
# ---------------------------------------------------------------------------
load_yaml_config() {
  local yaml_file="$1"
  [ -f "$yaml_file" ] || die "config file not found: $yaml_file"

  local line key value key_up
  while IFS= read -r line || [ -n "$line" ]; do
    line="${line%$'\r'}"
    # strip leading whitespace
    line="${line#"${line%%[![:space:]]*}"}"
    # skip blanks and comments
    case "$line" in ''|\#*) continue ;; esac

    if [[ "$line" =~ ^([A-Za-z_][A-Za-z0-9_]*)[[:space:]]*:[[:space:]]*(.*)$ ]]; then
      key="${BASH_REMATCH[1]}"
      value="${BASH_REMATCH[2]}"
      # strip inline comment (only when preceded by whitespace, so URLs survive)
      value="$(printf '%s' "$value" | sed -E 's/[[:space:]]+#.*$//')"
      # trim trailing whitespace
      value="${value%"${value##*[![:space:]]}"}"
      # strip matching surrounding quotes
      if [[ "$value" =~ ^\"(.*)\"$ ]]; then value="${BASH_REMATCH[1]}"; fi
      if [[ "$value" =~ ^\'(.*)\'$ ]]; then value="${BASH_REMATCH[1]}"; fi

      key_up="$(printf '%s' "$key" | tr '[:lower:]' '[:upper:]')"
      if [ "$key_up" = PROJECT_NAME ]; then
        value="$(printf '%s' "$value" | tr -c 'A-Za-z0-9._-' '_')"
      elif has_shell_meta "$value"; then
        die "config value for '$key' contains a shell metacharacter: $value"
      fi
      printf -v "C4_${key_up}" '%s' "$value"
    fi
  done < "$yaml_file"
}

# cfg KEY [DEFAULT] — read C4_<KEY>; unset or empty gives the default.
cfg() {
  local name="C4_$1"
  printf '%s' "${!name:-${2:-}}"
}

# cfg_set KEY DEFAULT — like cfg, but an explicitly empty value stays empty.
cfg_set() {
  local name="C4_$1"
  if [ -n "${!name+x}" ]; then printf '%s' "${!name}"; else printf '%s' "$2"; fi
}
