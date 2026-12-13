#!/usr/bin/env bash
# Shared helpers sourced by the stage scripts.
set -euo pipefail

log () { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }
die () { printf '[error] %s\n' "$*" >&2; exit 1; }

need () { local f; for f in "$@"; do [[ -e "$f" ]] || die "missing input: $f"; done; }

# Guard against silent overwrites: skip when the output exists and FORCE != 1.
guard () {
  local out="$1"
  if [[ -e "$out" && "${FORCE:-0}" != "1" ]]; then log "[skip] $out"; return 1; fi
  return 0
}

# Effective sample size for a case-control GWAS.
neff () {  # $1 cases, $2 controls
  awk -v a="$1" -v b="$2" 'BEGIN{printf "%.2f", 4/(1/a+1/b)}'
}

# Small R helper: does a package exist, fail with a readable message otherwise.
require_r_pkg () {
  ${RSCRIPT} -e "if (!requireNamespace('$1', quietly=TRUE)) stop('R package $1 not installed')" \
    || die "install R package $1 (see docs/software_versions.md)"
}
