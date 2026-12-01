#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPOSITORY="$(cd "$SCRIPT_DIR/../.." && pwd)"
MAMBA_ENVIRONMENT="${TROPHOSOME_MAMBA_ENV:-trophosome}"
MULTILOBULE_JOBS="${TROPHOSOME_PHASE0_MULTILOBULE_JOBS:-8}"

source "$SCRIPT_DIR/_activate_environment.sh"
source "$SCRIPT_DIR/_completion_email.sh"
if ! trophosome_select_python "$MAMBA_ENVIRONMENT"; then
  exit 2
fi

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="${TROPHOSOME_MPLCONFIGDIR:-${TMPDIR:-/tmp}/trophosome-mpl-${USER:-user}}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-${TMPDIR:-/tmp}/trophosome-cache-${USER:-user}}"
mkdir -p "$MPLCONFIGDIR" "$XDG_CACHE_HOME"
COMMAND=(
  "$PYTHON_EXECUTABLE"
  "$REPOSITORY/scripts/run_phase0_multilobule_selection_host_extension_hpc.py"
  --repository "$REPOSITORY"
  --jobs "$MULTILOBULE_JOBS"
  "$@"
)
if trophosome_invocation_is_job "$@"; then
  trophosome_run_with_completion_notification \
    "Phase 0 multi-lobule 256-host extension" \
    "$REPOSITORY" "${COMMAND[@]}"
else
  exec "${COMMAND[@]}"
fi
