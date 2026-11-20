#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPOSITORY="$(cd "$SCRIPT_DIR/../.." && pwd)"

exec python "$SCRIPT_DIR/cleanup_trophosome_scratch.py" \
  --repository "$REPOSITORY" "$@"
