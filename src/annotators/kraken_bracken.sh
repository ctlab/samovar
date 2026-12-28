#!/bin/bash
set -eu
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
runtime_exports="$("$ROOT/bin/samovar" _runtime-env)"
eval "$runtime_exports"
exec "$PYTHON_PATH" -m samovar.reverse_bracken "$@"
