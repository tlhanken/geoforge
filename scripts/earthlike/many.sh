#!/usr/bin/env bash
# Many Earth-archetype worlds, cheaply: scripts/earthlike/many.sh BIN LABEL WIDTH SEED...
# Makes MANY_DIR/LABEL-SEED (default /tmp) with the geoforge binary BIN and generates it
# through erosion, for many_eval.py.
set -euo pipefail
B=$1; L=$2; W=$3; shift 3
OUT=${MANY_DIR:-/tmp}
for s in "$@"; do
  d="$OUT/$L-$s"
  rm -rf -- "${d:?}"
  "$B" new "$d" --archetype earth --seed "$s" --width "$W" >/dev/null
  "$B" generate "$d" --until erosion >/dev/null
done
