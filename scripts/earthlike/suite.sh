#!/bin/bash
# suite.sh BIN LABEL SEEDS...: generate Earth-archetype worlds at 1024, record metrics, delete worlds.
set -euo pipefail
# Optional TOMLSED: a sed expression applied to world.toml before generating.
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${SUITE_DIR:-earthlike-suite}
B=$1
L=$2
shift 2
mkdir -p "$OUT"
for s in "$@"; do
	d=$OUT/$L-$s
	rm -rf -- "$d"
	"$B" new "$d" --archetype earth --seed "$s" --width 1024 >/dev/null 2>&1
	if [ -n "${TOMLSED:-}" ]; then sed -i "$TOMLSED" "$d/world.toml"; fi
	"$B" generate "$d" >/dev/null 2>&1
	python3 -I "$HERE/suite_metrics.py" "$d" >"$OUT/$L-$s.json"
	python3 -I "$HERE/bandrelief.py" --stable "$d" | tail -1 >"$OUT/$L-$s.relief"
	rm -rf -- "$d"
done
