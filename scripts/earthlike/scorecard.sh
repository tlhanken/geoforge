#!/usr/bin/env bash
# scorecard.sh BIN LABEL [N]: Earth-archetype worlds at 512 (seeds 1..N, default 32) made with
# the geoforge binary BIN, measured into $SCORE_DIR/LABEL-SEED.json (each world deleted unless
# KEEP is set), then compared with Earth (earth_scorecard.json). ~15 s a world.
# METHOD=partition draws the plates as a partition instead of running them forward (the default).
# Two versions: run each under its own LABEL, then
#   scorecard.py diff earth_scorecard.json $SCORE_DIR LABEL_A LABEL_B
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
OUT=${SCORE_DIR:-earthlike-score}
B=$1
L=$2
N=${3:-32}
mkdir -p "$OUT"
for s in $(seq 1 "$N"); do
	d=$OUT/$L-$s
	rm -rf -- "$d"
	"$B" new "$d" --archetype earth --seed "$s" --width 512 >/dev/null 2>&1
	if [ -n "${METHOD:-}" ]; then
		sed -i "/^\[params.tectonics\]/,/^\[/ s/^method = .*/method = \"$METHOD\"/" "$d/world.toml"
	fi
	"$B" generate "$d" >/dev/null 2>&1
	python3 -I "$HERE/scorecard.py" measure "$d" "$OUT/$L-$s.json"
	[ -n "${KEEP:-}" ] || rm -rf -- "$d"
done
files=()
for s in $(seq 1 "$N"); do
	files+=("$OUT/$L-$s.json")
done
python3 -I "$HERE/scorecard.py" compare "$HERE/earth_scorecard.json" "${files[@]}"
