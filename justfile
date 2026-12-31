# geoforge tasks. `just` lists them; `just <task> <args>` runs one.

world_dir := "worlds"

# A world by its short name: 42 is worlds/world-42, middle_earth is worlds/middle_earth; a
# path is itself.
named := 'for d in "$2/world-$1" "$2/$1" "$1"; do if [ -d "$d" ]; then echo "$d"; exit; fi; done; echo "no world \"$1\" in $2/ (there: $(ls "$2" 2>/dev/null | tr "\n" " "))" >&2; exit 1'

# List the tasks.
default:
    @just --list

# Build the geoforge command and the viewer (target/release/geoforge, geoforge-viewer).
build:
    cargo build --release -p geoforge-cli -p geoforge-viewer

# Look around a universe in a browser: just view 42, or just view middle_earth for worlds/middle_earth
view dir port="8137": build
    ./target/release/geoforge-viewer {{quote(shell(named, dir, world_dir))}} --port {{port}}

# Run every crate's tests, each as its own Nix check, and the viewer page's browser tests.
test:
    bloomery check --check '*:test' --check '*:playwright'

# The gate: formatting, the static checks (code health, Clippy suppressions, unused
# dependencies, the spec's structure and traceability) and every Nix check.
check:
    bloomery check

# Reconcile Cargo.lock and bloomery.lock after changing dependencies or crates.
sync:
    bloomery sync

# Format everything with Bloomery's formatters.
fmt:
    nix fmt

# A quick look at a seed's world (512×256, its climate coarse, under half a minute): just quick 7
quick seed="42": build
    ./target/release/geoforge new {{world_dir}}/quick-{{seed}} --fresh --seed {{seed}} --quick
    ./target/release/geoforge generate {{world_dir}}/quick-{{seed}} --render

# A world from a real body (earth, mars, venus, mercury, moon, titan, europa, gas_giant, ice_giant): just body mars
body name="earth" width="1024": build
    ./target/release/geoforge new {{world_dir}}/{{name}} --fresh --archetype {{name}} --width {{width}}
    ./target/release/geoforge generate {{world_dir}}/{{name}} --render

# Made from scratch each time; a world you have painted or edited is left alone, and the
# command says how to go on.
# Make a world from a seed and generate every layer with previews: just world 42
world seed="42" *flags="": build
    ./target/release/geoforge new {{world_dir}}/world-{{seed}} --fresh --seed {{seed}} {{flags}}
    ./target/release/geoforge generate {{world_dir}}/world-{{seed}} --render

# Bring a world up to date, your edits and paint kept: just generate 42
generate dir: build
    ./target/release/geoforge generate {{quote(shell(named, dir, world_dir))}} --render

# With --edits after the name, it goes even if you have painted or edited it.
# Remove worlds you have not painted or edited: just clear 42, or just clear for all
clear name="" *flags="": build
    @if [ -n "{{name}}" ]; then ./target/release/geoforge clear {{ if name == "" { "" } else { quote(shell(named, name, world_dir)) } }} {{flags}}; elif ls -d {{world_dir}}/*/ >/dev/null 2>&1; then ./target/release/geoforge clear {{world_dir}}/*/; else echo "no worlds in {{world_dir}}/"; fi

# Describe a world's system and focus: just show 42
show dir: build
    ./target/release/geoforge show {{quote(shell(named, dir, world_dir))}}

# What is at a place: just place 42 45 10
place dir lat lon: build
    ./target/release/geoforge place {{quote(shell(named, dir, world_dir))}} --lat {{lat}} --lon {{lon}}

# Two weeks of weather at a place from a day: just weather 42 45 10 100
weather dir lat lon day="0": build
    ./target/release/geoforge weather {{quote(shell(named, dir, world_dir))}} --lat {{lat}} --lon {{lon}} --day {{day}}

# The weather map of a day: just weather-map 42 100
weather-map dir day="0": build
    ./target/release/geoforge weather-map {{quote(shell(named, dir, world_dir))}} --day {{day}}

# The night sky on a day, with a chart in the world's renders folder: just sky 42 30
sky dir day="0": build
    ./target/release/geoforge sky {{quote(shell(named, dir, world_dir))}} --day {{day}} --to {{quote(shell(named, dir, world_dir) / "renders")}}

# A report page with every map and its key, places, weather and sky: just report 42
report dir *flags="": build
    ./target/release/geoforge report {{quote(shell(named, dir, world_dir))}} {{flags}}

# A world's numbers with Earth's beside them: just stats 42
stats dir: build
    ./target/release/geoforge stats {{quote(shell(named, dir, world_dir))}}

# What generate would do and why, and where each product comes from: just status 42
status dir: build
    ./target/release/geoforge plan {{quote(shell(named, dir, world_dir))}}
    ./target/release/geoforge status {{quote(shell(named, dir, world_dir))}}

# Needs scripts/real-earth/fetch.sh's data in real-earth-data/, NCAR GeoCAT's GPCP and
# ERA-Interim 2 m files in obs-data/, and Python with numpy, scipy, xarray, netCDF4, pillow
# (scripts/real-earth/README.md). The page is OUT/page/index.html.
# The Earth A/B page, every layer on Earth's real inputs beside the observed one: just ab
ab out="target/earth-ab" width="1024": build
    GEOFORGE=$PWD/target/release/geoforge scripts/real-earth/ab.sh {{out}} real-earth-data obs-data {{width}}

# Export a layer to edit: just edit 42 rough_elevation
edit dir product: build
    ./target/release/geoforge export {{quote(shell(named, dir, world_dir))}} {{product}} --caps

# Import an edited layer and regenerate what follows from it: just apply 42 rough_elevation
apply dir product: build
    ./target/release/geoforge import {{quote(shell(named, dir, world_dir))}} {{product}}
    ./target/release/geoforge generate {{quote(shell(named, dir, world_dir))}} --render
