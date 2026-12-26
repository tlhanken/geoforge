# geoforge tasks. `just` lists them; `just <task> <args>` runs one.

world_dir := "worlds"

# List the tasks.
default:
    @just --list

# Build the geoforge command and the viewer (target/release/geoforge, geoforge-viewer).
build:
    cargo build --release -p geoforge-cli -p geoforge-viewer

# Look around a universe in a browser: just view worlds/world-42
view dir port="8137": build
    ./target/release/geoforge-viewer {{dir}} --port {{port}}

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

# A quick world (1024×512, about a minute): just quick 7
quick seed="42": build
    ./target/release/geoforge new {{world_dir}}/quick-{{seed}} --fresh --seed {{seed}} --width 1024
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

# Bring a world up to date, your edits and paint kept: just generate worlds/world-42
generate dir: build
    ./target/release/geoforge generate {{dir}} --render

# With --edits after the directory, it goes even if you have painted or edited it.
# Remove worlds you have not painted or edited: just clear worlds/world-42, or just clear for all
clear dirs=(world_dir / "*") *flags="": build
    @if ls -d {{dirs}} >/dev/null 2>&1; then ./target/release/geoforge clear {{dirs}} {{flags}}; else echo "nothing at {{dirs}}"; fi

# Describe a world's system and focus: just show worlds/world-42
show dir: build
    ./target/release/geoforge show {{dir}}

# What is at a place: just place worlds/world-42 45 10
place dir lat lon: build
    ./target/release/geoforge place {{dir}} --lat {{lat}} --lon {{lon}}

# Two weeks of weather at a place from a day: just weather worlds/world-42 45 10 100
weather dir lat lon day="0": build
    ./target/release/geoforge weather {{dir}} --lat {{lat}} --lon {{lon}} --day {{day}}

# The weather map of a day: just weather-map worlds/world-42 100
weather-map dir day="0": build
    ./target/release/geoforge weather-map {{dir}} --day {{day}}

# The night sky on a day, with a chart in the world's renders folder: just sky worlds/world-42 30
sky dir day="0": build
    ./target/release/geoforge sky {{dir}} --day {{day}} --to {{dir}}/renders

# A report page with every map and its key, places, weather and sky: just report worlds/world-42
report dir *flags="": build
    ./target/release/geoforge report {{dir}} {{flags}}

# A world's numbers with Earth's beside them: just stats worlds/world-42
stats dir: build
    ./target/release/geoforge stats {{dir}}

# What generate would do and why, and where each product comes from: just status worlds/world-42
status dir: build
    ./target/release/geoforge plan {{dir}}
    ./target/release/geoforge status {{dir}}

# Needs scripts/real-earth/fetch.sh's data in real-earth-data/, NCAR GeoCAT's GPCP and
# ERA-Interim 2 m files in obs-data/, and Python with numpy, scipy, xarray, netCDF4, pillow
# (scripts/real-earth/README.md). The page is OUT/page/index.html.
# The Earth A/B page, every layer on Earth's real inputs beside the observed one: just ab
ab out="target/earth-ab" width="1024": build
    GEOFORGE=$PWD/target/release/geoforge scripts/real-earth/ab.sh {{out}} real-earth-data obs-data {{width}}

# Export a layer to edit: just edit worlds/world-42 rough_elevation
edit dir product: build
    ./target/release/geoforge export {{dir}} {{product}} --caps

# Import an edited layer and regenerate what follows from it: just apply worlds/world-42 rough_elevation
apply dir product: build
    ./target/release/geoforge import {{dir}} {{product}}
    ./target/release/geoforge generate {{dir}} --render
