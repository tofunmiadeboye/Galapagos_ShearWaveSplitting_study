#!/usr/bin/env bash
# Run from the publication package: bash run_stations.sh
set -euo pipefail
ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)

for program in gmt csh gs; do
    command -v "$program" >/dev/null || {
        echo "Missing dependency: $program" >&2
        exit 1
    }
done

# The station map uses only these seven existing inputs.
INPUTS=(
    "data/grids/GMRTv4_5_0_200m.nc"
    "data/tectonics/Sinton_axis.xy"
    "data/tables/MARINE_iguana.txt"
    "data/tables/gmt_landvectors.txt"
    "data/tables/landstation_null.txt"
    "data/grids/SF_age_smooth15.nc"
    "data/tectonics/GSC_pseudofaults.xy"
)
for file in "${INPUTS[@]}"; do
    if [ ! -f "$ROOT/$file" ]; then
        echo "Missing input: $ROOT/$file" >&2
        echo "Place this runner beside your existing data/ and scripts/ folders." >&2
        exit 1
    fi
done

# No build folder is created in the project.
WORK=$(mktemp -d "${TMPDIR:-/tmp}/gmt-stations.XXXXXX")
cleanup() {
    cd "$ROOT"
    rm -rf -- "$WORK"
}
trap cleanup EXIT

mkdir -p "$ROOT/figures" "$WORK/gmt_user"
export GMT_USERDIR="$WORK/gmt_user"
for file in "${INPUTS[@]}"; do
    ln -s "$ROOT/$file" "$WORK/$(basename "$file")"
done

cd "$WORK"
echo "Rendering station map"
if ! csh -ef "$ROOT/scripts/plot_stations.csh" >render.log 2>&1; then
    cat render.log >&2
    exit 1
fi
cp Station_numbers.pdf Station_numbers.png "$ROOT/figures/"
echo "Created figures/Station_numbers.pdf and .png"
