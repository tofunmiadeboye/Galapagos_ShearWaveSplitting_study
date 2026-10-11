#!/usr/bin/env bash
set -euo pipefail

# Locate the main project folder
ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)

# Choose the figure
FIGURE=${1:-}
case "$FIGURE" in
  1) NAME=figure_1_all_splits ;;
  2) NAME=figure_2_isochrons ;;
  3) NAME=figure_3_hotspot ;;
  4) NAME=figure_4_summary ;;
  *)
    echo "Usage: bash run_figure.sh {1|2|3|4}" >&2
    exit 2
    ;;
esac

# Check required programs
for program in gmt csh gs; do
  command -v "$program" >/dev/null || {
    echo "Missing dependency: $program" >&2
    exit 1
  }
done

# Use a temporary system folder instead of a project build folder
BUILD=$(mktemp -d "${TMPDIR:-/tmp}/gmt-${NAME}.XXXXXX")

# Remove temporary files when the script exits
cleanup() {
  cd "$ROOT"
  rm -rf -- "$BUILD"
}
trap cleanup EXIT

mkdir -p "$ROOT/figures" "$BUILD/gmt_user"

# Use separate GMT preferences for this run
export GMT_USERDIR="$BUILD/gmt_user"

# Link the required inputs into the temporary folder
for file in "$ROOT"/data/grids/* \
            "$ROOT"/data/tables/* \
            "$ROOT"/data/tectonics/* \
            "$ROOT"/symbols/*; do
  test -f "$file" || continue
  ln -s "$file" "$BUILD/$(basename "$file")"
done

# Select the legend
if [ "$FIGURE" = 1 ]; then
  LEGEND=legend_all.txt
else
  LEGEND=legend_summary.txt
fi
cp "$ROOT/scripts/$LEGEND" "$BUILD/legend.txt"

# Generate the figure
cd "$BUILD"
printf 'Rendering %s\n' "$NAME"

if ! csh -ef "$ROOT/scripts/plot_figure.csh" \
    "$FIGURE" "$NAME" >render.log 2>&1; then
  cat render.log >&2
  exit 1
fi

# Save the finished files before temporary cleanup
cp "$NAME.pdf" "$NAME.png" "$ROOT/figures/"
printf 'Created figures/%s.pdf and .png\n' "$NAME"