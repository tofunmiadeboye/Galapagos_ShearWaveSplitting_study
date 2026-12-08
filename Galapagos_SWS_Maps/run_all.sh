#!/usr/bin/env bash
set -euo pipefail
ROOT=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
for figure in 1 2 3 4; do
  bash "$ROOT/run_figure.sh" "$figure"
done

# Northern hotspot-frame map
bash "$ROOT/run_northern.sh"
