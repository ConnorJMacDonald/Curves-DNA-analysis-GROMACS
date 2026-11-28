#!/usr/bin/env bash
# plot.sh - system-level step: plots + CSVs from the Canal output of all repeats of one system
#
# Usage:  ./plot.sh sys N        (N = number of repeats)
#
# Required env:  SCRIPT_DIR   (folder holding plot_canal.py)
# Optional env:  PYTHON       python with numpy, pandas, matplotlib (default python)
#                CONDITION    WT or mutant: colours the plots (WT = light blue, mutant = firebrick red)
#                CANAL_OUT    the shared Canal folder, if you set one in the wrapper
set -euo pipefail

SCRIPT_DIR="${SCRIPT_DIR:?SCRIPT_DIR not set}"
PYTHON="${PYTHON:-python}"

sys="${1:?usage: $0 sys N}"
N="${2:?usage: $0 sys N}"
OUT="${sys}_plots"

[[ -s $SCRIPT_DIR/plot_canal.py ]] || { echo "missing $SCRIPT_DIR/plot_canal.py"; exit 1; }
"$PYTHON" -c "import numpy, pandas, matplotlib" 2>/dev/null \
    || { echo "$PYTHON needs numpy, pandas and matplotlib"; exit 1; }

# move earlier plots out of the way
if [[ -e $OUT ]]; then
    old="old_plots/${sys}_plots_$(date +%Y%m%d_%H%M%S)"
    mkdir -p old_plots
    mv "$OUT" "$old"
    echo "Moved existing $OUT to $old"
fi

args=(--sys "$sys" --nrep "$N" --out "$OUT")
[[ -n ${CANAL_OUT:-} ]] && args+=(--canal-out "$CANAL_OUT")
[[ -n ${CONDITION:-} ]] && args+=(--condition "$CONDITION")

"$PYTHON" "$SCRIPT_DIR/plot_canal.py" "${args[@]}"
