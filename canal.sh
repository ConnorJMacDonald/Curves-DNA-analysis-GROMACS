#!/usr/bin/env bash
# canal.sh - ${sys}_${N}.cda (+ the Curves+ .lis) -> Canal series/histogram files, one run per base-pair level
#   outputs per level: ${sys}_${N}-<level>.lis plus .ser / .his files for each parameter,
#   all collected in one folder (default ${sys}_${N}_canal)
#   1. read strand 1 sequence from the Curves+ .lis
#   2. move any existing Canal output for these levels into old_canal/<name>_<timestamp>/
#   3. run Canal once per level (same settings as the in-house scripts), then move that level's output into the folder
#
# Usage:  ./canal.sh sys N
#
# Required env:  CANAL_EXE   path to the compiled Canal program (not canal.f)
# Optional env:  LEVELS      space-separated levels to run (default: all, e.g. LEVELS="7 8 9")
#                CANAL_OUT   output folder (default ${sys}_${N}_canal; set e.g. canal_${sys}
#                            in the wrapper to put all repeats of a system in one folder)
set -euo pipefail

CANAL_EXE="${CANAL_EXE:?CANAL_EXE not set (path to the Canal executable)}"

sys="${1:?usage: $0 sys N}"
N="${2:?usage: $0 sys N}"
base="${sys}_${N}"

CDA="${base}.cda"; LIS="${base}.lis"
OUT="${CANAL_OUT:-${base}_canal}"
TMP="tmp_${base}"

for f in "$CDA" "$LIS"; do
    [[ -s $f ]] || { echo "missing $f (run curves.sh first?)"; exit 1; }
done
[[ -e $CANAL_EXE ]] || { echo "$CANAL_EXE does not exist"; exit 1; }
[[ -x $CANAL_EXE ]] || { echo "$CANAL_EXE is not executable - run: chmod +x $CANAL_EXE"; exit 1; }
file -b "$CANAL_EXE" | grep -qiE "mach-o|elf" \
    || { echo "$CANAL_EXE is not a compiled program (is it the .f source?)"; exit 1; }

cleanup() { rm -f "${TMP}".* "${TMP}_"*; }
trap cleanup EXIT
fail() { echo "$1"; trap - EXIT; echo "(temp files kept: ${TMP}*)"; exit 1; }

mkdir -p "$OUT"

# 1. strand 1 sequence from the Curves+ .lis ("Strand  1 has  15 bases (5'-3'): ACCC...")
seq=$(awk -F':' '/Strand[[:space:]]+1[[:space:]]+has/{gsub(/[[:space:]]/,"",$2); print $2; exit}' "$LIS")
[[ $seq =~ ^[A-Za-z]+$ ]] || fail "could not read the strand 1 sequence from $LIS"
nlev=${#seq}

# levels to run
levels=()
for l in ${LEVELS:-$(seq 1 "$nlev")}; do
    [[ $l =~ ^[0-9]+$ && $l -ge 1 && $l -le $nlev ]] || { echo "bad level '$l' (this system has levels 1-$nlev)"; exit 1; }
    levels+=("$l")
done

# 2. move existing Canal output for the levels we are about to run, from the working
#    folder (leftovers) and from the output folder (earlier runs).
#    Canal opens its .lis with status='new', so an existing file would stop it.
existing=()
shopt -s nullglob
for l in "${levels[@]}"; do
    for f in "${base}-${l}.lis" "${base}-${l}_"* "$OUT/${base}-${l}.lis" "$OUT/${base}-${l}_"*; do
        [[ -f $f ]] && existing+=("$f")
    done
done
shopt -u nullglob
if [[ ${#existing[@]} -gt 0 ]]; then
    old_dir="old_canal/${base}_$(date +%Y%m%d_%H%M%S)"
    mkdir -p "$old_dir"
    mv "${existing[@]}" "$old_dir/"
    echo "Moved ${#existing[@]} existing Canal files to $old_dir/"
fi

# 3. one Canal run per level; each level's output goes straight into $OUT
for level in "${levels[@]}"; do
    rc=0
    "$CANAL_EXE" >> "${TMP}_canal.log" 2>&1 <<EOF || rc=$?
&inp lis=${base}-${level},seq=*,lev1=${level},lev2=${level},histo=.t.,series=.t.,
&end
${base} ${seq}
EOF
    if [[ $rc -ne 0 || ! -s ${base}-${level}.lis ]] || grep -qi "error" "${base}-${level}.lis"; then
        echo "--- Canal failed at level ${level} (exit status $rc) ---"
        tail -15 "${base}-${level}.lis" 2>/dev/null || true
        tail -15 "${TMP}_canal.log"
        fail "Canal failed for ${base}, level ${level}"
    fi

    shopt -s nullglob
    mv "${base}-${level}.lis" "${base}-${level}_"* "$OUT/"
    shopt -u nullglob
done

echo "Canal finished for ${base}: levels ${levels[*]} (strand 1: ${seq}); output in $OUT/"
