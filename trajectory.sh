#!/usr/bin/env bash
# trajectory.sh - ${sys}_${N}.xtc -> ${sys}_${N}.trj (Amber mdcrd, DNA group only)
set -euo pipefail

GMX="${GMX:-gmx}"
BEGIN="${BEGIN:-1}"
END="${END:-last}"
STRIDE="${STRIDE:-1}"
GROUP="curves_dna"                    # must match topology.sh

sys="${1:?usage: $0 sys N}"
N="${2:?usage: $0 sys N}"
base="${sys}_${N}"

TPR="${base}.tpr"; XTC="${base}.xtc"; TOP="${base}.top"
NDX="${base}_curves_dna.ndx"; OUT="${base}.trj"
TMP="tmp_${base}"

for f in "$TPR" "$XTC" "$TOP" "$NDX"; do
    [[ -s $f ]] || { echo "missing $f (run topology.sh first?)"; exit 1; }
done
command -v "$GMX"   >/dev/null || { echo "$GMX not found";   exit 1; }
command -v cpptraj  >/dev/null || { echo "cpptraj not found"; exit 1; }

cleanup() { rm -f "${TMP}".* "${TMP}_"*; }
trap cleanup EXIT
fail() { echo "$1"; trap - EXIT; echo "(temp files kept: ${TMP}*)"; exit 1; }

# 1. DNA-only xtc: centre on the DNA, molecules put in the box compactly
#    prompts: group to centre on, then group to output (both the DNA group)
printf '%s\n%s\n' "$GROUP" "$GROUP" | \
  "$GMX" trjconv -s "$TPR" -f "$XTC" -n "$NDX" -o "${TMP}.xtc" \
                 -pbc mol -center -ur compact > "${TMP}_trjconv.log" 2>&1 \
  || fail "trjconv failed - see ${TMP}_trjconv.log"
[[ -s ${TMP}.xtc ]] || fail "trjconv produced no output"

# 2. cpptraj: write Amber ASCII mdcrd, no box
cat > "${TMP}.in" <<EOF
parm ${TOP}
trajin ${TMP}.xtc ${BEGIN} ${END} ${STRIDE}
center origin
trajout ${OUT} crd nobox
run
quit
EOF
cpptraj -i "${TMP}.in" > "${TMP}_cpptraj.log" 2>&1 || true
[[ -s $OUT ]] || fail "cpptraj failed - see ${TMP}_cpptraj.log"

grep -iE "error" "${TMP}_cpptraj.log" && fail "cpptraj reported errors"
echo "Wrote $OUT"
