#!/usr/bin/env bash
# curves.sh - ${sys}_${N}.trj + ${sys}_${N}.top -> ${sys}_${N}.lis + .cda with Curves+
#   1. temp copy of the topology with the adduct renamed back to MOD_RES (so it matches the library entry)
#   2. read the strand layout from that topology (strand 2 starts at the next 5'-terminal residue)
#   3. move any existing .lis/.cda for this system into old_curves/<name>_<timestamp>/
#   4. link the library into the working directory and run Curves+
#   5. remove temp files
#
# Usage:  ./curves.sh sys N
#
# Required env:  CURVES_LIB   path prefix of the Curves+ library files (e.g. .../curves+/standard)
#                MOD_RES      adduct residue name the library entry is for (e.g. DX)
#                PREP_RES     adduct residue name in the topology (e.g. 8OG)
# Optional env:  CURVES_EXE   Curves+ executable (default Cur+)
#                STRAND1_LEN  override: number of residues in strand 1
set -euo pipefail

CURVES_EXE="${CURVES_EXE:-Cur+}"
CURVES_LIB="${CURVES_LIB:?CURVES_LIB not set (path prefix of the Curves+ library files)}"
MOD_RES="${MOD_RES:?MOD_RES not set}"
PREP_RES="${PREP_RES:?PREP_RES not set}"

sys="${1:?usage: $0 sys N}"
N="${2:?usage: $0 sys N}"
base="${sys}_${N}"

TRJ="${base}.trj"; TOP="${base}.top"
TMP="tmp_${base}"

for f in "$TRJ" "$TOP"; do
    [[ -s $f ]] || { echo "missing $f (run topology.sh and trajectory.sh first?)"; exit 1; }
done
[[ ${#MOD_RES} -le 4 ]] || { echo "MOD_RES must be at most 4 characters"; exit 1; }

if [[ $CURVES_EXE == */* ]]; then
    [[ -e $CURVES_EXE ]] || { echo "$CURVES_EXE does not exist"; exit 1; }
    [[ -x $CURVES_EXE ]] || { echo "$CURVES_EXE is not executable - run: chmod +x $CURVES_EXE"; exit 1; }
else
    command -v "$CURVES_EXE" >/dev/null || { echo "$CURVES_EXE not found on PATH"; exit 1; }
fi

links=()
cleanup() { rm -f "${TMP}".* "${TMP}_"* ${links[@]+"${links[@]}"}; }
trap cleanup EXIT
fail() { echo "$1"; trap - EXIT; echo "(temp files kept: ${TMP}*)"; exit 1; }

# the library files this Curves+ needs
shopt -s nullglob
libfiles=("${CURVES_LIB}"_*.lib)
shopt -u nullglob
[[ ${#libfiles[@]} -gt 0 ]] || { echo "no library files matching ${CURVES_LIB}_*.lib - check CURVES_LIB"; exit 1; }

# 1. temp topology: rename PREP_RES -> MOD_RES in the residue labels only
#    (labels are 20 fields of 4 characters per line; no-op if the two names are the same)
awk -v from="$PREP_RES" -v to="$MOD_RES" '
  /^%FLAG/   { inblk = ($0 ~ /^%FLAG RESIDUE_LABEL/); print; next }
  /^%FORMAT/ { print; next }
  inblk {
      out = ""
      for (i = 1; i <= length($0); i += 4) {
          f = substr($0, i, 4); t = f; gsub(/ /, "", t)
          if (t == from) f = sprintf("%-4s", to)
          out = out f
      }
      print out; next
  }
  { print }' "$TOP" > "${TMP}.top"

# 2. residue labels -> strand layout
awk '/^%FLAG RESIDUE_LABEL/{f=1; next}
     f && /^%FORMAT/{next}
     f && /^%FLAG/{exit}
     f{for(i=1;i<=length($0);i+=4){l=substr($0,i,4); gsub(/ /,"",l); if(l!="") print l}}' \
    "${TMP}.top" > "${TMP}_labels.txt"

nres=$(wc -l < "${TMP}_labels.txt" | tr -d ' ')
[[ $nres -gt 0 ]] || fail "could not read residue labels from $TOP"

if [[ -n ${STRAND1_LEN:-} ]]; then
    len1=$STRAND1_LEN
else
    # strand 2 begins at the next residue whose label ends in 5 (DA5, DC5, ...)
    start2=$(awk 'NR>1 && $1 ~ /5$/ {print NR; exit}' "${TMP}_labels.txt")
    [[ -n $start2 ]] || fail "could not find the 5' end of strand 2 (labels not like DA5/DT5?) - set STRAND1_LEN"
    len1=$((start2 - 1))
fi
len2=$((nres - len1))
[[ $len1 -eq $len2 ]] || fail "strands have different lengths ($len1 and $len2) - Curves+ needs paired strands"

# 3. move any existing outputs for this system out of the way
existing=()
for ext in lis cda; do
    if [[ -e ${base}.${ext} ]]; then
        existing+=("${base}.${ext}")
    fi
done
if [[ ${#existing[@]} -gt 0 ]]; then
    old_dir="old_curves/${base}_$(date +%Y%m%d_%H%M%S)"
    mkdir -p "$old_dir"
    for f in "${existing[@]}"; do
        mv "$f" "$old_dir/"
    done
    echo "Moved existing output (${existing[*]}) to $old_dir/"
fi

# 4. link the library into the working directory so Curves+ can be given the short name 'standard'
for f in "${libfiles[@]}"; do
    name="standard_${f##*_}"
    if [[ ! -e $name ]]; then
        ln -s "$f" "$name"
        links+=("$name")
    fi
done

# Curves+ input (same layout as the in-house script): each strand listed 5'->3'
cat > "${TMP}.in" <<EOF
&inp file=${TRJ}, ftop=${TMP}.top, lis=${base}, lib=standard,
&end
2 1 -1 0 0
1:${len1}
$((len1 + 1)):${nres}
!
EOF

rc=0
"$CURVES_EXE" < "${TMP}.in" > "${TMP}_curves.log" 2>&1 || rc=$?
if [[ $rc -ne 0 || ! -s ${base}.lis ]]; then
    echo "--- Curves+ exit status $rc; end of ${base}.lis ---"
    tail -20 "${base}.lis" 2>/dev/null || true
    tail -20 "${TMP}_curves.log"
    fail "Curves+ did not complete properly"
fi
[[ -s ${base}.cda ]] || echo "warning: no ${base}.cda found - check: ls ${base}.*"

echo "Wrote ${base}.lis and ${base}.cda (strands: 1:${len1} and $((len1 + 1)):${nres})"
