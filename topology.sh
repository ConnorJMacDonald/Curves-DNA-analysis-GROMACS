#!/usr/bin/env bash
# topology.sh - ${sys}_${N}.tpr -> ${sys}_${N}.top + ${sys}_${N}_curves_dna.ndx
#   1. make an index file with a group (curves_dna) = DNA + the adduct (modified base)
#   2. write a temp pdb of that group from the tpr
#   2b. make the pdb tleap-friendly (adduct -> prep name, terminal residues/hydrogens)
#   3. build an Amber topology from that pdb with tleap
#   4. remove every temp file (the index file is kept)
#
# Usage:  ./topology.sh sys N
#
# Required env (defined in the wrapper):
#   SCRIPT_DIR  directory holding the scripts + force field files
#   MOD_RES     adduct residue name in the tpr (e.g. DX, DS); also the prefix of
#               ${SCRIPT_DIR}/${MOD_RES}.lib or .prep, and ${MOD_RES}.frcmod
#   PREP_RES    residue name defined inside that prep/lib file (may equal MOD_RES)
# Optional env:  GMX, DNA_FF
set -euo pipefail

# ---------- settings ----------
GMX="${GMX:-gmx}"
SCRIPT_DIR="${SCRIPT_DIR:?SCRIPT_DIR not set}"
DNA_FF="${DNA_FF:-${SCRIPT_DIR}/leap-ff-nucleic-OL24.in}"
MOD_RES="${MOD_RES:?MOD_RES not set (adduct residue name in the tpr, e.g. DX, DS)}"
PREP_RES="${PREP_RES:?PREP_RES not set (adduct residue name defined inside the prep/lib file)}"
GROUP="curves_dna"                    # name of the group inside the index file

# adduct parameter files: ${SCRIPT_DIR}/${MOD_RES}.{lib|prep,frcmod}
MOD_FRCMOD="${SCRIPT_DIR}/${MOD_RES}.frcmod"
if   [[ -s ${SCRIPT_DIR}/${MOD_RES}.lib  ]]; then MOD_FILE="${SCRIPT_DIR}/${MOD_RES}.lib";  MOD_LOAD="loadoff"
elif [[ -s ${SCRIPT_DIR}/${MOD_RES}.prep ]]; then MOD_FILE="${SCRIPT_DIR}/${MOD_RES}.prep"; MOD_LOAD="loadamberprep"
else echo "need ${SCRIPT_DIR}/${MOD_RES}.lib or ${MOD_RES}.prep"; exit 1
fi
# ------------------------------

sys="${1:?usage: $0 sys N}"
N="${2:?usage: $0 sys N}"
base="${sys}_${N}"

TPR="${base}.tpr"
TOP="${base}.top"
NDX="${base}_curves_dna.ndx"          # kept; named so it can't clash with other index files
TMP="tmp_${base}"                     # prefix for everything temporary

[[ -s $TPR ]]    || { echo "missing $TPR"; exit 1; }
[[ -s $DNA_FF ]] || { echo "missing force field file $DNA_FF"; exit 1; }
command -v "$GMX" >/dev/null || { echo "$GMX not found";  exit 1; }
command -v tleap  >/dev/null || { echo "tleap not found"; exit 1; }

# remove temp files however the script exits
cleanup() { rm -f "${TMP}".* "${TMP}_"*; }
trap cleanup EXIT

fail() {   # keep temp files for debugging
    echo "$1"
    trap - EXIT; echo "(temp files kept: ${TMP}*)"
    exit 1
}

# 1. index file: DNA (default group) | adduct residue -> combined group
echo q | "$GMX" make_ndx -f "$TPR" -o "${TMP}_default.ndx" > "${TMP}_ndx0.log" 2>&1

ngrp=$(grep -c '^\[' "${TMP}_default.ndx")                              # groups are numbered 0..ngrp-1
dna=$(grep '^\[' "${TMP}_default.ndx" | awk '$2=="DNA"{print NR-1}')   # number of the default DNA group
[[ -n $dna ]] || fail "no DNA group in the default index - gmx did not recognise the DNA residues"

# 'r <MOD_RES>' creates group number $ngrp, the merge creates $((ngrp+1)), which we rename
"$GMX" make_ndx -f "$TPR" -o "$NDX" > "${TMP}_ndx.log" 2>&1 <<EOF
r ${MOD_RES}
${dna} | ${ngrp}
name $((ngrp+1)) ${GROUP}
q
EOF
grep -q "^\[ ${GROUP} \]" "$NDX" || fail "group ${GROUP} not found in $NDX - check residue ${MOD_RES} exists in the tpr"

# 2. temp pdb of the combined group, straight from the tpr
echo "$GROUP" | "$GMX" editconf -f "$TPR" -n "$NDX" -o "${TMP}.pdb" > "${TMP}_edit.log" 2>&1
[[ -s ${TMP}.pdb ]] || fail "pdb generation failed"

# 2b. make the temp pdb tleap-friendly:
#     - adduct renamed to the name defined in the prep/lib file
#     - terminal residues -> DA5/DT3 etc, H5T/H3T -> HO5'/HO3'
awk -v prep="$PREP_RES" -v mod="$MOD_RES" '
  { line[NR]=$0 }
  /^(ATOM|HETATM)/ {
      key=substr($0,22,5); nm=substr($0,13,4); gsub(/ /,"",nm)
      if (nm=="H5T" || nm=="HO5\047") five[key]=1
      if (nm=="H3T" || nm=="HO3\047") three[key]=1
  }
  END {
    for (n=1; n<=NR; n++) {
      l=line[n]
      if (l ~ /^(ATOM|HETATM)/) {
          key=substr(l,22,5)
          res=substr(l,18,4); gsub(/ /,"",res)
          nmf=substr(l,13,4); nm=nmf; gsub(/ /,"",nm)
          if (res==mod)          res=prep
          else if (key in five)  res=res "5"
          else if (key in three) res=res "3"
          if (nm=="H5T") nmf=sprintf("%-4s", "HO5\047")
          if (nm=="H3T") nmf=sprintf("%-4s", "HO3\047")
          l = substr(l,1,12) nmf substr(l,17,1) sprintf("%-4s", res) substr(l,22)
      }
      print l
    }
  }' "${TMP}.pdb" > "${TMP}_fix.pdb"
mv "${TMP}_fix.pdb" "${TMP}.pdb"

# 3. tleap
{
  echo "source ${DNA_FF}"
  [[ -s $MOD_FRCMOD ]] && echo "loadamberparams ${MOD_FRCMOD}"
  echo "${MOD_LOAD} ${MOD_FILE}"
  echo "mol = loadpdb ${TMP}.pdb"
  echo "check mol"
  echo "saveamberparm mol ${TOP} ${TMP}.inpcrd"
  echo "quit"
} > "${TMP}.in"

tleap -I "$SCRIPT_DIR" -f "${TMP}.in" > "${TMP}_tleap.log" 2>&1 || true

if [[ ! -s $TOP ]]; then
    echo "tleap failed for $base:"
    grep -iE "error|fatal|unknown" "${TMP}_tleap.log" || true
    trap - EXIT; echo "(temp files kept: ${TMP}*)"
    exit 1
fi

echo "Wrote $TOP and $NDX"
