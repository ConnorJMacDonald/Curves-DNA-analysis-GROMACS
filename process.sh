#!/usr/bin/env bash
set -euo pipefail

# =====================================================================
# USER SETTINGS
# =====================================================================
sys="${sys:-my_system}"                           #system names you may have to edit this depending on how you name your files
N="${N:-3}"                                       #number of repeats: ${sys}_{1..N}.tpr / .xtc
export SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"    #folder with the module scripts + force field files by default this is wherever you cloned this
DATA_DIR="${DATA_DIR:-/path/to/your/data/${sys}}"   #folder with ${sys}_{1..N}.tpr and .xtc ie where you keep your data

#--- adduct (modified base) ---
#${MOD_RES}.prep (or .lib) and ${MOD_RES}.frcmod must be in SCRIPT_DIR,
#and the Curves+ library must already contain an entry for it
#by default the Curves+ library in this repositry contains entries for 8-oxoG and BPDE
#adding is easy enough just copy a similar base and change the names at the top of the block
#any issues feel free to ask me or your fave ai tool

export MOD_RES="${MOD_RES:-DX}"       #residue name in the tpr (eg DX, DS)
export PREP_RES="${PREP_RES:-8OG}"    #residue name defined inside the prep/lib file (set to MOD_RES if the same)

#--- trajectory frame selection (frame numbers start at 1) ---
export BEGIN=1 #change begin and end if you want to crop what you are looking at - I pre trim my trj so dont need to
export END=last
export STRIDE=1 #keep every STRIDE-th frame (e.g. 10); use a large value for quick tests 1 will assess all frames

#--- programs (the defaults are what ./install.sh build makes) ---
export CURVES_EXE="${CURVES_EXE:-$SCRIPT_DIR/curves+/Cur+}"
export CURVES_LIB="${CURVES_LIB:-$SCRIPT_DIR/standard}"  # prefix of standard_b.lib etc, no _b.lib on the end
export CANAL_EXE="${CANAL_EXE:-$SCRIPT_DIR/curves+/canal}"

#--- Canal (optional) ---
#export LEVELS="7 8 9"           # only these base-pair levels (default: all)
#export CANAL_OUT="canal_${sys}" # one folder for all repeats (default: one folder per repeat)

#--- plots (optional) ---
#export CONDITION="WT"           # WT or mutant: WT = light blue, mutant = firebrick red (default: grey)
#export PYTHON="python"          # python with numpy, pandas, matplotlib (your md env)

#--- steps to run, in order (delete any to skip, e.g. STEPS=(curves canal plot) to redo the analysis) ---
STEPS=(topology trajectory curves canal plot)

#--- more than one system? ---
#sys, N, DATA_DIR, MOD_RES and PREP_RES can be set when you call the script, so you can loop over systems yourself:
#  for s in sysA sysB sysC; do sys=$s DATA_DIR=/path/to/data/$s ./process.sh; done
#=====================================================================

die() { echo "ERROR: $1" >&2; exit 1; }
has_step() { local s; for s in "${STEPS[@]}"; do [[ $s == "$1" ]] && return 0; done; return 1; }
is_program() { [[ -x $1 ]] && file -b "$1" | grep -qiE "mach-o|elf"; }
need() { command -v "$1" >/dev/null || die "$1 not found - activate the environment first (conda activate dna-curves)"; }

#---------------------------------------------------------------------
#checks (before anything is run, and before changing directory)
#---------------------------------------------------------------------
[[ -d $SCRIPT_DIR ]] || die "SCRIPT_DIR not found: $SCRIPT_DIR"
[[ -d $DATA_DIR   ]] || die "DATA_DIR not found: $DATA_DIR (edit DATA_DIR at the top of this script)"

for s in "${STEPS[@]}"; do
    case $s in
        topology|trajectory|curves|canal|plot) [[ -s $SCRIPT_DIR/$s.sh ]] || die "missing module $SCRIPT_DIR/$s.sh" ;;
        *) die "unknown step '$s' (use: topology trajectory curves canal plot)" ;;
    esac
done

if has_step topology; then
    need gmx; need tleap
    [[ -s ${SCRIPT_DIR}/leap-ff-nucleic-OL24.in || -n ${DNA_FF:-} ]] || die "missing ${SCRIPT_DIR}/leap-ff-nucleic-OL24.in (or set DNA_FF)"
    [[ -s ${SCRIPT_DIR}/${MOD_RES}.prep || -s ${SCRIPT_DIR}/${MOD_RES}.lib ]] || die "need ${SCRIPT_DIR}/${MOD_RES}.prep or .lib"
fi
if has_step trajectory; then need gmx; need cpptraj; fi
if has_step curves; then
    is_program "$CURVES_EXE" || die "CURVES_EXE is not a compiled program (run ./install.sh build): $CURVES_EXE"
    [[ -s ${CURVES_LIB}_b.lib ]] || die "Curves+ library not found: ${CURVES_LIB}_b.lib"
fi
if has_step canal; then
    is_program "$CANAL_EXE" || die "CANAL_EXE is not a compiled program (is it canal, not canal.f?): $CANAL_EXE"
fi
if has_step plot; then
    [[ -s $SCRIPT_DIR/plot_canal.py ]] || die "missing $SCRIPT_DIR/plot_canal.py"
    "${PYTHON:-python}" -c "import numpy, pandas, matplotlib" 2>/dev/null \
        || die "${PYTHON:-python} needs numpy, pandas and matplotlib (activate your md env or set PYTHON)"
fi

for i in $(seq 1 "$N"); do
    if has_step topology || has_step trajectory; then
        [[ -s $DATA_DIR/${sys}_${i}.tpr ]] || die "missing $DATA_DIR/${sys}_${i}.tpr"
    fi
    if has_step trajectory; then
        [[ -s $DATA_DIR/${sys}_${i}.xtc ]] || die "missing $DATA_DIR/${sys}_${i}.xtc"
    fi
done

#---------------------------------------------------------------------
#run
#---------------------------------------------------------------------
cd "$DATA_DIR"

# per-repeat steps
for i in $(seq 1 "$N"); do
    echo "=== ${sys}_${i} ==="
    for step in "${STEPS[@]}"; do
        [[ $step == plot ]] && continue          # system-level step, runs once after all repeats
        echo "--- ${step}"
        bash "$SCRIPT_DIR/${step}.sh" "$sys" "$i"
    done
done

# system-level step
if has_step plot; then
    echo "=== plots for ${sys} (repeats 1-${N}) ==="
    bash "$SCRIPT_DIR/plot.sh" "$sys" "$N"
fi

echo "All done: ${sys}, repeats 1-${N} (steps: ${STEPS[*]})"
