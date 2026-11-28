#!/usr/bin/env bash
set -euo pipefail

# =====================================================================
# USER SETTINGS
# =====================================================================
export SCRIPT_DIR="$HOME/OGG1/automate_curves"    #folder with the module scripts + force field files by default this will be your downloads this is where it was in mine
DATA_ROOT="$HOME/OGG1/V267M_ML_Work/raw_data"     #folders in the systems list below are relative to this (or give a full path starting with /)

#--- systems ---
#each entry has the columns: name  repeats  folder  MOD_RES  PREP_RES  condition
#name      = system names you may have to edit this depending on how you name your files
#repeats   = number of repeats: ${sys}_{1..N}.tpr / .xtc
#folder    = folder with ${sys}_{1..N}.tpr and .xtc ie where you keep your data
#MOD_RES   = residue name in the tpr (eg DX, DS)
#PREP_RES  = residue name defined inside the prep/lib file (set to MOD_RES if the same)
#condition = WT or mutant: WT = light blue, mutant = firebrick red (use - for none, default: grey)
REPEATS=3
MOD_RES_ALL="DX"
PREP_RES_ALL="8OG"

hotspot=(KRAS_34)
non_hotspot=(TP53_820)

add_systems() {   # folder condition name...
    local folder=$1 cond=$2 s; shift 2
    for s in "$@"; do SYSTEMS+=("$s $REPEATS $folder/$s $MOD_RES_ALL $PREP_RES_ALL $cond"); done
}
SYSTEMS=()
add_systems WT_hotspot      WT     "${hotspot[@]}"
add_systems Mut_hotspot     mutant "${hotspot[@]}"
add_systems WT_non_hotspot  WT     "${non_hotspot[@]}"
add_systems Mut_non_hotspot mutant "${non_hotspot[@]}"
#or keep the list in a file with the same columns ('#' starts a comment):
#SYSTEMS_FILE="$HOME/OGG1/automate_curves/systems.txt"

#--- adduct (modified base) ---
#${MOD_RES}.prep (or .lib) and ${MOD_RES}.frcmod must be in SCRIPT_DIR,
#and the Curves+ library must already contain an entry for it
#by default the Curves+ library contains entries for 8-oxoG and BPDE
#adding is easy enough just copy a similar base and change the names at the top of the block
#any issues feel free to ask me or your fave ai tool

#--- trajectory frame selection (frame numbers start at 1) ---
export BEGIN=1 #change begin and end if you want to crop what you are looking at - I pre trim my trj so dont need to
export END=last
export STRIDE=1 #keep every STRIDE-th frame (e.g. 10); use a large value for quick tests 1 will assess all frames

#--- programs ---
export CURVES_EXE="$SCRIPT_DIR/curves+/Cur+"
export CURVES_LIB="$SCRIPT_DIR/curves+/standard"  # prefix of standard_b.lib etc, no _b.lib on the end
export CANAL_EXE="$SCRIPT_DIR/curves+/canal"

#--- Canal (optional) ---
#export LEVELS="7 8 9"           # only these base-pair levels (default: all)
CANAL_ONE_FOLDER=false           # one folder for all repeats (default: one folder per repeat); true = canal_<system>

#--- plots (optional) ---
#export PYTHON="python"          # python with numpy, pandas, matplotlib (your md env)

#--- steps to run, in order (delete any to skip, e.g. STEPS=(curves canal plot) to redo the analysis) ---
STEPS=(topology trajectory curves canal plot)
#=====================================================================

die() { echo "ERROR: $1" >&2; exit 1; }
has_step() { local s; for s in "${STEPS[@]}"; do [[ $s == "$1" ]] && return 0; done; return 1; }
is_program() { [[ -x $1 ]] && file -b "$1" | grep -qiE "mach-o|elf"; }
data_dir() { if [[ $1 == /* ]]; then echo "$1"; else echo "$DATA_ROOT/$1"; fi; }

#systems from a file, if given
if [[ -n ${SYSTEMS_FILE:-} ]]; then
    [[ -s $SYSTEMS_FILE ]] || die "SYSTEMS_FILE not found: $SYSTEMS_FILE"
    SYSTEMS=()
    while IFS= read -r line || [[ -n $line ]]; do
        line=${line%%#*}
        [[ -z ${line//[[:space:]]/} ]] && continue
        SYSTEMS+=("$line")
    done < "$SYSTEMS_FILE"
fi
[[ ${#SYSTEMS[@]} -gt 0 ]] || die "no systems defined"

#---------------------------------------------------------------------
#checks (before anything is run, and before changing directory)
#---------------------------------------------------------------------
[[ -d $SCRIPT_DIR ]] || die "SCRIPT_DIR not found: $SCRIPT_DIR"

for s in "${STEPS[@]}"; do
    case $s in
        topology|trajectory|curves|canal|plot) [[ -s $SCRIPT_DIR/$s.sh ]] || die "missing module $SCRIPT_DIR/$s.sh" ;;
        *) die "unknown step '$s' (use: topology trajectory curves canal plot)" ;;
    esac
done

if has_step curves; then
    is_program "$CURVES_EXE" || die "CURVES_EXE is not a compiled program: $CURVES_EXE"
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

#checks for one system: folder, files, adduct files
check_system() {   # name repeats folder MOD_RES PREP_RES condition
    local name=$1 n=$2 folder=$3 mod=$4 prep=$5 cond=$6 dir i rc=0
    dir=$(data_dir "$folder")
    if [[ ! -d $dir ]]; then echo "ERROR [$name]: folder not found: $dir"; return 1; fi
    if ! [[ $n =~ ^[0-9]+$ && $n -ge 1 ]]; then echo "ERROR [$name]: repeats must be a number, got '$n'"; return 1; fi
    case $cond in -|WT|wt|mutant|mut) ;; *) echo "ERROR [$name]: condition must be WT, mutant or -, got '$cond'"; rc=1 ;; esac
    if has_step topology; then
        if [[ ! -s ${SCRIPT_DIR}/${mod}.prep && ! -s ${SCRIPT_DIR}/${mod}.lib ]]; then
            echo "ERROR [$name]: need ${SCRIPT_DIR}/${mod}.prep or .lib"; rc=1
        fi
        if [[ ! -s ${SCRIPT_DIR}/leap-ff-nucleic-OL24.in && -z ${DNA_FF:-} ]]; then
            echo "ERROR [$name]: missing ${SCRIPT_DIR}/leap-ff-nucleic-OL24.in (or set DNA_FF)"; rc=1
        fi
    fi
    for i in $(seq 1 "$n"); do
        if has_step topology || has_step trajectory; then
            [[ -s $dir/${name}_${i}.tpr ]] || { echo "ERROR [$name]: missing $dir/${name}_${i}.tpr"; rc=1; }
        fi
        if has_step trajectory; then
            [[ -s $dir/${name}_${i}.xtc ]] || { echo "ERROR [$name]: missing $dir/${name}_${i}.xtc"; rc=1; }
        fi
    done
    return $rc
}

parse_line() {     # sets name n folder mod prep cond from one SYSTEMS line
    name=""; n=""; folder=""; mod=""; prep=""; cond=""
    read -r name n folder mod prep cond <<< "$1"
    cond=${cond:--}
}

#check every system before running any of them
bad=0
for line in "${SYSTEMS[@]}"; do
    parse_line "$line"
    if [[ -z $name || -z $n || -z $folder || -z $mod || -z $prep ]]; then
        echo "ERROR: need 5 or 6 fields (name repeats folder MOD_RES PREP_RES [condition]), got: $line"; bad=1; continue
    fi
    check_system "$name" "$n" "$folder" "$mod" "$prep" "$cond" || bad=1
done
[[ $bad -eq 0 ]] || die "fix the problems above, nothing was run"

#---------------------------------------------------------------------
#run
#---------------------------------------------------------------------
run_system() {     # name repeats folder MOD_RES PREP_RES condition   (runs in a subshell)
    local name=$1 n=$2 folder=$3 mod=$4 prep=$5 cond=$6 i step
    cd "$(data_dir "$folder")" || return 1
    export MOD_RES=$mod PREP_RES=$prep
    if [[ $cond == - ]]; then unset CONDITION; else export CONDITION=$cond; fi
    if [[ $CANAL_ONE_FOLDER == true ]]; then export CANAL_OUT="canal_${name}"; else unset CANAL_OUT; fi

    # per-repeat steps
    for i in $(seq 1 "$n"); do
        echo "=== ${name}_${i} ==="
        for step in "${STEPS[@]}"; do
            [[ $step == plot ]] && continue          # system-level step, runs once after all repeats
            echo "--- ${step}"
            bash "$SCRIPT_DIR/${step}.sh" "$name" "$i" || return 1
        done
    done

    # system-level step
    if has_step plot; then
        echo "=== plots for ${name} (repeats 1-${n}) ==="
        bash "$SCRIPT_DIR/plot.sh" "$name" "$n" || return 1
    fi
}

failed=()
for line in "${SYSTEMS[@]}"; do
    parse_line "$line"
    echo
    echo "################ ${name} ################"
    if ( run_system "$name" "$n" "$folder" "$mod" "$prep" "$cond" ); then
        :
    else
        echo "!!! ${name} failed"
        failed+=("$name")
    fi
done

echo
echo "All done: ${#SYSTEMS[@]} system(s) (steps: ${STEPS[*]})"
if [[ ${#failed[@]} -gt 0 ]]; then
    echo "FAILED: ${failed[*]}"
    exit 1
fi
