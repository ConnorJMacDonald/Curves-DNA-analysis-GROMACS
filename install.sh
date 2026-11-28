#!/usr/bin/env bash
# install.sh - set up the environment and build Curves+ / Canal
#   ./install.sh env                       create/update the conda environment
#   ./install.sh build [source]            (environment active) build Cur+ and canal in ./curves+
#                                          source = folder or .tar/.tar.gz/.tgz/.zip of the Curves+ source;
#                                          omit it if the source is already in ./curves+
# The Curves+ library (standard_*.lib) ships with this repo, next to the scripts, and is not touched here.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENV_NAME="dna-curves"
CURVES_DIR="$HERE/curves+"

say() { echo "==> $*"; }
die() { echo "ERROR: $*" >&2; exit 1; }

do_env() {
    local conda
    if command -v mamba >/dev/null; then conda=mamba
    elif command -v conda >/dev/null; then conda=conda
    else die "conda not found - install Miniforge first: https://github.com/conda-forge/miniforge"; fi

    if "$conda" env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
        say "updating environment $ENV_NAME"
        "$conda" env update -n "$ENV_NAME" -f "$HERE/environment.yml" --prune
    else
        say "creating environment $ENV_NAME (a few minutes)"
        "$conda" env create -n "$ENV_NAME" -f "$HERE/environment.yml"
    fi
    echo
    echo "Next:  conda activate $ENV_NAME  &&  ./install.sh build /path/to/curves+_source"
}

fetch_source() {
    local src=$1 tmp found
    if [[ -d $src ]]; then
        mkdir -p "$CURVES_DIR"; cp -R "$src"/. "$CURVES_DIR"/
    elif [[ -f $src ]]; then
        tmp=$(mktemp -d)
        case $src in
            *.zip) unzip -q "$src" -d "$tmp" ;;
            *)     tar -xf "$src" -C "$tmp" ;;
        esac
        found=$(find "$tmp" -name canal.f | head -n1)
        [[ -n $found ]] || die "no canal.f inside $src - is this the Curves+ source?"
        mkdir -p "$CURVES_DIR"; cp -R "$(dirname "$found")"/. "$CURVES_DIR"/
        rm -rf "$tmp"
    else
        die "source not found: $src"
    fi
}

do_build() {
    command -v gfortran >/dev/null || die "gfortran not found - activate the environment first: conda activate $ENV_NAME"
    [[ -z ${1:-} ]] || fetch_source "$1"
    [[ -s $CURVES_DIR/canal.f && -s $CURVES_DIR/Makefile ]] \
        || die "Curves+ source not found in $CURVES_DIR - pass its folder or archive: ./install.sh build /path/to/source"
    cd "$CURVES_DIR"

    # patch: a FORMAT statement in aacur.f is missing a comma; newer gfortran stops on it at run time
    awk '{ l[NR]=$0 }
         END { for (i=1;i<=NR;i++) { s=l[i]
                 if (i<NR && l[i+1] ~ /H removed/ && s ~ /Units = .,i5[[:space:]]*$/) sub(/i5[[:space:]]*$/, "i5,", s)
                 print s } }' aacur.f > aacur.f.new
    if cmp -s aacur.f aacur.f.new; then rm aacur.f.new
    else cp aacur.f aacur.f.orig; mv aacur.f.new aacur.f; say "patched aacur.f (missing comma)"; fi

    # newer gfortran needs this flag for old Fortran; older versions do not know it
    local tmpd extra=""
    tmpd=$(mktemp -d); printf '      end\n' > "$tmpd/t.f"
    if (cd "$tmpd" && gfortran -fallow-argument-mismatch -c t.f) >/dev/null 2>&1; then extra="-fallow-argument-mismatch"; fi
    rm -rf "$tmpd"

    # build (compiled objects from another machine are useless, so start clean)
    rm -f ./*.o Cur+ canal
    say "building Cur+"
    if ! make > build.log 2>&1; then
        rm -f ./*.o
        make FFLAGS="-O2 $extra" > build.log 2>&1 || { tail -30 build.log; die "Cur+ build failed - see $CURVES_DIR/build.log"; }
    fi
    say "building canal"
    # shellcheck disable=SC2086
    gfortran -O2 $extra -o canal canal.f >> build.log 2>&1 || { tail -30 build.log; die "canal build failed - see $CURVES_DIR/build.log"; }

    for p in Cur+ canal; do
        [[ -x $p ]] && file -b "$p" | grep -qiE "mach-o|elf" || die "$p was not built"
    done

    say "done. Check everything with:  ./check.sh"
}

case "${1:-}" in
    env)   do_env ;;
    build) shift; do_build "${1:-}" ;;
    *)     echo "usage: $0 env | build [curves+ source folder or archive]"; exit 1 ;;
esac
