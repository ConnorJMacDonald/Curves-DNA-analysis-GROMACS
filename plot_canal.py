#!/usr/bin/env python
"""plot_canal.py - plots and CSVs from the Canal .ser files of all repeats of one system.

Per base (level): distributions of the main helical parameters, pooled over repeats (filled)
with each repeat outlined.  Strand overview: mean +/- SD of each parameter along the DNA.
CSVs: <sys>_per_base.csv (pooled over repeats) and <sys>_per_base_by_repeat.csv.
Run from the data folder.
"""
import argparse
import os
import re
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

CORE = ["shear", "stretch", "stagger", "buckle", "propel", "opening",
        "shift", "slide", "rise", "tilt", "roll", "twist",
        "minw", "mind", "majw", "majd"]
ANGLES = {"buckle", "propel", "opening", "tilt", "roll", "twist",
          "inclin", "tip", "ax-bend", "tbend", "h-twi"}
BACKBONE = ("alpha", "beta", "gamma", "delta", "epsil", "zeta", "chi", "phase")
COLOURS = {"wt": "lightblue", "mutant": "firebrick", "mut": "firebrick"}
REP_STYLES = [("0.15", "-"), ("0.4", "--"), ("0.55", ":"), ("0.7", "-.")]
UNIT_LABEL = {"deg": "\u00b0", "A": "\u00c5"}


def is_circular(var):
    return var.startswith(BACKBONE)


def unit(var):
    return "deg" if (var in ANGLES or var.startswith(BACKBONE + ("amp",))) else "A"


# ----------------------------------------------------------------- reading
_shown = False


def load_ser(path):
    """Read one .ser file -> 1-D array of values (last column)."""
    global _shown
    try:
        df = pd.read_csv(path, sep=r"\s+", header=None, comment="#", on_bad_lines="skip")
    except pd.errors.EmptyDataError:
        return np.array([])
    df = df.apply(pd.to_numeric, errors="coerce").dropna(how="all")
    if df.empty:
        return np.array([])
    if not _shown:
        print(f"first series file {os.path.basename(path)}: {df.shape[0]} rows x {df.shape[1]} columns; using the last column as the value")
        print(df.head(3).to_string(index=False, header=False))
        _shown = True
    v = df.iloc[:, -1].to_numpy(dtype=float)
    return v[np.isfinite(v)]


def find_series(canal_dir, base):
    pat = re.compile(rf"^{re.escape(base)}-(\d+)_(.+)\.ser$")
    out = {}
    for f in os.listdir(canal_dir):
        m = pat.match(f)
        if m:
            out[(int(m.group(1)), m.group(2))] = os.path.join(canal_dir, f)
    return out


def read_sequence(lis):
    """Strand 1 sequence from the Curves+ .lis."""
    try:
        with open(lis) as fh:
            for line in fh:
                if re.search(r"Strand\s+1\s+has", line) and ":" in line:
                    return line.rsplit(":", 1)[1].strip()
    except OSError:
        pass
    return None


# -------------------------------------------------------------- statistics
def circ_stats(c, s, n):
    mean = float(np.rad2deg(np.arctan2(s, c)))
    R = min(np.hypot(c, s) / n, 1.0)
    sd = float(np.rad2deg(np.sqrt(-2.0 * np.log(R)))) if R > 0 else np.nan
    return {"mean": mean, "sd": sd}


def summarise(v, circ):
    n = v.size
    out = {"n": n, "min": float(v.min()), "max": float(v.max())}
    if circ:
        rad = np.deg2rad(v)
        c, s = float(np.cos(rad).sum()), float(np.sin(rad).sum())
        out.update(csum=c, ssum=s, sum=np.nan, sumsq=np.nan)
        out.update(circ_stats(c, s, n))
    else:
        s1, s2 = float(v.sum()), float((v ** 2).sum())
        mean = s1 / n
        sd = float(np.sqrt(max((s2 - n * mean * mean) / (n - 1), 0.0))) if n > 1 else np.nan
        out.update(sum=s1, sumsq=s2, csum=np.nan, ssum=np.nan, mean=mean, sd=sd)
    return out


def pool(g, circ):
    n = int(g["n"].sum())
    out = {"n": n, "min": g["min"].min(), "max": g["max"].max()}
    if circ:
        out.update(circ_stats(g["csum"].sum(), g["ssum"].sum(), n))
    else:
        m = g["sum"].sum() / n
        var = (g["sumsq"].sum() - n * m * m) / (n - 1) if n > 1 else np.nan
        out.update(mean=m, sd=float(np.sqrt(max(var, 0.0))) if n > 1 else np.nan)
    return out


# ----------------------------------------------------------------- plotting
def plot_base(level, title, core_data, colour, outpath):
    fig, axes = plt.subplots(4, 4, figsize=(16, 12))
    legend_done = False
    for ax, var in zip(axes.flat, CORE):
        d = core_data.get((var, level))
        if not d:
            ax.axis("off")
            continue
        allv = np.concatenate(list(d.values()))
        lo, hi = np.percentile(allv, [0.1, 99.9])
        if hi <= lo:
            lo, hi = lo - 0.5, hi + 0.5
        bins = np.linspace(lo, hi, 61)
        ax.hist(allv, bins=bins, density=True, color=colour, edgecolor="0.4", linewidth=0.3)
        for k, rep in enumerate(sorted(d)):
            c, ls = REP_STYLES[k % len(REP_STYLES)]
            ax.hist(d[rep], bins=bins, density=True, histtype="step",
                    color=c, linestyle=ls, linewidth=1.0, label=f"repeat {rep}")
        ax.set_title(f"{var} ({UNIT_LABEL[unit(var)]})", fontsize=10)
        ax.set_yticks([])
        if not legend_done:
            ax.legend(fontsize=7)
            legend_done = True
    fig.suptitle(title, fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(outpath, dpi=200)
    plt.close(fig)


def plot_overview(by_rep, pooled, levels, labels, seq, colour, title, outpath):
    fig, axes = plt.subplots(4, 4, figsize=(18, 13))
    for ax, var in zip(axes.flat, CORE):
        p = pooled[pooled.variable == var].sort_values("level")
        if p.empty:
            ax.axis("off")
            continue
        for lev in levels:
            if seq and lev <= len(seq) and seq[lev - 1] not in "ACGT":
                ax.axvspan(lev - 0.5, lev + 0.5, color="0.9", zorder=0)
        ax.fill_between(p.level, p["mean"] - p["sd"], p["mean"] + p["sd"], color=colour, alpha=0.5)
        ax.plot(p.level, p["mean"], "-o", color=colour, lw=2, ms=4, mec="0.3", mew=0.6)
        r = by_rep[by_rep.variable == var]
        ax.scatter(r.level, r["mean"], s=10, color="0.3", zorder=3)
        ax.set_title(f"{var} ({UNIT_LABEL[unit(var)]})", fontsize=10)
        ax.set_xticks(levels)
        ax.set_xticklabels(labels, rotation=90, fontsize=7)
    fig.suptitle(title, fontsize=14)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(outpath, dpi=200)
    plt.close(fig)


# --------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sys", required=True)
    ap.add_argument("--nrep", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--canal-out", default="")
    ap.add_argument("--condition", default="")
    a = ap.parse_args()

    if a.condition:
        colour = COLOURS.get(a.condition.lower())
        if colour is None:
            sys.exit(f"CONDITION must be WT or mutant, not '{a.condition}'")
    else:
        colour = "0.65"

    rows, core_data, reps, seq = [], {}, [], None
    for rep in range(1, a.nrep + 1):
        base = f"{a.sys}_{rep}"
        cdir = a.canal_out or f"{base}_canal"
        if not os.path.isdir(cdir):
            print(f"warning: no Canal folder {cdir}, skipping repeat {rep}")
            continue
        files = find_series(cdir, base)
        if not files:
            print(f"warning: no {base}-<level>_*.ser files in {cdir}, skipping repeat {rep}")
            continue
        reps.append(rep)
        if seq is None:
            seq = read_sequence(f"{base}.lis")
        for (level, var), path in sorted(files.items()):
            v = load_ser(path)
            if v.size == 0:
                continue
            rec = summarise(v, is_circular(var))
            rec.update(repeat=rep, level=level, variable=var)
            rows.append(rec)
            if var in CORE:
                core_data.setdefault((var, level), {})[rep] = v.astype(np.float32)
        print(f"repeat {rep}: read {len(files)} series files")

    if not rows:
        sys.exit("no Canal data found - has canal.sh been run?")

    by_rep = pd.DataFrame(rows)
    levels = sorted(by_rep.level.unique())

    def letter(lev):
        return seq[lev - 1] if seq and lev <= len(seq) else "?"

    def label(lev):
        return f"{letter(lev)}{lev}"

    present = list(by_rep.variable.unique())
    ordered = [v for v in CORE if v in present] + sorted(v for v in present if v not in CORE)

    pooled_rows = []
    for (level, var), g in by_rep.groupby(["level", "variable"]):
        p = pool(g, is_circular(var))
        p.update(level=level, variable=var)
        pooled_rows.append(p)
    pooled = pd.DataFrame(pooled_rows)

    os.makedirs(os.path.join(a.out, "per_base"), exist_ok=True)

    # CSV: one row per repeat / base / parameter
    long = by_rep.copy()
    long["system"] = a.sys
    long["base"] = long.level.map(letter)
    long["unit"] = long.variable.map(unit)
    long["vorder"] = long.variable.map({v: i for i, v in enumerate(ordered)})
    long = long.sort_values(["repeat", "level", "vorder"])
    long[["system", "repeat", "level", "base", "variable", "unit", "n", "mean", "sd", "min", "max"]].to_csv(
        os.path.join(a.out, f"{a.sys}_per_base_by_repeat.csv"), index=False)

    # CSV: one row per base, pooled over repeats
    wide = {"system": a.sys, "level": levels, "base": [letter(l) for l in levels], "n_repeats": len(reps)}
    wide = pd.DataFrame(wide)
    for var in ordered:
        pv = pooled[pooled.variable == var].set_index("level")
        wide[f"{var}_mean"] = wide.level.map(pv["mean"])
        wide[f"{var}_sd"] = wide.level.map(pv["sd"])
    wide.to_csv(os.path.join(a.out, f"{a.sys}_per_base.csv"), index=False)

    # figures
    for level in levels:
        tag = " (modified base)" if letter(level) not in "ACGT?" else ""
        plot_base(level, f"{a.sys} - base {label(level)}{tag}, repeats {reps}", core_data, colour,
                  os.path.join(a.out, "per_base", f"{a.sys}_level_{level:02d}_{letter(level)}.png"))
    plot_overview(by_rep, pooled, levels, [label(l) for l in levels], seq, colour,
                  f"{a.sys} - parameters along the strand (mean \u00b1 SD, repeats {reps})",
                  os.path.join(a.out, f"{a.sys}_strand_overview.png"))

    print(f"Wrote {len(levels)} per-base figures, the strand overview and 2 CSVs to {a.out}/")


if __name__ == "__main__":
    main()
