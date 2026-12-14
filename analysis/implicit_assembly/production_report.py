#!/usr/bin/env python3
"""Table and figures of the production runs from their reduced.npz files.

    python production_report.py <runs root> [--out <dir>] [--tail 0.3]

Writes <out>/production_table.md (per lFace and K: dt, substeps, steps/s, bud height above the far
field, lattice lift, E_bond, E_bend, lattice completeness, mesh health, finiteness, whether the run
was cut by the job's time fit), <out>/bud_height_vs_time.png (bud height against time, one panel
per lFace, one line per K), <out>/energies_vs_time.png (E_bond and E_bend against time) and
<out>/throughput.png (simulated microseconds per wall-clock hour per run).
"""

import argparse
import glob
import json
import os
import re

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

KT = 4.17
# Categorical slots of the reference palette (dataviz skill), fixed order by K.
COLOURS = {100.0: "#2a78d6", 1000.0: "#eb6834", 10000.0: "#1baf7a"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e6e5e1"


def style():
    plt.rcParams.update({
        "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb", "axes.edgecolor": GRID,
        "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
        "axes.spines.right": False, "font.size": 10, "legend.frameon": False,
    })


def load(root):
    runs = []
    paths = glob.glob(os.path.join(root, "p_*", "reduced.npz")) + glob.glob(os.path.join(root, "*", "p_*", "reduced.npz"))
    for path in sorted(paths):
        z = np.load(path, allow_pickle=True)
        s = json.loads(str(z["summary"]))
        s["run"] = os.path.basename(os.path.dirname(path))   # the reducer may have been run from inside the directory
        m = re.match(r"p_L(\d+)_K(\d+)(?:_s(\d+))?", s["run"])
        s["L"], s["K"], s["seed_tag"] = float(m.group(1)), float(m.group(2)), m.group(3)
        s["series"] = {k: z[k] for k in ("t", "bud", "rim", "lift", "E_bond", "E_lattice", "active", "cg", "sagitta")}
        s["E_bend"] = z["E_bend"]
        s["E_mesh"] = z["E_mesh"] if "E_mesh" in z.files else np.array([])
        s["frame_interval"] = int(z["frame_interval"])
        d = os.path.dirname(path)
        s["cut"] = open(os.path.join(d, "cut.txt")).read().strip() if os.path.exists(os.path.join(d, "cut.txt")) else ""
        s["maxIterations"] = int(re.search(r"maxIterations = (\d+)", open(os.path.join(d, "input.params")).read()).group(1))
        s["where"] = "Rockfish, 2 cpus" if glob.glob(os.path.join(d, "slurm-*.out")) else "Mac M5, 1 thread, shared"
        runs.append(s)
    return runs


def fmt(v, d=2):
    return "nan" if v is None or not np.isfinite(v) else f"{v:.{d}f}"


def table(runs, tail):
    lines = ["| lFace | K (pN/nm, pN nm) | seed | dt (us) | wall substeps | machine | steps/s | us per wall h | "
             "t reached (us) | bud above far field (nm) | cap above rim (nm) | rim above far field (nm) | lattice lift (nm) | E_bond (kT) | E_lattice (kT) | E_bend (kT) | "
             "assembled | min alt / lFace | edges / lFace | mesh transients | finite | status |",
             "|" + "---|" * 22]
    for r in sorted(runs, key=lambda r: (r["L"], r["K"], r["seed_tag"] or "")):
        done = r["finished"] and r["steps_done"] >= r["maxIterations"] - r["frame_interval"]
        status = ("finished" if done and not r["cut"] else
                  f"finished, cut to fit the limit ({r['cut'].split(':')[1].strip() if ':' in r['cut'] else r['cut']})" if done else
                  f"in progress / killed at {r['steps_done']} of {r['maxIterations']} steps")
        us_per_h = r["steps_per_s"] * r["dt"] * 3600 if np.isfinite(r["steps_per_s"]) else np.nan
        # Tail statistics over the last `tail` of the reached time.
        S = r["series"]
        mask = S["t"] >= (1 - tail) * S["t"][-1]
        bud = (np.nanmean(S["bud"][mask]), np.nanstd(S["bud"][mask]))
        lift = (np.nanmean(S["lift"][mask]), np.nanstd(S["lift"][mask]))
        cap = S["bud"] - S["rim"]
        capm = (np.nanmean(cap[mask]), np.nanstd(cap[mask]))
        rim = (np.nanmean(S["rim"][mask]), np.nanstd(S["rim"][mask]))
        eb = (np.nanmean(S["E_bond"][mask]) / KT, np.nanstd(S["E_bond"][mask]) / KT)
        el = (np.nanmean(S["E_lattice"][mask]) / KT, np.nanstd(S["E_lattice"][mask]) / KT)
        # Single-frame mesh-energy excursions (a vertex overshoot that recovers by the next frame).
        Em = r["E_mesh"]
        if Em.size:
            n_sp = int((Em > 3 * np.median(Em)).sum())
            transients = f"{n_sp} of {Em.size} frames (max {Em.max() / KT:.0f} kT)" if n_sp else "none"
        else:
            transients = "n/a"
        if r["E_bend"].size:
            Eb = r["E_bend"]
            eben = Eb[int((1 - tail) * (len(Eb) - 1)):] / KT
            ebend = f"{eben.mean():.0f} ± {eben.std():.0f}"
        else:
            ebend = "nan"
        lines.append(
            f"| {r['L']:g} | {r['K']:g} | {r['seed_tag'] or 1} | {r['dt']:g} | {r['substeps']} | {r['where']} | {fmt(r['steps_per_s'], 1)} | "
            f"{fmt(us_per_h, 0)} | {r['t_end_us']:.0f} | {fmt(bud[0])} ± {fmt(bud[1])} | {fmt(capm[0])} ± {fmt(capm[1])} | "
            f"{fmt(rim[0])} ± {fmt(rim[1])} | {fmt(lift[0])} ± {fmt(lift[1])} | "
            f"{fmt(eb[0], 1)} ± {fmt(eb[1], 1)} | {fmt(el[0], 1)} | {ebend} | {r['assembled_log'] or int(S['active'][-1])} of 109"
            f"{' (complete)' if r['complete'] else ''} | {fmt(r['min_altitude_over_lface'])} | "
            f"{fmt(r['edge_min_over_lface'])}-{fmt(r['edge_max_over_lface'])} | {transients} | {'yes' if r['finite'] else 'NO'} | {status} |")
    return "\n".join(lines)


def figures(runs, out):
    style()
    Ls = sorted({r["L"] for r in runs})
    fig, axes = plt.subplots(2, len(Ls), figsize=(4.4 * len(Ls), 6.6), sharey="row", sharex=True, squeeze=False)
    for j, L in enumerate(Ls):
        for r in sorted((r for r in runs if r["L"] == L), key=lambda r: (r["K"], r["seed_tag"] or "")):
            S = r["series"]
            kw = dict(color=COLOURS[r["K"]], lw=1.2, ls="-" if not r["seed_tag"] else "--")
            axes[0, j].plot(S["t"] / 1000.0, S["bud"], **kw,
                            label=f"K = {r['K']:g}" + (f" (seed {r['seed_tag']})" if r["seed_tag"] else ""))
            axes[1, j].plot(S["t"] / 1000.0, S["bud"] - S["rim"], **kw)
        axes[0, j].set_title(f"lFace = {L:g} nm", color=INK, loc="left")
        axes[1, j].set_xlabel("time (ms)")
    axes[0, 0].set_ylabel("bud above the far field (nm)")
    axes[1, 0].set_ylabel("cap above its own rim (nm)")
    axes[0, -1].legend(loc="upper left", fontsize=8)
    fig.suptitle("Bud height of the 109-mer (bonded lattice, implicit step)", x=0.01, ha="left", color=INK, fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "bud_height_vs_time.png"), dpi=150)

    fig, axes = plt.subplots(2, len(Ls), figsize=(4.2 * len(Ls), 6.4), sharex=True, squeeze=False)
    for j, L in enumerate(Ls):
        for r in sorted((r for r in runs if r["L"] == L), key=lambda r: r["K"]):
            S = r["series"]
            axes[0, j].plot(S["t"] / 1000.0, S["E_bond"] / KT, color=COLOURS[r["K"]], lw=1.4,
                            ls="-" if not r["seed_tag"] else "--", label=f"K = {r['K']:g}")
            if r["E_bend"].size:
                t = np.arange(len(r["E_bend"])) * r["frame_interval"] * r["dt"] / 1000.0
                axes[1, j].plot(t, r["E_bend"] / KT, color=COLOURS[r["K"]], lw=1.0, ls="-" if not r["seed_tag"] else "--")
        axes[0, j].set_title(f"lFace = {L:g} nm", color=INK, loc="left")
        axes[1, j].set_xlabel("time (ms)")
        # Single-frame transients (see the table) would set the scale: clip to the bulk of the series.
        for i, key in ((0, "E_bond"), (1, "E_bend")):
            vals = np.concatenate([(r["series"]["E_bond"] if key == "E_bond" else r["E_bend"]) / KT
                                   for r in runs if r["L"] == L and (key == "E_bond" or r["E_bend"].size)])
            axes[i, j].set_ylim(0, 1.3 * np.nanpercentile(vals, 99.5))
    axes[0, 0].set_ylabel("E_bond (kT)")
    axes[1, 0].set_ylabel("E_bend, whole sheet (kT)")
    axes[0, -1].legend(loc="lower right")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "energies_vs_time.png"), dpi=150)

    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    names, vals, cols = [], [], []
    for r in sorted(runs, key=lambda r: (r["L"], r["K"], r["seed_tag"] or "")):
        if not np.isfinite(r["steps_per_s"]):
            continue
        names.append(f"lFace {r['L']:g}, K {r['K']:g}" + (f", s{r['seed_tag']}" if r["seed_tag"] else ""))
        vals.append(r["steps_per_s"] * r["dt"] * 3600 / 1000.0)
        cols.append(COLOURS[r["K"]])
    y = np.arange(len(names))
    ax.barh(y, vals, color=cols, height=0.6)
    ax.set_yticks(y, names)
    ax.invert_yaxis()
    ax.set_xlabel("simulated time per wall-clock hour (ms / h)")
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "throughput.png"), dpi=150)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root")
    parser.add_argument("--out", default=None)
    parser.add_argument("--tail", type=float, default=0.3)
    args = parser.parse_args()
    out = args.out or args.root
    os.makedirs(out, exist_ok=True)
    runs = load(args.root)
    text = table(runs, args.tail)
    print(text)
    with open(os.path.join(out, "production_table.md"), "w") as handle:
        handle.write(text + "\n")
    if runs:
        figures(runs, out)


if __name__ == "__main__":
    main()
