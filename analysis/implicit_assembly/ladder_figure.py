#!/usr/bin/env python3
"""Figure of the dt ladders: what the time step costs in accuracy per mesh size.

    python ladder_figure.py <tests root> [--out ladder.png]

Left: E_bend of the whole sheet at T = 1 relative to the smallest step of the same ladder (the
Euler overheating of the mesh-scale bending modes, Gamma_max dt / 2). Middle and right: the
noise-free (T -> 0) bud height and E_bend relative to the smallest step (the discretisation error
of the shape). Runs that blew up are drawn open at the top edge.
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

COLOURS = {5.0: "#2a78d6", 10.0: "#eb6834", 20.0: "#1baf7a"}
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e6e5e1"


def load(root):
    out = []
    for path in sorted(glob.glob(os.path.join(root, "[tz]_*", "reduced.npz"))):
        s = json.loads(str(np.load(path, allow_pickle=True)["summary"]))
        m = re.match(r"([tz])_L(\d+)_dt([\d.]+)_K(\d+)(?:_n(\d+))?", s["run"])
        if m.group(5):
            continue
        s["T"], s["L"], s["dt_name"] = m.group(1), float(m.group(2)), float(m.group(3))
        out.append(s)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root")
    parser.add_argument("--out", default=None)
    args = parser.parse_args()
    runs = load(args.root)
    plt.rcParams.update({
        "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb", "axes.edgecolor": GRID,
        "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
        "axes.spines.right": False, "font.size": 10, "legend.frameon": False})
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.8))
    panels = [("t", "E_bend_kT", "E_bend (T = 1) / E_bend at the smallest dt", 3.0),
              ("z", "bud", "bud height (T -> 0) / bud at the smallest dt", 2.0),
              ("z", "E_bend_kT", "E_bend (T -> 0) / E_bend at the smallest dt", 3.0)]
    for ax, (T, key, label, top) in zip(axes, panels):
        for L in sorted(COLOURS):
            rows = sorted((r for r in runs if r["T"] == T and r["L"] == L), key=lambda r: r["dt_name"])
            if not rows:
                continue
            ref = rows[0][key][0]
            dts = np.array([r["dt_name"] for r in rows])
            vals = np.array([r[key][0] / ref for r in rows])
            ok = np.array([r["finite"] and r["assembled_log"] == 109 and r[key][0] < 20 * abs(ref) for r in rows])
            ax.plot(dts[ok], vals[ok], "-o", color=COLOURS[L], lw=2, ms=7, label=f"lFace {L:g} nm")
            if (~ok).any():
                ax.plot(dts[~ok], np.full((~ok).sum(), top * 0.97), "o", mfc="none", mec=COLOURS[L], ms=8, mew=1.6)
            ax.annotate(f"{L:g}", (dts[ok][-1], vals[ok][-1]), xytext=(5, 0), textcoords="offset points",
                        color=COLOURS[L], fontsize=9, va="center")
        ax.axhspan(0.95, 1.05, color=GRID, alpha=0.5, lw=0)
        ax.set_xscale("log")
        ax.set_ylim(0.5 if key == "bud" else 0.8, top)
        ax.set_xlabel("time step (us)")
        ax.set_title(label, loc="left", color=INK, fontsize=10)
    axes[0].legend(loc="upper left")
    axes[0].text(0.02, 0.6, "open: blew up / diverged", transform=axes[0].transAxes, color=INK2, fontsize=8)
    fig.suptitle("dt ladders, 50 us, K = 1000, D lFace^2 = 25; band = +-5 %", x=0.01, ha="left", color=INK)
    fig.tight_layout()
    out = args.out or os.path.join(args.root, "ladder.png")
    fig.savefig(out, dpi=150)
    print("wrote", out)


if __name__ == "__main__":
    main()
