#!/usr/bin/env python3
"""The frame tension is mesh-dependent: sigma against lFace, measured and predicted.

    python tension_figure.py [--out figures/frame_tension_vs_lface.png]

Measured: sigma = K_A (A - A0) / A0 from the global-area energy, E_Area = K_A/2 (A - A0)^2 / A0,
A0 = 300^2 (the flat area the constraint is referenced to), averaged over the second half of each
50 us ladder run (K = 1000, T = 1, chosen dt) and over the last quarter of each 40 ms production
run (every K and seed). Predicted: the constraint holds the thermal area excess of the modes the
mesh resolves, alpha = (kT / 8 pi kc) ln((kc q_max^2 + sigma) / (kc q_min^2 + sigma))
(Thermal_tension_bending.md), solved self-consistently with sigma = K_A alpha, q_min = 2 pi / L
and q_max = sqrt(4 pi / a_v) with a_v = (sqrt 3 / 2) lFace^2 the area per vertex.
"""
import argparse
import csv
import glob
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.ticker
import matplotlib.pyplot as plt  # noqa: E402

KT, KC, KA, L = 4.17, 83.4, 250.0, 300.0
RUNS = os.path.expanduser("~/slimed_runs/implicit_assembly")
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e6e5e1"
C_LADDER, C_LONG, C_PRED = "#eb6834", "#2a78d6", "#52514e"


def sigma_of(path, tail):
    with open(path) as f:
        rd = csv.reader(f)
        hdr = [h.strip() for h in next(rd)]
        rows = np.array([[float(x) for x in r[:len(hdr)]] for r in rd if len(r) >= len(hdr)])
    E = rows[int((1 - tail) * len(rows)):, hdr.index("E_Area")]
    return KA * np.sqrt(2 * E / (KA * L ** 2))   # per-step sigma series


def predicted(lface):
    qmin = 2 * np.pi / L
    qmax = np.sqrt(4 * np.pi / (np.sqrt(3) / 2 * lface ** 2))
    s = 0.5
    for _ in range(200):
        s = KA * KT / (8 * np.pi * KC) * np.log((KC * qmax ** 2 + s) / (KC * qmin ** 2 + s))
    return s


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures", "frame_tension_vs_lface.png"))
    args = parser.parse_args()

    ladder = {}
    for lface, name in ((5, "t_L5_dt0.005_K1000"), (10, "t_L10_dt0.02_K1000"), (20, "t_L20_dt0.04_K1000")):
        s = sigma_of(os.path.join(RUNS, "tests", name, "EnergyForce.csv"), 0.5)
        ladder[lface] = (s.mean(), s.std())
    long = {}
    for path in sorted(glob.glob(os.path.join(RUNS, "production_long", "L*", "p_*", "EnergyForce.csv"))):
        lface = int(os.path.basename(os.path.dirname(path)).split("_")[1][1:])
        s = sigma_of(path, 0.25)
        long.setdefault(lface, []).append((s.mean(), s.std()))
    for lface, vals in sorted(long.items()):
        print(f"lFace {lface}: long runs sigma = " + ", ".join(f"{m:.3f}" for m, _ in vals) + f"  (ladder {ladder[lface][0]:.3f}, predicted {predicted(lface):.3f})")

    plt.rcParams.update({
        "figure.facecolor": "#fcfcfb", "axes.facecolor": "#fcfcfb", "axes.edgecolor": GRID,
        "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
        "axes.spines.right": False, "font.size": 10, "legend.frameon": False})
    fig, ax = plt.subplots(figsize=(7.0, 4.8))
    lf = np.geomspace(2.5, 40, 100)
    ax.plot(lf, [predicted(x) for x in lf], color=C_PRED, lw=1.8, ls="--",
            label="continuum estimate: alpha = kT/(8 pi kc) ln((kc q_max^2 + sigma)/(kc q_min^2 + sigma)),\nsigma = K_A alpha, q_max from the area per vertex")
    xs = sorted(ladder)
    ax.errorbar(xs, [ladder[x][0] for x in xs], yerr=[ladder[x][1] for x in xs], fmt="o", color=C_LADDER,
                ms=8, capsize=3, lw=1.5, label="ladder runs, 50 us, K = 1000")
    for lface, vals in long.items():
        m = np.array([v[0] for v in vals])
        ax.errorbar([lface] * len(m), m, yerr=[v[1] for v in vals], fmt="s", color=C_LONG, ms=7, capsize=3,
                    lw=1.2, alpha=0.9, label="40 ms runs, every K and seed" if lface == min(long) else None)
    for x in xs:
        ax.annotate(f"{ladder[x][0]:.2f}", (x, ladder[x][0]), xytext=(8, 4), textcoords="offset points",
                    color=C_LADDER, fontsize=9)
    for lface, vals in long.items():
        m = np.mean([v[0] for v in vals])
        ax.annotate(f"{m:.2f}", (lface, m), xytext=(8, -12), textcoords="offset points", color=C_LONG, fontsize=9)
    ax.set_xscale("log")
    ax.set_xticks([2.5, 5, 10, 20, 40], ["2.5", "5", "10", "20", "40"])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel("mesh size lFace (nm)")
    ax.set_ylabel("frame tension sigma (pN/nm)")
    ax.set_ylim(0, 2.9)
    ax.set_title("The frame tension is mesh-dependent\n300 nm clamped sheet, kc 83.4, K_A 250 referenced to the flat area, T = 1",
                 loc="left", color=INK, fontsize=10)
    ax.text(0.98, 0.66, "sigma = K_A (A - A0) / A0 from E_Area: the constraint holds the thermal area\n"
            "excess of the undulations the mesh resolves, so the coarser sheet is less tense.\n"
            "Measured excess is worth ~760 / 27 / 2 modes at lFace 5 / 10 / 20\n"
            "(the continuum count of resolved modes is 1040 / 260 / 65).",
            transform=ax.transAxes, va="top", ha="right", color=INK2, fontsize=8)
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(args.out, dpi=150)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
