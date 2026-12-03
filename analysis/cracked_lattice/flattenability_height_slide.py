#!/usr/bin/env python3
"""Slide figure: the height the lattice keeps on the membrane against its stiffness, by defect.

    python flattenability_height_slide.py <sample dir> <out.png> [--from-us 1500] [--lattices <dir>]

<sample dir> is the folder of make_sample.py (manifest.csv and the runs).  Plots the runs of the
stiffness axis: the full 156-monomer cap, intact, with the crack stopping three bonds short of
the rim, and with the crack through to the rim, each at every K run.

The height is that of the spherical cap fitted to the monomers (flattenability_slimed.py,
Pratt's fit) over the lattice's own arc radius s:  h = (1 - cos(s c)) / c, averaged over the
frames after --from-us, with the standard deviation over frames as the bar.  It is 10.1 nm
for the lattice as designed and 0 for a flat one.  The top-to-bottom extent of the monomers
is not used: thermal roughness alone gives it about 2 nm on a flat lattice.

One panel, Arial, large type, white background, for a slide.  Also writes <out>.pdf.
"""

import argparse
import csv
import os

import numpy as np

import flattenability_slimed as S

# Categorical slots 1-3 of the dataviz reference palette; validated as a set of three on white.
SERIES = [("intact", "Intact", "#2a78d6", "o"),
          ("partial", "Crack stops short of the rim", "#eb6834", "s"),
          ("cracked", "Crack through the rim", "#1baf7a", "^")]
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e4e3df"


def cap_height(curvature, arc):
    """Height of a spherical cap of signed curvature `curvature` and arc radius `arc`."""
    c = np.where(np.abs(curvature) > 1e-9, curvature, 1e-9)
    return (1 - np.cos(arc * c)) / c


def slide_figure(figsize=(9, 6.6)):
    """One white panel in the slide style: Arial 24 pt, heavy axes, horizontal grid only."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "Arial", "font.size": 24, "axes.linewidth": 1.6, "axes.edgecolor": INK,
                         "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "text.color": INK,
                         "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "mathtext.fontset": "custom",
                         "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
                         "xtick.major.width": 1.6, "ytick.major.width": 1.6, "xtick.major.size": 7, "ytick.major.size": 7})
    fig, ax = plt.subplots(figsize=figsize, facecolor="white")
    ax.set_facecolor("white")
    ax.grid(axis="y", color=GRID, lw=1.0)
    ax.set_axisbelow(True)
    return plt, fig, ax


def stiffness_axis(ax, ticks):
    """Logarithmic K axis labelled at the stiffnesses run."""
    from matplotlib.ticker import LogLocator, NullFormatter
    ax.set_xscale("log")
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{k:g}" for k in ticks])
    # unlabelled minor ticks at 40, 50, ... 900: they show that the axis is logarithmic, which the
    # near-even spacing of 30, 100, 300, 1000 alone does not
    ax.xaxis.set_minor_locator(LogLocator(base=10, subs=range(2, 10)))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.tick_params(axis="x", which="minor", length=4, width=1.2, color=INK)
    ax.tick_params(axis="y", which="minor", left=False)
    ax.set_xlim(ticks[0] / 1.25, ticks[-1] * 1.25)
    ax.set_xlabel("Lattice stiffness K (pN/nm or pN·nm)")


def save(fig, output):
    fig.tight_layout()
    fig.savefig(output, dpi=200, facecolor="white")
    fig.savefig(os.path.splitext(output)[0] + ".pdf", facecolor="white")
    print("wrote", output, "and .pdf")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("sample")
    p.add_argument("output")
    p.add_argument("--from-us", type=float, default=1500.0)
    p.add_argument("--lattices", default=None)
    a = p.parse_args()

    with open(os.path.join(a.sample, "manifest.csv")) as f:
        manifest = [row for row in csv.DictReader(f) if row["axis"] == "stiffness"]
    data, designed = {}, None
    for row in manifest:
        r = S.record(os.path.join(a.sample, row["run"]), a.from_us, a.lattices)
        tail = r["rows"][r["rows"][:, 0] >= a.from_us]
        h = cap_height(tail[:, 1], r["rim"])
        data.setdefault(row["lattice"], []).append((r["K"], h.mean(), h.std()))
        designed = float(cap_height(1.0 / r["R0"], r["rim"]))

    plt, fig, ax = slide_figure()
    from matplotlib.lines import Line2D

    ax.axhline(designed, color=MUTED, lw=1.6, ls=(0, (5, 4)), zorder=1)
    ax.text(26, designed + 0.22, f"as designed, {designed:.0f} nm", color=MUTED, fontsize=20, ha="left", va="bottom")
    handles = []
    for order, (key, label, colour, marker) in enumerate(SERIES):
        if key not in data:
            continue
        k, h, sd = np.array(sorted(data[key])).T
        style = dict(color=colour, marker=marker, ms=14, lw=3.2, mec="white", mew=2.0)
        # bars under every marker; the first series on top, so where the curves meet its marker
        # sits on the others'
        ax.errorbar(k, h, yerr=sd, fmt="none", ecolor=colour, elinewidth=2.2, capsize=5, capthick=2.2, zorder=2, clip_on=False)
        ax.plot(k, h, zorder=6 - order, clip_on=False, **style)
        handles.append(Line2D([], [], label=label, **style))        # legend without the error bars

    stiffness_axis(ax, sorted({k for rows in data.values() for k, _, _ in rows}))
    ax.set_ylim(0, 12)
    ax.set_yticks(range(0, 13, 2))
    ax.set_ylabel("Lattice height (nm)")
    ax.legend(handles=handles, loc="lower right", fontsize=20, frameon=False, handlelength=1.6, handletextpad=0.6,
              borderaxespad=0.3, labelspacing=0.45)
    save(fig, a.output)
    print(f"as designed {designed:.2f} nm")
    for key, label, _, _ in SERIES:
        for k, h, sd in sorted(data.get(key, [])):
            print(f"{label:30s} K {k:6g}: {h:5.2f} +- {sd:4.2f} nm")


if __name__ == "__main__":
    main()
