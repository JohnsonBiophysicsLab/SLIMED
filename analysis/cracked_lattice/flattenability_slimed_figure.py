#!/usr/bin/env python3
"""The SLIMED cross-check of the flattenability model in one figure.

    python flattenability_slimed_figure.py <out.png>
        --runs <run dir> ... [--from-us 1500]          # the local lFace 15 runs
        --sweep <run dir> ... [--sweep-from-us 10000]  # the lFace 20 lattice-sweep runs
        [--lattices <dir>]                             # lattice folders of runs copied from elsewhere

Left: the curvature the lattice keeps on the membrane, c / c0 (Pratt sphere fit), measured (tail
mean and standard deviation over frames) against the model of flattenability_slimed.py,
which uses the lattice file, the stiffnesses and the membrane's kc only.  Right: the opening
of the crack, measured against the free opening of the flattened bond network scaled by
1 - (c / c0)^2 of the measured curvature.  Colour is the lattice variant, marker shape the
run set; every point is labelled with its stiffness.
"""

import argparse

import numpy as np

import flattenability_slimed as S

# Categorical slots 1-3 of the dataviz reference palette (validated all-pairs as a set of three).
COLOUR = {"intact": "#2a78d6", "partial": "#eb6834", "cracked": "#1baf7a"}
LABEL = {"intact": "intact (429 bonds)", "partial": "crack stops 3 bonds short of the rim", "cracked": "crack to the rim (413 bonds)"}
INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"


def k_label(k):
    return {100.0: "K 100", 1000.0: "K 1000", 10000.0: r"K 10$^4$"}.get(k, f"K {k:g}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("output")
    p.add_argument("--lattices", default=None)
    p.add_argument("--runs", nargs="*", default=[])
    p.add_argument("--from-us", type=float, default=1500.0)
    p.add_argument("--sweep", nargs="*", default=[])
    p.add_argument("--sweep-from-us", type=float, default=10000.0)
    a = p.parse_args()
    recs = [dict(S.record(r, a.from_us, a.lattices), marker="o") for r in a.runs]
    recs += [dict(S.record(r, a.sweep_from_us, a.lattices), marker="s") for r in a.sweep]

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                         "ytick.color": MUTED, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.5, 5.4), facecolor=SURFACE)
    for axis in (ax, bx):
        axis.set_facecolor(SURFACE)
        axis.grid(color=GRID, lw=0.8)
        axis.set_axisbelow(True)
        axis.set_aspect("equal")

    # ---- left: curvature kept
    ax.plot([0, 1.05], [0, 1.05], color=MUTED, lw=1, ls=(0, (4, 3)))
    ax.text(0.515, 0.54, "measured = model", color=MUTED, fontsize=8.5, rotation=45, rotation_mode="anchor")
    # label offsets (points) chosen so that no label sits on a marker, an error bar or the diagonal
    offsets = {("intact", "o"): (9, -11), ("partial", "o"): (9, -11), ("cracked", "o"): (10, -12),
               ("cracked", "s", 100.0): (-92, 8), ("cracked", "s", 1000.0): (-50, 4), ("cracked", "s", 10000.0): (-46, 10)}
    text = {("cracked", "o", 100.0): "K 100, lFace 15", ("cracked", "s", 100.0): "K 100, lFace 20"}
    for r in recs:
        c = COLOUR[r["variant"]]
        ax.errorbar(r["x_model"], r["kept"], yerr=r["kept_std"], fmt=r["marker"], ms=8.5, color=c, mec=SURFACE, mew=1.6,
                    ecolor=c, elinewidth=1.4, capsize=3, zorder=3)
        off = offsets.get((r["variant"], r["marker"], r["K"]), offsets.get((r["variant"], r["marker"]), (9, -11)))
        ax.annotate(text.get((r["variant"], r["marker"], r["K"]), k_label(r["K"])), (r["x_model"], r["kept"]), xytext=off, textcoords="offset points", fontsize=9, color=INK)
    ax.set_xlim(0.2, 1.04); ax.set_ylim(0.2, 1.04)
    ax.set_xlabel(r"model  $c/c_0$   (lattice file, $K$ and membrane $k_c$ only; nothing fitted)")
    ax.set_ylabel(r"measured  $c/c_0$  (sphere fit, time average)")
    ax.set_title("Curvature the lattice keeps on the membrane", fontsize=11, loc="left", color=INK)

    # ---- right: crack opening
    top = 15.0
    bx.plot([0, top], [0, top], color=MUTED, lw=1, ls=(0, (4, 3)))
    bx.text(7.6, 8.05, "measured = expected", color=MUTED, fontsize=8.5, rotation=45, rotation_mode="anchor")
    cr = [r for r in recs if r["variant"] == "cracked"]
    c = COLOUR["cracked"]
    for r in cr:
        m, s = r["mean"], r["std"]
        bx.errorbar(r["gap_expected"][0], m[3], yerr=s[3], fmt=r["marker"], ms=8.5, color=c, mec=SURFACE, mew=1.6,
                    ecolor=c, elinewidth=1.4, capsize=3, zorder=3)
        bx.plot(r["gap_expected"][1], m[4], r["marker"], ms=8.5, mfc=SURFACE, mec=c, mew=2.0, zorder=3)
    # one label per run, beside its "widest" marker (the two K 100 runs sit close: label them apart)
    place = {("o", 100.0): (-98, 9, "K 100, lFace 15"), ("s", 100.0): (-100, -3, "K 100, lFace 20"),
             ("s", 1000.0): (10, -4, "K 1000"), ("s", 10000.0): (10, -6, r"K 10$^4$")}
    for r in cr:
        dx, dy, text = place.get((r["marker"], r["K"]), (10, -4, k_label(r["K"])))
        bx.annotate(text, (r["gap_expected"][1], r["mean"][4]), xytext=(dx, dy), textcoords="offset points", fontsize=9, color=INK)
    bx.set_xlim(0, top); bx.set_ylim(0, top)
    bx.set_xlabel(r"expected opening (nm):  flattened-network opening $\times\ [1-(c/c_0)^2]$")
    bx.set_ylabel("measured opening across the broken bonds (nm)")
    bx.set_title("Opening of the crack (cracked lattice only)", fontsize=11, loc="left", color=INK)

    variant_handles = [Line2D([], [], marker="o", ls="", ms=8, color=COLOUR[v], mec=SURFACE, mew=1.2, label=LABEL[v])
                       for v in ("intact", "partial", "cracked") if any(r["variant"] == v for r in recs)]
    set_handles = [Line2D([], [], marker="o", ls="", ms=7.5, color=MUTED, mec=SURFACE, label="lFace 15, 6 ms (this section)"),
                   Line2D([], [], marker="s", ls="", ms=7.5, color=MUTED, mec=SURFACE, label="lFace 20 sweep (section 11.3)")]
    ax.legend(handles=variant_handles + set_handles, loc="upper left", fontsize=8.5, frameon=False, labelcolor=INK,
              handletextpad=0.4, borderaxespad=0.2)
    bx.legend(handles=[Line2D([], [], marker="o", ls="", ms=8, color=c, mec=SURFACE, mew=1.2, label="mean over the 16 broken bonds"),
                       Line2D([], [], marker="o", ls="", ms=8, mfc=SURFACE, mec=c, mew=2.0, label="widest (at the rim)")],
              loc="upper left", fontsize=8.5, frameon=False, labelcolor=INK, handletextpad=0.4, borderaxespad=0.2)
    fig.tight_layout(w_pad=3.0)
    fig.savefig(a.output, dpi=150, facecolor=SURFACE)
    print("wrote", a.output)
    for r in recs:
        print(f"{r['name']:16s} {r['variant']:8s} K {r['K']:g} lFace {r['lface']:g}: c/c0 {r['kept']:.3f} +- {r['kept_std']:.3f} (model {r['x_model']:.3f})"
              + (f"; opening {r['mean'][3]:.2f} / {r['mean'][4]:.2f} (expected {r['gap_expected'][0]:.2f} / {r['gap_expected'][1]:.2f})" if r["variant"] == "cracked" else ""))


if __name__ == "__main__":
    main()
