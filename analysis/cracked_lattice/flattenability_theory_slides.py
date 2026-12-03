#!/usr/bin/env python3
"""Slide figures: the flattenability sample against the model, one panel per file.

    python flattenability_theory_slides.py <sample dir> <out dir> [--from-us 1500]

The three panels of flattenability_sample_figure.py (docs/protein_assembly.md 12.5) redrawn in
the style of flattenability_height_slide.py: Arial, large type, white background, a .png and a
.pdf each.  Points are the runs (time average after --from-us, bar = standard deviation over
frames), lines the model of flattenability_slimed.py with the sheet's measured frame tension.

  theory_stiffness.png         c/c0 against K: intact, crack stopping short of the rim, crack
                               through the rim; the model evaluated continuously in K
  theory_stiffness_height.png  the same in nm (height of the fitted cap), on the axes of
                               lattice_height_vs_K.png
  theory_crack_state.png       the eight crack states of the full cap at K = 100 against the
                               lattice's network flattening energy relative to intact; the line
                               is the model as that energy varies
  theory_cap_size.png          c/c0 against the arc radius of the cap, intact and cracked,
                               K = 100 and 300; lines join the model's values at the four sizes
                               (points set 0.18 nm left, intact, or right, cracked, of their size
                               so that coincident ones both show)

Left out, to keep the slides simple: the model without tension (dotted in the document's figure)
and the lFace 20 sweep runs.
"""

import argparse
import csv
import os

import numpy as np

import flattenability_height_slide as H
import flattenability_slimed as S

BLUE, ORANGE, GREEN = (s[2] for s in H.SERIES)
MARK = {BLUE: "o", ORANGE: "s", GREEN: "^"}
GROUP = {"intact": BLUE, "partial": ORANGE, "short8": ORANGE, "tie1": ORANGE, "slit16": ORANGE,
         "cracked": GREEN, "two_cracks": GREEN, "radial3": GREEN}
INK, MUTED = H.INK, H.MUTED
LEGEND = dict(fontsize=20, frameon=False, handlelength=1.6, handletextpad=0.6, borderaxespad=0.3, labelspacing=0.45)
KEPT = r"Curvature kept, $c/c_0$"
DODGE = 0.18          # nm, cap-size panel


def colour(lattice):
    return GROUP.get(lattice, BLUE if lattice.endswith("intact") else GREEN)


def points(ax, x, y, sd, c, filled=True, zorder=4):
    """Runs: bars under the markers, a white ring round a filled marker."""
    ax.errorbar(x, y, yerr=sd, fmt="none", ecolor=c, elinewidth=2.2, capsize=5, capthick=2.2, zorder=2, clip_on=False)
    ax.plot(x, y, ls="", marker=MARK[c], ms=14, color=c, mfc=c if filled else "white", mec="white" if filled else c,
            mew=2.0 if filled else 2.6, zorder=zorder, clip_on=False)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("sample")
    p.add_argument("outdir")
    p.add_argument("--from-us", type=float, default=1500.0)
    a = p.parse_args()
    lattices = os.path.join(a.sample, "lattices")
    with open(os.path.join(a.sample, "manifest.csv")) as handle:
        manifest = list(csv.DictReader(handle))
    recs = [dict(S.record(os.path.join(a.sample, row["run"]), a.from_us, lattices), axis=row["axis"]) for row in manifest]
    tension = S.sheet_tension(recs)
    kc = recs[0]["kc"]
    os.makedirs(a.outdir, exist_ok=True)

    def ctx(name):
        return S.lattice_context(os.path.join(lattices, name))

    def model(name, K, e_flat=None):
        c = ctx(name)
        return S.predict(c["e_flat"] if e_flat is None else e_flat, K, K, kc, c["area"], 1.0 / c["lat"].R, tension)[0]

    from matplotlib.lines import Line2D

    def marker_handle(c, label, filled=True, **kw):
        return Line2D([], [], ls=kw.pop("ls", ""), marker=MARK.get(c, "o"), ms=14, color=c, mfc=c if filled else "white",
                      mec="white" if filled else c, mew=2.0 if filled else 2.6, label=label, **kw)

    theory = Line2D([], [], color=MUTED, lw=3.2, label="Theory")

    # ---- stiffness, as c/c0 and as a height
    stiff = [r for r in recs if r["axis"] == "stiffness"]
    ticks = sorted({r["K"] for r in stiff})
    Ks = np.logspace(np.log10(ticks[0] / 1.25), np.log10(ticks[-1] * 1.25), 90)
    full = ctx("intact")
    arc, c0 = full["lat"].rim, 1.0 / full["lat"].R
    for height in (False, True):
        plt, fig, ax = H.slide_figure()
        handles = []
        for order, (key, label, c, _) in enumerate(H.SERIES):
            x = np.array([model(key, K) for K in Ks])
            ax.plot(Ks, H.cap_height(x * c0, arc) if height else x, color=c, lw=3.2, zorder=3)
            for r in (r for r in stiff if r["lattice"] == key):
                tail = r["rows"][r["rows"][:, 0] >= a.from_us]
                y = H.cap_height(tail[:, 1], arc) if height else r["R0"] * tail[:, 1]
                points(ax, r["K"], y.mean(), y.std(), c, zorder=7 - order)
            handles.append(marker_handle(c, label))
        H.stiffness_axis(ax, ticks)
        if height:
            designed = float(H.cap_height(c0, arc))
            ax.axhline(designed, color=MUTED, lw=1.6, ls=(0, (5, 4)), zorder=1)
            ax.text(26, designed + 0.22, f"as designed, {designed:.0f} nm", color=MUTED, fontsize=20, ha="left", va="bottom")
            ax.set_ylim(0, 12)
            ax.set_yticks(range(0, 13, 2))
            ax.set_ylabel("Lattice height (nm)")
        else:
            ax.set_ylim(0, 1.05)
            ax.set_ylabel(KEPT)
        ax.legend(handles=handles + [theory], loc="lower right", **LEGEND)
        H.save(fig, os.path.join(a.outdir, "theory_stiffness_height.png" if height else "theory_stiffness.png"))
        plt.close(fig)

    # ---- crack state at K = 100 on the full cap
    plt, fig, ax = H.slide_figure()
    e0 = full["e_flat"]
    es = np.linspace(0, 1.06, 60)
    ax.plot(es, [model("intact", 100.0, e * e0) for e in es], color=MUTED, lw=3.2, zorder=3)
    state = {r["lattice"]: r for r in recs if r["K"] == 100.0 and r["monomers"] == full["monomers"]}
    for name, r in state.items():
        points(ax, r["e_flat"] / e0, r["kept"], r["kept_std"], colour(name))
    # the closed-loop lattices sit close together: their names go in the empty corner above the
    # line, ordered so that the leaders do not cross
    listed = [("short8", "Half-length crack"), ("partial", "Stops 3 bonds short"), ("tie1", "One bond left at the rim"),
              ("slit16", "Internal slit")]
    for i, (name, text) in enumerate(listed):
        r = state[name]
        ax.annotate(text, (r["e_flat"] / e0, r["kept"]), xytext=(0.52, 0.985 - 0.085 * i), textcoords="data", fontsize=19,
                    ha="right", va="center", color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=1.2, shrinkA=4, shrinkB=9, relpos=(1.0, 0.5)))
    # the rim-cracked ones: two beside their points, the third (under the second) below, with a leader
    beside = {"cracked": ("One crack", (14, -2), None), "two_cracks": ("Two cracks", (14, -14), None),
              "radial3": ("Three radial cuts", (0.075, 0.055), (0.0, 1.0))}
    for name, (text, off, relpos) in beside.items():
        r = state[name]
        ax.annotate(text, (r["e_flat"] / e0, r["kept"] - (r["kept_std"] if relpos else 0)), xytext=off,
                    textcoords="data" if relpos else "offset points", fontsize=19, ha="left", va="center", color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=1.2, shrinkA=2, shrinkB=5, relpos=relpos) if relpos else None)
    ax.set_xlim(-0.03, 1.08)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Network flattening energy / intact")
    ax.set_ylabel(KEPT)
    legend = ax.legend(handles=[marker_handle(BLUE, "Intact"), marker_handle(ORANGE, "Crack ends inside the lattice"),
                                marker_handle(GREEN, "Crack reaches the rim"), theory],
                       loc="lower right", title="K = 100", title_fontsize=20, alignment="left", **LEGEND)
    legend.get_title().set_color(MUTED)
    H.save(fig, os.path.join(a.outdir, "theory_crack_state.png"))
    plt.close(fig)

    # ---- cap size
    plt, fig, ax = H.slide_figure()
    sizes = {}
    for row in manifest:
        if row["axis"] == "size" or row["lattice"] in ("intact", "cracked"):
            kind = "intact" if row["lattice"].endswith("intact") else "cracked"
            sizes.setdefault(kind, {})[float(row["rim_nm"])] = row["lattice"]
    dash = (0, (4, 2.5))
    for kind, c in (("intact", BLUE), ("cracked", GREEN)):
        rims = sorted(sizes[kind])
        for K, ls in ((100.0, "-"), (300.0, dash)):
            ax.plot(rims, [model(sizes[kind][rim], K) for rim in rims], color=c, lw=3.2, ls=ls, zorder=3)
    for r in recs:
        if (r["axis"] == "size" or r["lattice"] in ("intact", "cracked")) and r["K"] in (100.0, 300.0):
            # intact and cracked points are drawn 0.18 nm either side of their size: at 28 nm an intact
            # K = 100 point and a cracked K = 300 one have the same value
            intact = r["lattice"].endswith("intact")
            points(ax, r["rim"] + (-DODGE if intact else DODGE), r["kept"], r["kept_std"], colour(r["lattice"]),
                   filled=r["K"] == 100.0, zorder=5 if r["K"] == 100.0 else 4)
    ax.set_xlim(18, 34)
    ax.set_xticks(range(18, 35, 4))
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Arc radius of the cap (nm)")
    ax.set_ylabel(KEPT)
    ax.legend(handles=[marker_handle(BLUE, "Intact"), marker_handle(GREEN, "Crack through the rim"),
                       marker_handle(MUTED, "K = 100", ls="-", lw=3.2), marker_handle(MUTED, "K = 300", filled=False, ls=dash, lw=3.2)],
              loc="lower center", ncol=2, columnspacing=1.6, **dict(LEGEND, handlelength=2.6))
    ax.text(0.0, 1.02, "points: simulation   lines: theory", transform=ax.transAxes, fontsize=19, color=MUTED, ha="left", va="bottom")
    H.save(fig, os.path.join(a.outdir, "theory_cap_size.png"))
    plt.close(fig)


if __name__ == "__main__":
    main()
