#!/usr/bin/env python3
"""Slide figures: the flattenability sample against the largest-inscribed-circle rule.

    python flattenability_circle_rule_slides.py <sample dir> <out dir> [--rule disc|area] [--from-us 1500]
                                                [--lattice-energy full|beff]

The rule replaces the network flattening energy of flattenability_theory_slides.py by that of
the largest circle that fits in the lattice's footprint without crossing a free edge (rim or
crack), of diameter W, read off the footprint mask of flattenability.py (0.25 nm grid, edge
flattenability.EDGE_OFFSET, 1.4 nm, outside the outermost nodes):

    disc   Psi = pi W^4 W^2 / 12288        the circle alone; the rest of the lattice costs nothing
    area   Psi = A W^4 / 3072              the whole footprint, of area A, as stiff per area as the circle

and e_flat = Y c0^4 Psi / 2 with Y the 2D Young modulus of the intact network.  Everything
else in the model is unchanged (bare bending 0.433 K, membrane bending, frame tension).

--lattice-energy beff replaces the lattice's two terms by the single one they reduce to near the
designed curvature, 2 B_eff A (c - c0)^2 with B_eff = B + Y c0^2 Psi / A, in every line of every
figure; the files get the suffix _beff.

  circle_<rule>_stiffness_height.png  lattice height against K: thick lines the rule, thin lines
                                      the bond-network theory, points the runs.  The rule gives
                                      one line for both cracked lattices (the same circle).
  circle_<rule>_only_stiffness_height.png  the same without the bond-network lines and the note
  circle_<rule>_crack_state.png       the eight crack states at K = 100 on the axes of
                                      theory_crack_state.png: the rule's prediction for each
                                      lattice is a black bar, joined to its run.
"""

import argparse
import csv
import os

import numpy as np
from scipy import ndimage

import flattenability as F
import flattenability_height_slide as H
import flattenability_slimed as S
import flattenability_theory_slides as T

INK, MUTED = H.INK, H.MUTED
BLUE, ORANGE, GREEN = T.BLUE, T.ORANGE, T.GREEN


def circle(ctx, h=0.25):
    """Diameter of the largest inscribed circle and the area of the footprint mask."""
    lat = ctx["lat"]
    mask, _, h = F.rasterize(lat, lat.given_broken, h)
    return 2.0 * ndimage.distance_transform_edt(mask).max() * h, mask.sum() * h * h


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("sample")
    p.add_argument("outdir")
    p.add_argument("--rule", choices=("disc", "area"), default="disc")
    p.add_argument("--from-us", type=float, default=1500.0)
    p.add_argument("--lattice-energy", choices=("full", "beff"), default="full")
    a = p.parse_args()
    harmonic = a.lattice_energy == "beff"
    suffix = "_beff" if harmonic else ""
    lattices = os.path.join(a.sample, "lattices")
    with open(os.path.join(a.sample, "manifest.csv")) as handle:
        manifest = list(csv.DictReader(handle))
    recs = [dict(S.record(os.path.join(a.sample, row["run"]), a.from_us, lattices), axis=row["axis"]) for row in manifest]
    tension = S.sheet_tension(recs)
    kc = recs[0]["kc"]
    os.makedirs(a.outdir, exist_ok=True)

    def ctx(name):
        return S.lattice_context(os.path.join(lattices, name))

    full = ctx("intact")
    young = F.network_modulus(full["lat"])[0]
    arc, c0 = full["lat"].rim, 1.0 / full["lat"].R

    def rule_energy(name):
        width, area = circle(ctx(name))
        psi = np.pi * width ** 6 / 12288.0 if a.rule == "disc" else area * width ** 4 / 3072.0
        return young * c0 ** 4 * psi / 2.0, width

    def model(name, K, e_flat):
        c = ctx(name)
        return S.predict(e_flat, K, K, kc, c["area"], 1.0 / c["lat"].R, tension, harmonic)[0]

    from matplotlib.lines import Line2D
    label = "Largest circle" if a.rule == "disc" else "Largest circle, whole area"
    theory = f"Theory, {label.lower()}" + (r", $\mathregular{B_{eff}}$ only" if harmonic else "")

    # ---- height against stiffness
    stiff = [r for r in recs if r["axis"] == "stiffness"]
    ticks = sorted({r["K"] for r in stiff})
    Ks = np.logspace(np.log10(ticks[0] / 1.25), np.log10(ticks[-1] * 1.25), 90)
    for only in (False, True):         # with the bond-network theory as thin lines, or the rule alone
        plt, fig, ax = H.slide_figure()
        handles = []
        width = 3.2 if only else 4.2
        for order, (key, text, c, _) in enumerate(H.SERIES):
            if not only:
                net = np.array([model(key, K, ctx(key)["e_flat"]) for K in Ks])
                ax.plot(Ks, H.cap_height(net * c0, arc), color=c, lw=1.6, zorder=3)
            e_rule = rule_energy(key)[0]
            rule = np.array([model(key, K, e_rule) for K in Ks])
            # the two cracked lattices have the same circle, so the same line: drawn in alternating colours
            ax.plot(Ks, H.cap_height(rule * c0, arc), color=c, lw=width, zorder=4.5 if key == "partial" else 4,
                    ls=(0, (3.2, 3.2)) if key == "partial" else "-", dash_capstyle="butt")
            for r in (r for r in stiff if r["lattice"] == key):
                tail = r["rows"][r["rows"][:, 0] >= a.from_us]
                y = H.cap_height(tail[:, 1], arc)
                T.points(ax, r["K"], y.mean(), y.std(), c, zorder=8 - order)
            handles.append(Line2D([], [], ls="", marker=T.MARK[c], ms=14, color=c, mec="white", mew=2.0, label=text))
        H.stiffness_axis(ax, ticks)
        designed = float(H.cap_height(c0, arc))
        ax.axhline(designed, color=MUTED, lw=1.6, ls=(0, (5, 4)), zorder=1)
        ax.text(26, designed + 0.22, f"as designed, {designed:.0f} nm", color=MUTED, fontsize=20, ha="left", va="bottom")
        ax.set_ylim(0, 12)
        ax.set_yticks(range(0, 13, 2))
        ax.set_ylabel("Lattice height (nm)")
        if only:
            handles.append(Line2D([], [], color=MUTED, lw=width, label=theory))
        else:
            ax.text(0.0, 1.02, f"thick lines: {label.lower()}   thin lines: bond network", transform=ax.transAxes, fontsize=19,
                    color=MUTED, ha="left", va="bottom")
        ax.legend(handles=handles, loc="lower right", **dict(T.LEGEND, fontsize=19, labelspacing=0.3, borderaxespad=0.15))
        H.save(fig, os.path.join(a.outdir, f"circle_{a.rule}{'_only' if only else ''}_stiffness_height{suffix}.png"))
        plt.close(fig)

    # ---- crack state at K = 100: the rule's prediction for each lattice against its run
    plt, fig, ax = H.slide_figure()
    e0 = full["e_flat"]
    es = np.linspace(0, 1.06, 60)
    ax.plot(es, [model("intact", 100.0, e * e0) for e in es], color=MUTED, lw=1.6, zorder=3)
    state = {r["lattice"]: r for r in recs if r["K"] == 100.0 and r["monomers"] == full["monomers"]}
    print(f"rule {a.rule}; Y = {young:.3f} k; lattice energy {a.lattice_energy}")
    if harmonic:
        for key, _, _, _ in H.SERIES:
            c = ctx(key)
            print(f"  B_eff / K  {key:10s} {0.433 + 2 * rule_energy(key)[0] * c['lat'].R ** 2 / c['area']:.3f} nm^2")
    print(f"{'lattice':12s}  W (nm)  e_rule  e_net  rule/net   c/c0: rule  network  run")
    for name, r in state.items():
        e_rule, width = rule_energy(name)
        x, y = r["e_flat"] / e0, model(name, 100.0, e_rule)
        print(f"{name:12s} {width:7.1f} {e_rule:7.3f} {r['e_flat']:6.3f} {e_rule / r['e_flat']:8.3f} {y:12.3f} "
              f"{model(name, 100.0, r['e_flat']):8.3f} {r['kept']:5.3f}")
        ax.plot([x, x], [y, r["kept"]], color=MUTED, lw=1.2, zorder=2)
        ax.plot(x, y, ls="", marker="_", ms=26, mew=4.0, color=INK, zorder=6)
        T.points(ax, x, r["kept"], r["kept_std"], T.colour(name), zorder=5)
    listed = [("short8", "Half-length crack"), ("partial", "Stops 3 bonds short"), ("tie1", "One bond left at the rim"),
              ("slit16", "Internal slit")]
    for i, (name, text) in enumerate(listed):
        r = state[name]
        ax.annotate(text, (r["e_flat"] / e0, r["kept"]), xytext=(0.52, 0.985 - 0.085 * i), textcoords="data", fontsize=19,
                    ha="right", va="center", color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=1.2, shrinkA=4, shrinkB=9, relpos=(1.0, 0.5)))
    for name, text, off in (("cracked", "One crack", (0.035, -0.05)), ("two_cracks", "Two cracks", (0.035, -0.035)),
                            ("radial3", "Three radial cuts", (0.02, -0.125))):
        r = state[name]
        ax.annotate(text, (r["e_flat"] / e0, r["kept"]), xytext=(r["e_flat"] / e0 + off[0], r["kept"] + off[1]),
                    textcoords="data", fontsize=19, ha="left", va="center", color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=1.2, shrinkA=2, shrinkB=9, relpos=(0.0, 0.5))
                    if name == "radial3" else None)
    ax.set_xlim(-0.03, 1.08)
    ax.set_ylim(0, 1.05)
    ax.set_xlabel("Network flattening energy / intact")
    ax.set_ylabel(T.KEPT)
    ax.legend(handles=[Line2D([], [], ls="", marker="o", ms=14, color=MUTED, mec="white", mew=2.0, label="Simulation"),
                                Line2D([], [], ls="", marker="_", ms=26, mew=4.0, color=INK, label=label),
                                Line2D([], [], color=MUTED, lw=1.6, label="Bond network")],
                       loc="lower right", **dict(T.LEGEND, labelspacing=0.3, borderaxespad=0.15))
    ax.text(0.0, 1.02, "K = 100", transform=ax.transAxes, fontsize=19, color=MUTED, ha="left", va="bottom")
    H.save(fig, os.path.join(a.outdir, f"circle_{a.rule}_crack_state{suffix}.png"))
    plt.close(fig)

    # the stiffness series in numbers
    print(f"\n{'lattice':10s} {'K':>6s}  height (nm): rule  network  run")
    for key, _, _, _ in H.SERIES:
        e_rule = rule_energy(key)[0]
        for r in sorted((r for r in stiff if r["lattice"] == key), key=lambda r: r["K"]):
            tail = r["rows"][r["rows"][:, 0] >= a.from_us]
            print(f"{key:10s} {r['K']:6g} {float(H.cap_height(model(key, r['K'], e_rule) * c0, arc)):18.2f} "
                  f"{float(H.cap_height(model(key, r['K'], r['e_flat']) * c0, arc)):8.2f} {H.cap_height(tail[:, 1], arc).mean():5.2f}")


if __name__ == "__main__":
    main()
