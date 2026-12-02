#!/usr/bin/env python3
"""The flattenability sample (make_sample.py) against the model, one figure and one table.

    python flattenability_sample_figure.py <sample dir> <out.png> [--from-us 1500]
        [--sweep <run dir> ... --sweep-from-us 10000]     # lFace 20 lattice-sweep runs of the cracked cap
        [--table <out.csv>]

Reads <sample dir>/manifest.csv; a run that has not finished is skipped (and listed).

  left    stiffness: c/c0 against gagK* for the intact, partial and cracked cap; lines are the
          model, evaluated continuously in K, with the sheet's measured frame tension (solid) and
          without it (dotted)
  middle  crack state at K = 100 on the full cap: c/c0 against the lattice's network
          flattening energy relative to intact; the line is the model as that energy varies
  right   cap size: c/c0 against the arc radius of the cap, intact and cracked, K = 100 and 300;
          lines join the model's values at the four sizes

Blue is an intact lattice, orange a crack that stops inside the lattice (a closed loop),
green one or more cracks that reach the rim.  Error bars are the standard deviation over
frames; the table also carries the block standard error of the mean.
"""

import argparse
import csv
import os

import numpy as np

import flattenability_slimed as S

BLUE, ORANGE, GREEN = "#2a78d6", "#eb6834", "#1baf7a"      # dataviz reference palette, slots 1-3
INK, MUTED, GRID, SURFACE = "#0b0b0b", "#52514e", "#e4e3df", "#fcfcfb"
KIND = {"intact": BLUE, "partial": ORANGE, "cracked": GREEN, "short8": ORANGE, "tie1": ORANGE, "slit16": ORANGE,
        "two_cracks": GREEN, "radial3": GREEN}
NAMES = {"intact": "intact", "partial": "stops 3 bonds short", "cracked": "crack to the rim", "short8": "half-length crack",
         "tie1": "one bond left at the rim", "slit16": "internal slit", "two_cracks": "two cracks to the rim",
         "radial3": "three radial cuts"}


def colour(lattice):
    if lattice in KIND:
        return KIND[lattice]
    return BLUE if lattice.endswith("intact") else GREEN


def finished(run):
    return os.path.exists(os.path.join(run, "inputvertex_final.csv")) and os.path.exists(os.path.join(run, "inputproteins.csv"))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("sample")
    p.add_argument("output")
    p.add_argument("--from-us", type=float, default=1500.0)
    p.add_argument("--sweep", nargs="*", default=[])
    p.add_argument("--sweep-from-us", type=float, default=10000.0)
    p.add_argument("--table", default=None)
    a = p.parse_args()
    lattices = os.path.join(a.sample, "lattices")
    with open(os.path.join(a.sample, "manifest.csv")) as handle:
        manifest = list(csv.DictReader(handle))
    recs, missing = [], []
    for row in manifest:
        run = os.path.join(a.sample, row["run"])
        if not finished(run):
            missing.append(row["run"])
            continue
        recs.append(dict(S.record(run, a.from_us, lattices), axis=row["axis"], marker="o"))
    sweep = [dict(S.record(r, a.sweep_from_us, lattices), axis="sweep", marker="s") for r in a.sweep]
    if missing:
        print("not finished, skipped:", ", ".join(missing))
    tension = S.sheet_tension(recs)          # the lFace 15 sheet; the sweep's runs have no area energy yet
    S.with_tension(recs, tension)
    S.with_tension(sweep, None)
    print(f"frame tension of the sheet: sigma = {tension[0]:.3f} + {tension[1]:.2e} dA (pN/nm, dA in nm^2), "
          f"measured {min(r['sigma'] for r in recs):.3f} to {max(r['sigma'] for r in recs):.3f}")

    def ctx(name):
        return S.lattice_context(os.path.join(lattices, name))

    def model(name, K, e_flat=None, taut=True):
        c = ctx(name)
        return S.predict(c["e_flat"] if e_flat is None else e_flat, K, K, 83.4, c["area"], 1.0 / c["lat"].R,
                         tension if taut else None)[0]

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update({"font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                         "ytick.color": MUTED, "text.color": INK, "axes.spines.top": False, "axes.spines.right": False})
    fig, (ax, bx, cx) = plt.subplots(1, 3, figsize=(16.5, 5.4), facecolor=SURFACE)
    for axis in (ax, bx, cx):
        axis.set_facecolor(SURFACE)
        axis.grid(color=GRID, lw=0.8)
        axis.set_axisbelow(True)
        axis.set_ylim(0, 1.03)

    def point(axis, x, r, c, filled=True, marker=None):
        axis.errorbar(x, r["kept"], yerr=r["kept_std"], fmt=marker or r["marker"], ms=8, color=c, mfc=c if filled else SURFACE,
                      mec=SURFACE if filled else c, mew=1.5 if filled else 1.9, ecolor=c, elinewidth=1.3, capsize=3, zorder=3)

    # ---- left: stiffness
    Ks = np.logspace(np.log10(20), np.log10(15000), 80)
    for name in ("intact", "partial", "cracked"):
        ax.plot(Ks, [model(name, K) for K in Ks], color=colour(name), lw=2)
        ax.plot(Ks, [model(name, K, taut=False) for K in Ks], color=colour(name), lw=1, ls=(0, (1, 2)))
    for r in [r for r in recs if r["axis"] == "stiffness"] + sweep:
        point(ax, r["K"], r, colour(r["lattice"]))
    ax.set_xscale("log")
    ax.set_xlim(20, 15000)
    ax.set_xlabel("lattice stiffness gagK*  (pN/nm and pN nm)")
    ax.set_ylabel(r"curvature kept  $c/c_0$  (sphere fit, time average)")
    ax.set_title("Stiffness", fontsize=11, loc="left")
    ax.legend(handles=[Line2D([], [], color=BLUE, lw=2, marker="o", mec=SURFACE, label="intact"),
                       Line2D([], [], color=ORANGE, lw=2, marker="o", mec=SURFACE, label="crack stops 3 bonds short of the rim"),
                       Line2D([], [], color=GREEN, lw=2, marker="o", mec=SURFACE, label="crack to the rim"),
                       Line2D([], [], color=MUTED, lw=0, marker="o", mec=SURFACE, label="lFace 15, 6 ms"),
                       Line2D([], [], color=MUTED, lw=0, marker="s", mec=SURFACE, label="lFace 20 sweep (section 11.3)"),
                       Line2D([], [], color=MUTED, lw=2, label="model with the sheet's measured tension"),
                       Line2D([], [], color=MUTED, lw=1, ls=(0, (1, 2)), label="model without tension")],
              loc="lower right", fontsize=8.5, frameon=False, labelcolor=INK)

    # ---- middle: crack state at K = 100
    e0 = ctx("intact")["e_flat"]
    es = np.linspace(0, 1.05, 60)
    bx.plot(es, [model("intact", 100.0, e * e0) for e in es], color=MUTED, lw=2)
    state = [r for r in recs if r["K"] == 100.0 and r["monomers"] == ctx("intact")["monomers"]]
    offsets = {"intact": (-14, 18), "partial": (10, -46), "cracked": (9, -4), "short8": (-104, 24), "tie1": (-150, 12),
               "slit16": (-74, -4), "two_cracks": (9, 3), "radial3": (-4, -32)}
    for r in state:
        x = r["e_flat"] / e0
        point(bx, x, r, colour(r["lattice"]))
        far = r["lattice"] in ("partial", "short8", "tie1", "radial3")      # label set apart from its point: join them
        bx.annotate(NAMES.get(r["lattice"], r["lattice"]), (x, r["kept"]), xytext=offsets.get(r["lattice"], (9, -4)),
                    textcoords="offset points", fontsize=8.5, color=INK,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6, shrinkA=1, shrinkB=6) if far else None)
    bx.set_xlim(-0.03, 1.08)
    bx.set_xlabel("network flattening energy of the lattice / intact")
    bx.set_title("Crack state  (full cap, K = 100)", fontsize=11, loc="left")
    bx.legend(handles=[Line2D([], [], color=BLUE, lw=0, marker="o", mec=SURFACE, label="intact"),
                       Line2D([], [], color=ORANGE, lw=0, marker="o", mec=SURFACE, label="crack ends inside the lattice (closed loop)"),
                       Line2D([], [], color=GREEN, lw=0, marker="o", mec=SURFACE, label="crack(s) reach the rim"),
                       Line2D([], [], color=MUTED, lw=2, label="model with tension")],
              loc="lower right", fontsize=8.5, frameon=False, labelcolor=INK)

    # ---- right: cap size
    sizes = {}
    for row in manifest:
        if row["axis"] == "size" or row["lattice"] in ("intact", "cracked"):
            kind = "intact" if row["lattice"].endswith("intact") else "cracked"
            sizes.setdefault(kind, {})[float(row["rim_nm"])] = row["lattice"]
    for kind, c in (("intact", BLUE), ("cracked", GREEN)):
        rims = sorted(sizes.get(kind, {}))
        for K, ls in ((100.0, "-"), (300.0, (0, (5, 2)))):
            cx.plot(rims, [model(sizes[kind][rim], K) for rim in rims], color=c, lw=2, ls=ls)
    for r in recs:
        if (r["axis"] == "size" or r["lattice"] in ("intact", "cracked")) and r["K"] in (100.0, 300.0):
            point(cx, r["rim"], r, colour(r["lattice"]), filled=r["K"] == 100.0)
    cx.set_xlim(18, 34)
    cx.set_xlabel("arc radius of the cap (nm), same lattice trimmed")
    cx.set_title("Cap size  (intact and cracked)", fontsize=11, loc="left")
    cx.legend(handles=[Line2D([], [], color=BLUE, lw=2, marker="o", mec=SURFACE, label="intact, K = 100"),
                       Line2D([], [], color=BLUE, lw=2, ls=(0, (5, 2)), marker="o", mfc=SURFACE, mec=BLUE, mew=1.9, label="intact, K = 300"),
                       Line2D([], [], color=GREEN, lw=2, marker="o", mec=SURFACE, label="cracked, K = 100"),
                       Line2D([], [], color=GREEN, lw=2, ls=(0, (5, 2)), marker="o", mfc=SURFACE, mec=GREEN, mew=1.9, label="cracked, K = 300")],
              loc="lower right", fontsize=8.5, frameon=False, labelcolor=INK, handlelength=3.2)
    fig.tight_layout(w_pad=2.5)
    fig.savefig(a.output, dpi=150, facecolor=SURFACE)
    print("wrote", a.output)

    header = "run,axis,lattice,monomers,rim_nm,broken,K,lFace,E_flat_over_k,frames,R_fit,R_model,kept,kept_sd,kept_sem,kept_model,kept_model_tension,sigma,sagitta,gap_mean,gap_max,gap_mean_expected,gap_max_expected,E_lattice,E_lattice_model,E_bond"
    lines = [header]
    print(f"{'run':22s} {'axis':9s} n   rim  brk    K  E_flat/k | c/c0 +- sd (sem)       model  diff | +tension diff | sigma | gap mean/max  expected   | E_lat  model")
    for r in recs + sweep:
        m = r["mean"]
        lines.append(",".join(str(v) for v in [r["name"], r["axis"], r["lattice"], r["monomers"], f"{r['rim']:.2f}", r["broken"], f"{r['K']:g}",
                                               f"{r['lface']:g}", f"{r['e_flat']:.4f}", r["frames"], f"{r['R0'] / r['kept']:.2f}",
                                               f"{r['R0'] / r['x_model']:.2f}", f"{r['kept']:.4f}", f"{r['kept_std']:.4f}", f"{r['kept_sem']:.4f}",
                                               f"{r['x_model']:.4f}", f"{r['x_tension']:.4f}", f"{r['sigma']:.4f}", f"{m[2]:.3f}", f"{m[3]:.3f}", f"{m[4]:.3f}", f"{r['gap_expected'][0]:.3f}",
                                               f"{r['gap_expected'][1]:.3f}", f"{m[7]:.2f}", f"{r['e_model']:.2f}", f"{m[8]:.2f}"]))
        gap = f"{m[3]:5.2f}/{m[4]:5.2f}  {r['gap_expected'][0]:5.2f}/{r['gap_expected'][1]:5.2f}" if r["broken"] else " " * 24
        print(f"{r['name']:22s} {r['axis']:9s} {r['monomers']:3d} {r['rim']:5.1f} {r['broken']:3d} {r['K']:5g} {r['e_flat']:7.4f} | "
              f"{r['kept']:.3f} +- {r['kept_std']:.3f} ({r['kept_sem']:.3f})  {r['x_model']:.3f} {r['kept'] - r['x_model']:+.3f} | "
              f"{r['x_tension']:.3f} {r['kept'] - r['x_tension']:+.3f} | {r['sigma']:.3f} | {gap} | {m[7]:6.1f} {r['e_model']:6.1f}")
    if a.table:
        with open(a.table, "w") as handle:
            handle.write("\n".join(lines) + "\n")
        print("wrote", a.table)
    def group(r):
        if r["lattice"].endswith("intact"):
            return "intact"
        return "loop" if r["lattice"] in ("partial", "short8", "tie1", "slit16") else "rim"

    for label, key in (("without tension", "x_model"), ("with the sheet's tension", "x_tension")):
        d = np.array([r["kept"] - r[key] for r in recs])
        g = np.array([group(r) for r in recs])
        print(f"{len(d)} lFace 15 runs, measured - model c/c0, {label}: rms {np.sqrt((d ** 2).mean()):.3f}, range {d.min():+.3f} to {d.max():+.3f}; "
              + ", ".join(f"{k} {d[g == k].mean():+.3f} (n {np.sum(g == k)})" for k in ("intact", "loop", "rim")))


if __name__ == "__main__":
    main()
