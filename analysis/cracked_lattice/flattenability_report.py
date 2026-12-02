#!/usr/bin/env python3
"""Table and figure for the flattenability study (flattenability.py).

    python flattenability_report.py <cracked.json> <out dir>

Runs the crack family (intact, the given crack, the given crack with its rim end healed
bond by bond, radial cuts, chords, internal slits, ring cracks with ligaments), writes
<out dir>/flattenability_family.csv and flattenability.png.
"""

import os
import pickle
import sys

import numpy as np

import flattenability as F


def main():
    src, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    lat = F.Lattice(src)
    Y, nu = F.network_modulus(lat)
    cache = os.path.join(out, "flattenability_family.pkl")
    if os.path.exists(cache):
        with open(cache, "rb") as handle:
            rows = pickle.load(handle)
    else:
        rows = []
        for name, broken in F.family(lat):
            r = F.analyse(lat, name, broken, Y)
            r["broken_list"] = broken
            rows.append(r)
            print(name, flush=True)
        with open(cache, "wb") as handle:
            pickle.dump(rows, handle)
    ref = rows[0]
    keys = ["psi_net", "psi_plate", "psi_clamped", "psi_disc", "psi_area", "psi_d4_11", "psi_strip"]
    with open(os.path.join(out, "flattenability_family.csv"), "w") as handle:
        handle.write("case,broken,pieces,holes,E_flat_over_k,w_max,area," + ",".join(keys) +
                     ",net_rel,plate_rel,strain_max,strain_min\n")
        for r in rows:
            handle.write(f"\"{r['name']}\",{r['broken']},{r['pieces']},{r['holes']},{r['e_flat']:.5f},{r['w_max']:.2f},{r['area']:.1f},"
                         + ",".join(f"{r[k]:.4e}" for k in keys)
                         + f",{r['psi_net'] / ref['psi_net']:.4f},{r['psi_plate'] / ref['psi_plate']:.4f},"
                           f"{r['strain_max']:.4f},{r['strain_min']:.4f}\n")
    print(f"Y = {Y:.3f} k, nu = {nu:.3f}; intact: Psi_net {ref['psi_net']:.3e}, Psi_plate {ref['psi_plate']:.3e}")
    print(f"{'case':44s} brk pcs hol  net/intact net/plate plate/intact  (holes cut)  disc(Wmax)  A W^4/3072   d^4/11    strip   Wmax  strain max/min")
    for r in rows:
        p0 = ref["psi_plate"]
        print(f"{r['name']:44s} {r['broken']:3d} {r['pieces']:3d} {r['holes']:3d} {r['psi_net'] / ref['psi_net']:9.3f} {r['psi_net'] / r['psi_plate']:6.2f} {r['psi_plate'] / p0:10.3f} "
              f"{r['psi_clamped'] / p0:11.3f} {r['psi_disc'] / p0:11.3f} {r['psi_area'] / p0:10.3f} {r['psi_d4_11'] / p0:9.3f} {r['psi_strip'] / p0:8.3f} "
              f"{r['w_max']:6.1f}  {r['strain_max']:+.3f}/{r['strain_min']:+.3f}")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection

    by = {r["name"]: r for r in rows}
    show = [by["intact"], by["given crack, 3 rim bonds healed"], by["given crack (16 broken, to rim)"]]
    titles = ["intact (429 bonds)", "crack stops 3 bonds short of the rim", "crack to the rim (the attached lattice)"]
    fig = plt.figure(figsize=(15, 13.5))
    gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 1.05], hspace=0.28, wspace=0.22)
    lim = lat.rim + 6
    vmax = 0.06
    for k, (r, title) in enumerate(zip(show, titles)):
        # row 1: distance to the nearest free edge, medial axis (the backbone), largest inscribed circle
        ax = fig.add_subplot(gs[0, k])
        d = np.where(r["mask"], r["d"], np.nan)
        ext = [r["xs"][0], r["xs"][-1], r["xs"][0], r["xs"][-1]]
        im = ax.imshow(d.T, origin="lower", extent=ext, cmap="viridis", vmin=0, vmax=lat.rim)
        sk = r["skeleton"] & (r["d"] > 3.0)
        sx, sy = np.nonzero(sk)
        ax.scatter(r["xs"][sx], r["xs"][sy], s=0.6, c="w", lw=0)
        i, j = np.unravel_index(np.argmax(r["d"]), r["d"].shape)
        ax.add_patch(plt.Circle((r["xs"][i], r["xs"][j]), r["d"].max(), fill=False, color="tab:red", lw=1.2))
        ax.set_title(f"{title}\nlargest inscribed width {r['w_max']:.0f} nm", fontsize=10)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
        if k == 0:
            ax.set_ylabel("distance to nearest free edge d (nm)\nwhite: medial axis (backbone)")
        if k == 2:
            fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03, label="d (nm)")
        # row 2: the flattened network, bonds coloured by strain
        ax = fig.add_subplot(gs[1, k])
        q, e = r["q"], r["edges"]
        q = q - q.mean(axis=0)
        seg = np.stack([q[e[:, 0]], q[e[:, 1]]], axis=1)
        lc = LineCollection(seg, cmap="coolwarm", array=r["strain"], lw=1.6)
        lc.set_clim(-vmax, vmax)
        ax.add_collection(lc)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal")
        ax.set_title(f"flattened: E = {r['e_flat']:.2f} k nm$^2$ ({r['psi_net'] / ref['psi_net']:.2f} of intact)\n"
                     f"bond strain {r['strain_min'] * 100:+.1f} to {r['strain_max'] * 100:+.1f} %", fontsize=10)
        if k == 0:
            ax.set_ylabel("bond network flattened onto a plane\n(colour: bond strain)")
        if k == 2:
            fig.colorbar(lc, ax=ax, fraction=0.046, pad=0.03, label="bond strain")

    # row 3 left: all estimates against the network
    ax = fig.add_subplot(gs[2, 0])
    p0 = ref["psi_plate"]
    x = np.array([r["psi_net"] / p0 for r in rows])
    loop = np.array([r["holes"] > 0 for r in rows])
    y = np.array([r["psi_plate"] / p0 for r in rows])
    ax.loglog(x[~loop], y[~loop], "o", ms=6, color="tab:blue", label="plate analogue, cuts reach the rim")
    ax.loglog(x[loop], y[loop], "o", ms=6, mfc="none", color="tab:blue", label="plate analogue, closed loops (floating holes)")
    ax.loglog(x[~loop], np.array([r["psi_d4_11"] / p0 for r in rows])[~loop], "s", ms=5, color="tab:orange", label=r"$\int d^4\,dA/11$ (no solve)")
    ax.loglog(x[~loop], np.array([r["psi_disc"] / p0 for r in rows])[~loop], "v", ms=5, color="tab:green", label="one disc of the largest width")
    ax.loglog(x[loop], np.array([r["psi_clamped"] / p0 for r in rows])[loop], "x", ms=5, color="0.4", label="closed loops treated as cut through")
    ax.loglog([3e-3, 1.3], [3e-3, 1.3], "k-", lw=0.6)
    ax.set_xlabel(r"bond network $\Psi$ / intact plate value")
    ax.set_ylabel(r"model $\Psi$ / intact plate value")
    ax.set_title("crack family: model against the bond network", fontsize=10)
    ax.legend(fontsize=7, loc="lower right")
    ax.set_xlim(3e-3, 1.5); ax.set_ylim(5e-4, 1.5)

    # row 3 middle: ligament series
    ax = fig.add_subplot(gs[2, 1])
    heal = [0, 1, 2, 3, 5, 8, 12, 16]
    names = ["given crack (16 broken, to rim)"] + [f"given crack, {h} rim bonds healed" for h in (1, 2, 3, 5, 8, 12)] + ["intact"]
    ax.plot(heal, [by[n]["psi_net"] / p0 for n in names], "o-", label="bond network")
    ax.plot(heal, [by[n]["psi_plate"] / p0 for n in names], "s--", label="plate analogue")
    ax.plot(heal, [by[n]["strain_max"] / ref["strain_max"] for n in names], "^:", color="tab:red", label="largest bond strain / intact")
    ax.set_xlabel("bonds healed at the rim end of the crack (ligament width)")
    ax.set_ylabel("relative to intact (plate value; strain: network)")
    ax.set_title("closing the loop: a ligament at the rim", fontsize=10)
    ax.legend(fontsize=8)

    # row 3 right: strip-width scaling for radial cuts
    ax = fig.add_subplot(gs[2, 2])
    sel = [r for r in rows if "radial cut" in r["name"] or r["name"].startswith("chord") or r["name"] in ("intact", "given crack (16 broken, to rim)")]
    w = np.array([r["w_max"] for r in sel])
    ax.loglog(w, [r["psi_net"] / p0 * ref["area"] / r["area"] for r in sel], "o", label="bond network (per area)")
    ax.loglog(w, [r["psi_plate"] / p0 * ref["area"] / r["area"] for r in sel], "s", label="plate analogue (per area)")
    ww = np.array([12.0, 70.0])
    ax.loglog(ww, (ww / ref["w_max"]) ** 4, "k-", lw=0.7, label=r"$W_{max}^4$ (disc rule)")
    ax.loglog(ww, 4.27 * (ww / ref["w_max"]) ** 4, "k--", lw=0.7, label=r"$4.27\,W^4$ (long strip)")
    ax.set_xlabel("largest inscribed width $W_{max}$ (nm)")
    ax.set_ylabel(r"$\Psi/A$ relative to intact")
    ax.set_title("cuts to the rim: rigidity per area against leaflet width", fontsize=10)
    ax.legend(fontsize=8)
    path = os.path.join(out, "flattenability.png")
    fig.savefig(path, dpi=130, bbox_inches="tight")
    print("wrote", path)


if __name__ == "__main__":
    main()
