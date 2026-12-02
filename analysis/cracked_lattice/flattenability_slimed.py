#!/usr/bin/env python3
"""Lattice shape and energy of SLIMED cracked-cap runs, for the flattenability comparison.

    python flattenability_slimed.py <lattices dir> <run dir> [<run dir> ...] [--from-us 1500]

<lattices dir> holds cracked/edges.csv (the 413 bonds common to every variant) and
cracked/lattice_ref.json (the broken bonds).  For every complete frame: least-squares sphere
through the monomers (radius, sagitta along its axis), the distance across the 16 crack bonds
relative to the raw lattice (cracked/lattice.csv), the strain of the 413 bonds every variant
keeps, and E_lattice / E_bond.  Prints the time average after --from-us and its standard
deviation, next to the model's prediction made from the lattice file alone:

    E(x) = 2 B A c0^2 (1 - x)^2 + K_sigma e_flat (1 - x^2)^2 + 2 kc A c0^2 x^2,   x = c / c0

with e_flat the network flattening energy per unit spring constant of the run's variant
(flattenability.py; intact / partial / cracked), B = 0.433 K_theta the bare bending rigidity
of a triangulated lattice of theta hinges (each bond stores K_theta (l dc)^2 / 4), A the cap
area and kc the membrane's bending rigidity.  Nothing is fitted.
"""

import argparse
import json
import os

import numpy as np


def fit_sphere(points):
    lhs = np.column_stack([points, np.ones(len(points))])
    rhs = -np.sum(points * points, axis=1)
    coeffs, *_ = np.linalg.lstsq(lhs, rhs, rcond=None)
    centre = -0.5 * coeffs[:3]
    return centre, float(np.sqrt(max(np.dot(centre, centre) - coeffs[3], 0.0)))


def read_csv(path):
    with open(path) as handle:
        header = handle.readline().strip().split(",")
    data = np.genfromtxt(path, delimiter=",", skip_header=1, invalid_raise=False)
    return {n: i for i, n in enumerate(header)}, data


def predict(e_flat, k_sigma, k_theta, kc, area, c0):
    """Minimum of the model energy: x = c / c0 and the lattice energy there (pN nm)."""
    from scipy.optimize import minimize_scalar
    bend = 2 * 0.433 * k_theta * area * c0 ** 2
    mem = 2 * kc * area * c0 ** 2

    def lattice(x):
        return bend * (1 - x) ** 2 + k_sigma * e_flat * (1 - x * x) ** 2
    x = minimize_scalar(lambda x: lattice(x) + mem * x * x, bounds=(0, 1), method="bounded").x
    return x, lattice(x)


def analyse(run, edges, crack, t0, raw):
    params = {}
    for line in open(os.path.join(run, "input.params")):
        if "=" in line and not line.startswith("#"):
            k, v = line.split("=", 1)
            params[k.strip()] = v.strip()
    dt = float(params["timeStep"])
    pc, prot = read_csv(os.path.join(run, "inputproteins.csv"))
    ac, asm = read_csv(os.path.join(run, "inputassembly.csv"))
    its = np.unique(prot[:, pc["iteration"]])
    n = int(prot[:, pc["monomer"]].max()) + 1
    rows = []
    ref = (np.linalg.norm(raw[crack[:, 0]] - raw[crack[:, 1]], axis=1),
           np.linalg.norm(raw[edges[:, 0]] - raw[edges[:, 1]], axis=1))
    for it in its:
        fr = prot[prot[:, pc["iteration"]] == it]
        if len(fr) != n:
            continue
        xyz = np.zeros((n, 3))
        xyz[fr[:, pc["monomer"]].astype(int)] = fr[:, [pc["x"], pc["y"], pc["z"]]]
        centre, radius = fit_sphere(xyz)
        axis = xyz.mean(axis=0) - centre
        axis /= np.linalg.norm(axis)
        h = (xyz - centre) @ axis
        gap = np.linalg.norm(xyz[crack[:, 0]] - xyz[crack[:, 1]], axis=1)
        length = np.linalg.norm(xyz[edges[:, 0]] - xyz[edges[:, 1]], axis=1)
        i = min(np.searchsorted(asm[:, ac["iteration"]], it), len(asm) - 1)
        rows.append([it * dt, radius, h.max() - h.min(), (gap - ref[0]).mean(), (gap - ref[0]).max(),
                     np.abs(length / ref[1] - 1).mean(), (length / ref[1] - 1).max(),
                     asm[i, ac["E_lattice"]], asm[i, ac["E_bond"]]])
    rows = np.array(rows)
    tail = rows[rows[:, 0] >= t0]
    variant = os.path.basename(os.path.dirname(params["idealizedProteinLatticeFileName"]))
    return rows, tail.mean(axis=0), tail.std(axis=0), len(tail), variant, params


def context(lattices):
    """Everything the comparison needs from the lattice alone."""
    import flattenability as F
    lat = F.Lattice(os.path.join(lattices, "cracked", "source.json"))
    ordered = F.ordered_from_rim(lat, lat.given_broken)
    newly = set(lat.newly_broken)
    flat = F.flatten_network(lat, ordered)
    a, b = [e[0] for e in ordered], [e[1] for e in ordered]
    free_gap = np.linalg.norm(flat[1][a] - flat[1][b], axis=1) - np.linalg.norm(lat.V[a] - lat.V[b], axis=1)
    e_flat = {"intact": F.flatten_network(lat, [])[0],
              "partial": F.flatten_network(lat, [e for e in ordered if e not in newly])[0],
              "cracked": flat[0]}
    with open(os.path.join(lattices, "cracked", "lattice_ref.json")) as handle:
        crack = np.array(json.load(handle)["metadata"]["broken_edges"], dtype=int)
    return dict(lat=lat, free_gap=free_gap, e_flat=e_flat, crack=crack,
                area=2 * np.pi * lat.R ** 2 * (1 - np.cos(lat.rim / lat.R)),
                edges=np.loadtxt(os.path.join(lattices, "cracked", "edges.csv"), delimiter=",", skiprows=1, dtype=int),
                raw=np.loadtxt(os.path.join(lattices, "cracked", "lattice.csv"), delimiter=",", skiprows=1))


def record(run, ctx, t0):
    """Measured tail averages of one run next to the model's prediction for it."""
    lat = ctx["lat"]
    rows, m, s, n, variant, prm = analyse(run, ctx["edges"], ctx["crack"], t0, ctx["raw"])
    x, e_model = predict(ctx["e_flat"][variant], float(prm["gagKsigma"]), float(prm["gagKtheta"]),
                         float(prm["kcMembraneBending"]), ctx["area"], 1.0 / lat.R)
    tail = rows[rows[:, 0] >= t0]
    kept = lat.R / tail[:, 1]                       # c / c0, frame by frame
    return dict(name=os.path.basename(os.path.normpath(run)), variant=variant, frames=n, t_end=rows[-1, 0],
                K=float(prm["gagKsigma"]), lface=float(prm["lFace"]), mean=m, std=s, rows=rows,
                x_model=x, e_model=e_model, kept=kept.mean(), kept_std=kept.std(),
                gap_expected=(ctx["free_gap"].mean() * (1 - kept.mean() ** 2), ctx["free_gap"].max() * (1 - kept.mean() ** 2)))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("lattices")
    p.add_argument("runs", nargs="+")
    p.add_argument("--from-us", type=float, default=1500.0)
    a = p.parse_args()
    ctx = context(a.lattices)
    lat, free_gap = ctx["lat"], ctx["free_gap"]
    print("network flattening energy per unit spring constant (nm^2): " + ", ".join(f"{k} {v:.3f}" for k, v in ctx["e_flat"].items())
          + f"; cap area {ctx['area']:.0f} nm^2")
    print(f"free crack opening of the fully flattened cracked network: mean {free_gap.mean():.2f}, widest {free_gap.max():.2f} nm "
          f"(pi a^3 / 3 R^2 = {np.pi * lat.rim ** 3 / 3 / lat.R ** 2:.2f}); expected in a run: times 1 - (c/c0)^2 of the measured radius")
    print(f"{'run':16s} variant  frames t_end(us) | R_fit (nm)  model | c/c0  model | sagitta (nm) | crack open mean / max (nm) | mean|strain| max | E_lattice (pN nm) model | E_bond")
    for run in a.runs:
        r = record(run, ctx, a.from_us)
        m, s = r["mean"], r["std"]
        print(f"{r['name']:16s} {r['variant']:8s} {r['frames']:5d} {r['t_end']:8.0f} | {m[1]:6.1f} +- {s[1]:4.1f}  {lat.R / r['x_model']:6.1f} | "
              f"{r['kept']:.3f} +- {r['kept_std']:.3f}  {r['x_model']:.3f} | "
              f"{m[2]:5.2f} +- {s[2]:4.2f} | {m[3]:5.2f} +- {s[3]:4.2f} / {m[4]:5.2f} | {m[5]:.4f} {m[6]:+.4f} | "
              f"{m[7]:6.1f} +- {s[7]:4.1f}  {r['e_model']:6.1f} | {m[8]:6.1f} +- {s[8]:4.1f}"
              + (f" | opening expected {r['gap_expected'][0]:.2f} / {r['gap_expected'][1]:.2f}" if r["variant"] == "cracked" else ""))


if __name__ == "__main__":
    main()
