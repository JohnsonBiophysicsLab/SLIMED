#!/usr/bin/env python3
"""Lattice shape and energy of SLIMED cracked-cap runs, for the flattenability comparison.

    python flattenability_slimed.py <run dir> [<run dir> ...] [--from-us 1500] [--lattices <dir>]

Every run names its lattice folder in input.params (idealizedProteinLatticeFileName); that
folder holds source.json (the cap-mesh JSON of the variant, from make_variants.py or
make_sample.py) and prepare_lattice.py's lattice.csv and edges.csv.  A run copied from another
machine names a folder that is not here: --lattices <dir> then supplies <dir>/<folder name>.

For every complete frame: the curvature of the sphere fitted through the monomers (Pratt's
fit, signed: positive when the lattice curves the way the raw lattice does), the sagitta
along its axis, the distance across the lattice's broken bonds relative to the raw lattice,
the strain of its bonds, and E_lattice / E_bond.  Prints the time average after --from-us and
its standard deviation over frames, next to the model's prediction made from the lattice
alone (the radius printed is R0 / <c / c0>, the radius of the mean curvature):

    E(x) = 2 B A c0^2 (1 - x)^2 + K_sigma e_flat (1 - x^2)^2 + 2 kc A c0^2 x^2,   x = c / c0

with e_flat the network flattening energy per unit spring constant of the run's lattice
(flattenability.py), B = 0.433 K_theta the bare bending rigidity of a triangulated lattice of
theta hinges (each bond stores K_theta (l dc)^2 / 4), A the lattice's area (monomers times the
parent cap's area per monomer) and kc the membrane's bending rigidity.  Nothing is fitted.
The crack opening expected in a run is the opening of the fully flattened network times
1 - x^2 of the measured curvature.

The clamped sheet is under a frame tension, which the run's own EnergyForce.csv gives:
E_Area = us (A - A0)^2 / 2 A0, so sigma = sqrt(2 us E_Area / A0).  It rises linearly with the
area the cap takes out of the plane, dA(x) = A^2 c0^2 x^2 / 4 pi; sheet_tension() regresses
sigma = sigma0 + slope dA over a set of runs on the same sheet, and the model with tension adds
sigma0 dA + slope dA^2 / 2 to E(x).  Those two numbers are the membrane's, measured from its
area energy; no lattice quantity is fitted to the curvature.  Given two or more runs with an
EnergyForce.csv the table prints both models.
"""

import argparse
import json
import os

import numpy as np


def fit_sphere(points):
    """Pratt's sphere fit: minimise sum (A |x|^2 + B.x + D)^2 with |B|^2 - 4 A D = 1.

    Returns the unit vector from the points' centroid towards the sphere's centre and the
    curvature 1 / R >= 0.  Unlike the plain algebraic fit (|x - c|^2 - R^2 linear in c and
    R^2), it is not biased towards small spheres when the cap is shallow and rough: on a
    156-point cap of arc radius 32 nm and R = 145 nm with 1 nm of noise the plain fit reads
    the curvature 1.9 times too large, this one within 1 %; a plane comes out as curvature 0.
    """
    from scipy.linalg import eig
    mean = points.mean(axis=0)
    p = points - mean
    scale = np.sqrt((p * p).sum(axis=1).mean())
    p = p / scale
    z = np.column_stack([(p * p).sum(axis=1), p, np.ones(len(p))])
    constraint = np.zeros((5, 5))
    constraint[1, 1] = constraint[2, 2] = constraint[3, 3] = 1.0
    constraint[0, 4] = constraint[4, 0] = -2.0
    w, v = eig(z.T @ z / len(p), constraint)
    w = np.real(w)
    ok = np.isfinite(w) & (w > -1e-12)
    i = np.flatnonzero(ok)[np.argmin(w[ok])]
    A, B, D = np.real(v[0, i]), np.real(v[1:4, i]), np.real(v[4, i])
    if A < 0:
        A, B, D = -A, -B, -D
    towards = -B / np.linalg.norm(B)
    return towards, 2 * A / np.sqrt(B @ B - 4 * A * D) / scale


def read_csv(path):
    with open(path) as handle:
        header = handle.readline().strip().split(",")
    data = np.genfromtxt(path, delimiter=",", skip_header=1, invalid_raise=False)
    return {n: i for i, n in enumerate(header)}, data


def read_params(run):
    params = {}
    for line in open(os.path.join(run, "input.params")):
        if "=" in line and not line.startswith("#"):
            k, v = line.split("=", 1)
            params[k.strip()] = v.strip()
    return params


def model_energy(e_flat, k_sigma, k_theta, area, c0, harmonic=False):
    """Lattice energy against x = c / c0.  harmonic: the stretching term expanded about x = 1,
    (1 - x^2)^2 -> 4 (1 - x)^2, which leaves one bending term 2 B_eff A c0^2 (1 - x)^2 with
    B_eff = 0.433 k_theta + 2 k_sigma e_flat / (A c0^2)."""
    bend = 2 * 0.433 * k_theta * area * c0 ** 2
    if harmonic:
        return lambda x: (bend + 4 * k_sigma * e_flat) * (1 - x) ** 2
    return lambda x: bend * (1 - x) ** 2 + k_sigma * e_flat * (1 - x * x) ** 2


def cap_excess(area, c0, x=1.0):
    """Area a spherical cap of curvature x c0 takes out of the plane, to leading order."""
    return (area * c0 * x) ** 2 / (4 * np.pi)


def predict(e_flat, k_sigma, k_theta, kc, area, c0, tension=None, harmonic=False):
    """Minimum of the model energy: x = c / c0 and the lattice energy there (pN nm).
    tension = (sigma0, slope) adds the work against the sheet's frame tension; harmonic as in
    model_energy."""
    from scipy.optimize import minimize_scalar
    lattice = model_energy(e_flat, k_sigma, k_theta, area, c0, harmonic)
    mem = 2 * kc * area * c0 ** 2
    sigma0, slope = tension if tension is not None else (0.0, 0.0)
    full = cap_excess(area, c0)

    def total(x):
        excess = full * x * x
        return lattice(x) + mem * x * x + sigma0 * excess + 0.5 * slope * excess ** 2

    x = minimize_scalar(total, bounds=(0, 1), method="bounded").x
    return x, lattice(x)


def membrane_tension(run, params, t0):
    """Frame tension of the sheet (pN/nm) from the run's area energy after t0, or nan when the
    run has no EnergyForce.csv yet (it is written at the end).  A0 is the area of the mesh the
    run started from."""
    path = os.path.join(run, "EnergyForce.csv")
    if not os.path.exists(path):
        return np.nan
    e_area = np.loadtxt(path, delimiter=",", skiprows=1, usecols=1)
    e_area = e_area[int(t0 / float(params["timeStep"])):]
    verts = np.loadtxt(os.path.join(run, "inputvertex_begin.csv"), delimiter=",", usecols=(0, 1, 2))
    faces = np.loadtxt(os.path.join(run, "inputface.csv"), delimiter=",", usecols=(0, 1, 2), dtype=int)
    a0 = 0.5 * np.linalg.norm(np.cross(verts[faces[:, 1]] - verts[faces[:, 0]], verts[faces[:, 2]] - verts[faces[:, 0]]), axis=1).sum()
    return float(np.sqrt(2 * float(params["usMembraneStretching"]) * e_area / a0).mean())


def sheet_tension(records):
    """(sigma0, slope) of sigma = sigma0 + slope dA over runs that measured a tension."""
    recs = [r for r in records if np.isfinite(r["sigma"])]
    if len(recs) < 2:
        return None
    excess = np.array([cap_excess(r["area"], 1.0 / r["R0"], r["kept"]) for r in recs])
    slope, sigma0 = np.polyfit(excess, [r["sigma"] for r in recs], 1)
    return float(sigma0), float(slope)


def with_tension(records, tension):
    """Adds x_tension, the model's c / c0 with the sheet's tension, to every record."""
    for r in records:
        r["x_tension"] = (predict(r["e_flat"], r["K"], r["K_theta"], r["kc"], r["area"], 1.0 / r["R0"], tension)[0]
                          if tension is not None and np.isfinite(r["sigma"]) else np.nan)
    return records


_LATTICES = {}


def lattice_context(folder):
    """Everything the comparison needs from one lattice folder, computed once."""
    folder = os.path.normpath(folder)
    if folder in _LATTICES:
        return _LATTICES[folder]
    import flattenability as F
    source = os.path.join(folder, "source.json")
    lat = F.Lattice(source)
    with open(source) as handle:
        meta = json.load(handle)["metadata"]
    broken = lat.given_broken
    e_flat, q, _, _ = F.flatten_network(lat, broken)
    if broken:
        a, b = [e[0] for e in broken], [e[1] for e in broken]
        free_gap = np.linalg.norm(q[a] - q[b], axis=1) - np.linalg.norm(lat.V[a] - lat.V[b], axis=1)
    else:
        free_gap = np.zeros(0)
    n = len(lat.Q)
    area = meta["area_per_monomer"] * n if "area_per_monomer" in meta else 2 * np.pi * lat.R ** 2 * (1 - np.cos(lat.rim / lat.R))
    ctx = dict(name=os.path.basename(folder), lat=lat, e_flat=e_flat, free_gap=free_gap, area=area, monomers=n,
               crack=np.array(broken, dtype=int).reshape(-1, 2),
               edges=np.loadtxt(os.path.join(folder, "edges.csv"), delimiter=",", skiprows=1, dtype=int),
               raw=np.loadtxt(os.path.join(folder, "lattice.csv"), delimiter=",", skiprows=1))
    _LATTICES[folder] = ctx
    return ctx


def lattice_folder(params, fallback=None):
    folder = os.path.dirname(params["idealizedProteinLatticeFileName"])
    if not os.path.exists(os.path.join(folder, "source.json")) and fallback:
        folder = os.path.join(fallback, os.path.basename(folder))
    return folder


def frames(run, ctx, params):
    """One row per complete frame: t, signed curvature (1/nm), sagitta, mean gap, widest gap,
    mean |strain|, largest strain, E_lattice, E_bond."""
    edges, crack, raw = ctx["edges"], ctx["crack"], ctx["raw"]
    dt = float(params["timeStep"])
    pc, prot = read_csv(os.path.join(run, "inputproteins.csv"))
    ac, asm = read_csv(os.path.join(run, "inputassembly.csv"))
    n = ctx["monomers"]
    gap0 = np.linalg.norm(raw[crack[:, 0]] - raw[crack[:, 1]], axis=1)
    len0 = np.linalg.norm(raw[edges[:, 0]] - raw[edges[:, 1]], axis=1)
    inward, _ = fit_sphere(raw)                       # the side the raw lattice curves towards
    rows = []
    for it in np.unique(prot[:, pc["iteration"]]):
        fr = prot[prot[:, pc["iteration"]] == it]
        if len(fr) != n:
            continue
        xyz = np.zeros((n, 3))
        xyz[fr[:, pc["monomer"]].astype(int)] = fr[:, [pc["x"], pc["y"], pc["z"]]]
        axis, curvature = fit_sphere(xyz)
        if axis @ inward < 0:
            curvature = -curvature
        h = xyz @ axis
        gap = np.linalg.norm(xyz[crack[:, 0]] - xyz[crack[:, 1]], axis=1) - gap0
        strain = np.linalg.norm(xyz[edges[:, 0]] - xyz[edges[:, 1]], axis=1) / len0 - 1
        i = min(np.searchsorted(asm[:, ac["iteration"]], it), len(asm) - 1)
        rows.append([it * dt, curvature, h.max() - h.min(), gap.mean() if len(gap) else np.nan, gap.max() if len(gap) else np.nan,
                     np.abs(strain).mean(), strain.max(), asm[i, ac["E_lattice"]], asm[i, ac["E_bond"]]])
    return np.array(rows)


def block_sem(values, block):
    """Standard error of the mean from block averages (frames are correlated)."""
    nb = len(values) // block
    if nb < 3:
        return np.nan
    means = values[:nb * block].reshape(nb, block).mean(axis=1)
    return means.std(ddof=1) / np.sqrt(nb)


def record(run, t0, lattices=None, block=17):
    """Measured tail averages of one run next to the model's prediction for it."""
    params = read_params(run)
    ctx = lattice_context(lattice_folder(params, lattices))
    lat = ctx["lat"]
    rows = frames(run, ctx, params)
    tail = rows[rows[:, 0] >= t0]
    m, s = tail.mean(axis=0), tail.std(axis=0)
    k_sigma, k_theta, kc = float(params["gagKsigma"]), float(params["gagKtheta"]), float(params["kcMembraneBending"])
    x, e_model = predict(ctx["e_flat"], k_sigma, k_theta, kc, ctx["area"], 1.0 / lat.R)
    kept = lat.R * tail[:, 1]                       # c / c0, frame by frame
    free = ctx["free_gap"]
    scale = 1 - kept.mean() ** 2
    return dict(name=os.path.basename(os.path.normpath(run)), lattice=ctx["name"], variant=ctx["name"], frames=len(tail),
                t_end=rows[-1, 0], R0=lat.R, K=k_sigma, K_theta=k_theta, kc=kc, sigma=membrane_tension(run, params, t0),
                lface=float(params["lFace"]), monomers=ctx["monomers"], rim=lat.rim,
                broken=len(ctx["crack"]), e_flat=ctx["e_flat"], area=ctx["area"], mean=m, std=s, rows=rows,
                x_model=x, e_model=e_model, kept=kept.mean(), kept_std=kept.std(), kept_sem=block_sem(kept, block),
                gap_expected=(free.mean() * scale, free.max() * scale) if len(free) else (np.nan, np.nan),
                gap_free=(free.mean(), free.max()) if len(free) else (np.nan, np.nan))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("runs", nargs="+")
    p.add_argument("--from-us", type=float, default=1500.0)
    p.add_argument("--lattices", default=None, help="where to look for a lattice folder the run's own path does not reach")
    a = p.parse_args()
    recs = [record(run, a.from_us, a.lattices) for run in a.runs]
    tension = sheet_tension(recs)
    with_tension(recs, tension)
    if tension is not None:
        print(f"frame tension of the sheet: sigma = {tension[0]:.3f} + {tension[1]:.2e} dA  (pN/nm, dA in nm^2), from {sum(np.isfinite(r['sigma']) for r in recs)} runs")
    print(f"{'run':20s} {'lattice':12s} n  brk E_flat/k | frames t_end | R (nm)  model | c/c0 +- sd (sem)       model  + tension | sigma | sagitta | "
          f"gap mean / max (nm)  expected | E_lattice (pN nm) model | E_bond")
    for r in recs:
        m, s = r["mean"], r["std"]
        gap = (f"{m[3]:5.2f} / {m[4]:5.2f}  {r['gap_expected'][0]:5.2f} / {r['gap_expected'][1]:5.2f}" if r["broken"] else " " * 28)
        print(f"{r['name']:20s} {r['lattice']:12s} {r['monomers']:3d} {r['broken']:3d} {r['e_flat']:7.4f} | {r['frames']:4d} {r['t_end']:7.0f} | "
              f"{r['R0'] / r['kept']:6.1f} {r['R0'] / r['x_model']:6.1f} | {r['kept']:.3f} +- {r['kept_std']:.3f} ({r['kept_sem']:.3f})  {r['x_model']:.3f}  {r['x_tension']:.3f} | "
              f"{r['sigma']:.3f} | {m[2]:5.2f} | {gap} | {m[7]:6.1f} +- {s[7]:4.1f} {r['e_model']:6.1f} | {m[8]:6.1f}")


if __name__ == "__main__":
    main()
