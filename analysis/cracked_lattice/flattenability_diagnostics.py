#!/usr/bin/env python3
"""How far a lattice in a SLIMED run is from one sphere (docs/protein_assembly.md 12.5).

    python flattenability_diagnostics.py <run dir> [<run dir> ...] [--from-us 1500] [--lattices <dir>]

The model of flattenability_slimed.py gives the lattice one curvature.  For every run, over
the frames after --from-us:

  global   c / c0 of the sphere fitted to all monomers (the number the comparison uses)
  local    mean c / c0 of spheres fitted to patches: a monomer and everything within three
           bonds of it, patches cut short by the rim or a crack left out.  Bonds, not distance,
           so a patch never spans a crack.  Larger than `global` when the lattice's pieces
           keep more curvature than the whole shows (they tilt against each other).
  step     the out-of-plane offset across the crack (nm): the difference of the two ends of
           every broken bond along the local normal of the fitted sphere, ends ordered
           counter-clockwise; root mean square over the bonds of the time average, and the
           time average and standard deviation at the bond nearest the rim.
"""

import argparse
import os

import numpy as np

import flattenability_slimed as S


def patches(n, edges, depth=3, keep=0.8):
    adj = [set() for _ in range(n)]
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    out = []
    for i in range(n):
        seen = front = {i}
        for _ in range(depth):
            front = {j for k in front for j in adj[k]} - seen
            seen = seen | front
        out.append(sorted(seen))
    full = max(len(p) for p in out)
    return [p for p in out if len(p) >= keep * full]


def signed(points, inward):
    axis, curvature = S.fit_sphere(points)
    return curvature if axis @ inward > 0 else -curvature


def diagnose(run, t0, lattices=None, stride=3):
    params = S.read_params(run)
    ctx = S.lattice_context(S.lattice_folder(params, lattices))
    n, crack, raw, r0 = ctx["monomers"], ctx["crack"], ctx["raw"], ctx["lat"].R
    inward, _ = S.fit_sphere(raw)
    local = patches(n, ctx["edges"])[::stride]
    if len(crack):                       # order the ends of every broken bond counter-clockwise
        mid = 0.5 * (raw[crack[:, 0]] + raw[crack[:, 1]]) - raw.mean(axis=0)
        flip = np.einsum("ij,ij->i", raw[crack[:, 1]] - raw[crack[:, 0]], np.cross(inward, mid)) < 0
        crack = np.where(flip[:, None], crack[:, ::-1], crack)
        rimmost = int(np.argmax(np.linalg.norm(mid, axis=1)))
    pc, prot = S.read_csv(os.path.join(run, "inputproteins.csv"))
    dt = float(params["timeStep"])
    glob, loc, step = [], [], []
    for it in np.unique(prot[:, pc["iteration"]]):
        fr = prot[prot[:, pc["iteration"]] == it]
        if it * dt < t0 or len(fr) != n:
            continue
        xyz = np.zeros((n, 3))
        xyz[fr[:, pc["monomer"]].astype(int)] = fr[:, [pc["x"], pc["y"], pc["z"]]]
        glob.append(signed(xyz, inward))
        loc.append(np.mean([signed(xyz[p], inward) for p in local]))
        if len(crack):
            axis, curvature = S.fit_sphere(xyz)
            if curvature > 1e-4:
                normal = xyz.mean(axis=0) + axis / curvature - 0.5 * (xyz[crack[:, 0]] + xyz[crack[:, 1]])
                normal /= np.linalg.norm(normal, axis=1)[:, None]
            else:
                normal = np.tile(axis, (len(crack), 1))
            step.append(np.einsum("ij,ij->i", xyz[crack[:, 1]] - xyz[crack[:, 0]], normal))
    out = dict(name=os.path.basename(os.path.normpath(run)), glob=r0 * np.mean(glob), loc=r0 * np.mean(loc),
               loc_sem=r0 * S.block_sem(np.array(loc), 17), step_rms=np.nan, step_rim=(np.nan, np.nan))
    if len(crack):
        step = np.array(step)
        out["step_rms"] = float(np.sqrt((step.mean(axis=0) ** 2).mean()))
        out["step_rim"] = (float(step[:, rimmost].mean()), float(step[:, rimmost].std()))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("runs", nargs="+")
    p.add_argument("--from-us", type=float, default=1500.0)
    p.add_argument("--lattices", default=None)
    a = p.parse_args()
    print(f"{'run':20s} c/c0 global   local (sem)   local - global | step across the crack (nm): rms   at the rim")
    for run in a.runs:
        d = diagnose(run, a.from_us, a.lattices)
        step = f"{d['step_rms']:5.2f}   {d['step_rim'][0]:+5.2f} +- {d['step_rim'][1]:4.2f}" if np.isfinite(d["step_rms"]) else ""
        print(f"{d['name']:20s}      {d['glob']:.3f}   {d['loc']:.3f} ({d['loc_sem']:.3f})        {d['loc'] - d['glob']:+.3f} | {step:>50s}")


if __name__ == "__main__":
    main()
