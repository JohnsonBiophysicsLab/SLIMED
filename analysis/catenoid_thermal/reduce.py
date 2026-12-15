#!/usr/bin/env python3
"""Reduce one run of the catenoid-vs-thermal set to a small npz (works on a run in progress).

    python reduce.py <run dir> [--bin 3.0]

Per trajectory frame, from the limit-surface points (surfacepointinput.csv):
  prof[frame, bin]   mean height above the clamp plane (z - 10 nm) of the surface points in
                     radial bins about the lattice's centroid in that frame (the sheet's centre
                     for a run without a lattice), so a laterally drifting lattice does not
                     smear its own bud;
  prof0[frame, bin]  the same about the sheet's centre;
  area_tri[frame]    area of the triangulated limit points (a rough area; the code's own is in
                     E_Area);
  area_cls[frame, k] the same split by the number k = 0..3 of clamped corners of the face: where
                     the area goes when the sheet moves in its plane;
and the per-vertex mean position over the last half and the last quarter of the frames
(connectivity is fixed in every run of the set, so a vertex's mean position is a mean shape).
A run on the periodic sheet with the adaptive box (boundaryTypeX = Periodic) has no clamp plane:
only the source vertices are used (the image band repeats them), distances from the lattice are
minimum-image distances in that frame's box (inputbox.csv), and heights are read against the far
field of the frame, the mean height of the sources farther than 0.45 box lengths from the lattice.
The box's scale and tension columns are kept as box_<column>.
From inputassembly.csv: lattice centroid, translation, bond energy per frame. From
EnergyForce.csv when the run has finished: block means of every column per frame interval.
"""
import argparse
import os
import sys

import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("run")
parser.add_argument("--bin", type=float, default=3.0)
args = parser.parse_args()
run = args.run.rstrip("/")
Z0 = 10.0


def read_params(path):
    out = {}
    with open(path) as handle:
        for line in handle:
            line = line.split("#")[0].strip()
            if "=" in line:
                key, value = [s.strip() for s in line.split("=", 1)]
                out[key] = value
    return out


par = read_params(os.path.join(run, "input.params"))
dt = float(par["timeStep"])
interval = int(par["meshpointOutputInterval"])
side = float(par["sideX"])
has_lattice = par.get("proteinAssemblyEnabled", "false") == "true"
periodic = par.get("boundaryTypeX", "") == "Periodic"

faces = np.loadtxt(os.path.join(run, "inputface.csv"), delimiter=",", dtype=int)
types = np.genfromtxt(os.path.join(run, "inputvertex_type_begin.csv"), delimiter=",")[:, 3].astype(int)
begin = np.genfromtxt(os.path.join(run, "inputvertex_begin.csv"), delimiter=",")[:, :3]

# Lattice rows by iteration.
asm = None
if has_lattice:
    asm = np.genfromtxt(os.path.join(run, "inputassembly.csv"), delimiter=",", names=True, invalid_raise=False)
    asm_by_iter = {int(row["iteration"]): row for row in np.atleast_1d(asm)}

# The area term covers every face but the outermost strip (all three corners clamped): measured,
# height-only at T = 0 its E_Area matches K dA^2 / (2 A0) with this A0 and the bump's area.
n_fixed = (types == 1)[faces].sum(axis=1)


def tri_area(xyz):
    a, b, c3 = xyz[faces[:, 0]], xyz[faces[:, 1]], xyz[faces[:, 2]]
    return 0.5 * np.linalg.norm(np.cross(b - a, c3 - a), axis=1)


a0_faces = tri_area(begin)
a0_code = a0_faces[n_fixed < 3].sum()
box = None
if periodic:
    box = np.genfromtxt(os.path.join(run, "inputbox.csv"), delimiter=",", names=True)
    box_by_iter = {int(row["iteration"]): row for row in np.atleast_1d(box)}
    a0_code = float(np.atleast_1d(box)["membraneArea_nm2"][0])   # the energy-carrying faces: one period
    sources = types != 3
k_area = float(par.get("usMembraneStretching", 0.0))

edges = np.arange(0.0, 0.75 * side + args.bin, args.bin)
nb = len(edges) - 1

# First pass: count complete frames (a run in progress may have a partial last line).
path = os.path.join(run, "surfacepointinput.csv")
nv = len(begin)
profs, profs0, areas, times, cents, areas_cls = [], [], [], [], [], []
frames_xyz = []          # kept for the per-vertex means; (frames, nv, 3) float32
with open(path) as handle:
    for k, line in enumerate(handle):
        if not line.endswith("\n"):
            break
        arr = np.array(line.rstrip().rstrip(",").split(","), dtype=float)
        if arr.size != 3 * nv:
            break
        xyz = arr.reshape(nv, 3)
        iteration = k * interval      # the first line is the configuration before any step
        cx = cy = 0.0
        if has_lattice:
            row = asm_by_iter.get(iteration)
            if row is None:
                break
            cx, cy = float(row["centroid_x"]), float(row["centroid_y"])
        h = xyz[:, 2] - Z0
        if periodic:
            brow = box_by_iter.get(iteration)
            if brow is None:
                break
            lx, ly = float(brow["boxLengthX_nm"]), float(brow["boxLengthY_nm"])
        for centre, store in (((cx, cy), profs), ((0.0, 0.0), profs0)):
            dx, dy = xyz[:, 0] - centre[0], xyz[:, 1] - centre[1]
            keep = np.ones(nv, dtype=bool)
            if periodic:
                dx -= lx * np.round(dx / lx)
                dy -= ly * np.round(dy / ly)
                keep = sources
            r = np.hypot(dx, dy)
            if periodic:
                h = xyz[:, 2] - xyz[keep & (r > 0.45 * min(lx, ly)), 2].mean()
            idx = np.digitize(r, edges) - 1
            ok = (idx >= 0) & (idx < nb) & keep
            s = np.bincount(idx[ok], weights=h[ok], minlength=nb)
            c = np.bincount(idx[ok], minlength=nb)
            store.append(np.where(c > 0, s / np.maximum(c, 1), np.nan))
        face_area = tri_area(xyz)
        areas.append(face_area.sum())
        areas_cls.append(np.bincount(n_fixed, weights=face_area, minlength=4))
        times.append(iteration * dt)
        cents.append((cx, cy))
        frames_xyz.append(xyz.astype(np.float32))

n = len(times)
if n == 0:
    sys.exit("no complete frame yet")
frames_xyz = np.array(frames_xyz)
out = dict(
    t=np.array(times), r_edges=edges, prof=np.array(profs), prof0=np.array(profs0),
    area_tri=np.array(areas), centre=np.array(cents), types=types, begin=begin, faces=faces,
    mean_half=frames_xyz[n // 2:].mean(axis=0), mean_quarter=frames_xyz[(3 * n) // 4:].mean(axis=0),
    last=frames_xyz[-1], dt=dt, interval=interval, side=side,
    a0_tri=a0_faces.sum(), a0_code=a0_code, k_area=k_area,
    area_cls=np.array(areas_cls), a0_cls=np.bincount(n_fixed, weights=a0_faces, minlength=4),
)
# r.m.s. deviation of each vertex's height about its own mean over the last half: the roughness.
out["rms_half"] = frames_xyz[n // 2:, :, 2].std(axis=0)
out["periodic"] = periodic
if periodic:
    rows = [box_by_iter[int(round(t / dt))] for t in times]
    for key in box.dtype.names:
        out["box_" + key] = np.array([float(row[key]) for row in rows])

if has_lattice:
    rows = [asm_by_iter[int(round(t / dt))] for t in times]
    for key in ("E_bond", "centroid_x", "centroid_y", "centroid_z", "translation_x", "translation_y",
                "translation_z", "max_bond_stretch", "active"):
        out["asm_" + key] = np.array([float(row[key]) for row in rows])
    # Lattice extent (rigid: constant) from the last proteins frame.
    try:
        last_iter = int(round(times[-1] / dt))
        monomers = []
        with open(os.path.join(run, "inputproteins.csv")) as handle:
            tag = f"{last_iter},"
            for line in handle:
                if line.startswith(tag):
                    monomers.append([float(v) for v in line.split(",")[2:5]])
        out["monomers_last"] = np.array(monomers)
    except OSError:
        pass

energy_path = os.path.join(run, "EnergyForce.csv")
if os.path.exists(energy_path):
    e = np.genfromtxt(energy_path, delimiter=",", skip_header=1)
    out["energy_first"] = e[: min(len(e), 2000)]
    m = (len(e) - 1) // interval
    if m > 0:
        # Row 0 is the configuration before any step; block k is iterations k*interval+1 .. (k+1)*interval,
        # that is, the interval ending at frame k+1 (t[k+1]).
        out["energy_blocks"] = e[1: 1 + m * interval].reshape(m, interval, e.shape[1]).mean(axis=1)
        out["energy_at_frames"] = e[interval::interval][:m]
        # Tension K (A - A0) / A0 per step from E_Area = K (A - A0)^2 / (2 A0), then the block mean:
        # the mean of |A - A0|, which is the mean of A - A0 wherever the offset is several times the
        # thermal width sqrt(kT A0 / K) (it is, in every K > 0 run of the set).
        out["sigma_blocks"] = np.sqrt(2.0 * k_area * e[1: 1 + m * interval, 1] / a0_code).reshape(m, interval).mean(axis=1)
    out["energy_columns"] = np.array(["E_Curvature", "E_Area", "E_Regularization", "E_HarmonicBond",
                                      "E_GagScaffolding", "E_IdealizedProteinLattice", "E_Total", "MeanForce"])
    out["finished"] = True
else:
    out["finished"] = False

np.savez_compressed(os.path.join(run, "reduced.npz"), **out)
mid = 0.5 * (edges[:-1] + edges[1:])
p = np.array(profs)
tail = p[(3 * n) // 4:].mean(axis=0)
print(f"{os.path.basename(run)}: {n} frames to {times[-1]:.0f} us, finished={out['finished']}; "
      f"mean height last quarter at r<6: {np.nanmean(tail[mid < 6]):.2f}, r 24-30: {np.nanmean(tail[(mid > 24) & (mid < 30)]):.2f}, "
      f"r 60-66: {np.nanmean(tail[(mid > 60) & (mid < 66)]):.2f} nm"
      + (f"; lattice lift {out['asm_translation_z'][-1]:.2f} nm, E_bond {out['asm_E_bond'][-1]:.1f}" if has_lattice else ""))
