"""Reduce a thermal-vesicle run to the spherical-harmonic amplitudes of its limit surface.

    python vesicle_reduce.py <run dir> <out.npz> [--lmax 20] [--workers 4] [--geometry-every 10]

The shape of a quasi-spherical vesicle is written about its own centre as

    r(theta, phi) = R0 [ 1 + sum_{l >= 1} sum_m u_lm Y_lm(theta, phi) ]

with real orthonormal spherical harmonics Y_lm. Per trajectory frame this script

1. reads the control net and the connectivity in force at that frame (a fluid run writes a
   face file whenever a flip changed it);
2. subdivides the net once with SLIMED's own Loop rules and pushes every vertex of the
   refined net to the limit surface (`membrane_fluid_surface.SubdividedSurface`), which gives
   about four times as many points on the limit surface as the mesh has vertices, whatever
   the valences are;
3. fits r(theta, phi) of those points by weighted least squares with every Y_lm up to
   `lmax` (weights: the solid angle each point stands for), about the centroid of the
   enclosed volume -- the centre about which the l = 1 terms, a translation and not a
   shape, vanish to first order;
4. stores u_lm = a_lm / R0 with R0 the l = 0 term (the mean radius of that frame).

Every `geometry-every`-th frame it also measures the area and the enclosed volume of the
limit surface: those of the once- and twice-subdivided limit nets, Richardson-extrapolated
(the polyhedral deficit falls as the edge squared), so that the area strain -- a few 1e-3 --
is not lost in a 1e-3 discretisation deficit.

The output needs nothing but numpy to read.
"""
from __future__ import annotations

import argparse
import glob
import multiprocessing
import os
import sys

# One BLAS thread per worker process, set before numpy loads: the per-frame matrices are small,
# and a threaded BLAS in every worker on a busy machine spends its time waiting on itself
# (measured: 2.2 s of CPU per frame threaded, 0.09 s with one thread).
for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np
from scipy.linalg import cho_factor, cho_solve

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from membrane_fluid_surface import SubdividedSurface  # noqa: E402


# --------------------------------------------------------------------------------------
# real spherical harmonics
# --------------------------------------------------------------------------------------
def mode_table(lmax: int):
    """(l, m) of every real harmonic up to lmax, in the column order of `real_sph_harm`."""
    l = np.concatenate([np.full(2 * k + 1, k) for k in range(lmax + 1)])
    m = np.concatenate([np.arange(-k, k + 1) for k in range(lmax + 1)])
    return l, m


def real_sph_harm(lmax: int, unit: np.ndarray) -> np.ndarray:
    """Real orthonormal Y_lm at unit vectors (n, 3): columns ordered l = 0..lmax, m = -l..l.

    m > 0: sqrt(2) P_lm cos(m phi); m < 0: sqrt(2) P_l|m| sin(|m| phi); m = 0: P_l0, with P_lm the
    associated Legendre functions normalised over the sphere, built by the standard three-term
    recurrence in l (stable at any l, and two hundred vector operations in all).
    """
    z = np.clip(unit[:, 2], -1.0, 1.0)
    s = np.sqrt(1.0 - z * z)
    phi = np.arctan2(unit[:, 1], unit[:, 0])
    out = np.empty((len(unit), (lmax + 1) ** 2))
    column = lambda l, m: l * l + l + m                  # noqa: E731
    p_mm = np.full(len(unit), np.sqrt(1.0 / (4 * np.pi)))
    for m in range(lmax + 1):
        if m > 0:
            p_mm = np.sqrt((2 * m + 1) / (2 * m)) * s * p_mm
        cos_m, sin_m = (np.sqrt(2.0) * np.cos(m * phi), np.sqrt(2.0) * np.sin(m * phi)) if m else (1.0, 0.0)
        below, here = None, p_mm
        for l in range(m, lmax + 1):
            if l == m + 1:
                below, here = here, np.sqrt(2 * m + 3) * z * here
            elif l > m + 1:
                a = np.sqrt((4 * l * l - 1) / (l * l - m * m))
                b = np.sqrt(((l - 1) ** 2 - m * m) / (4 * (l - 1) ** 2 - 1))
                below, here = here, a * (z * here - b * below)
            out[:, column(l, m)] = here * cos_m
            if m:
                out[:, column(l, -m)] = here * sin_m
    return out


# --------------------------------------------------------------------------------------
# geometry of a triangulated closed surface
# --------------------------------------------------------------------------------------
def area_volume_centroid(points: np.ndarray, faces: np.ndarray):
    a, b, c = points[faces[:, 0]], points[faces[:, 1]], points[faces[:, 2]]
    normal = np.cross(b - a, c - a)
    area = 0.5 * np.linalg.norm(normal, axis=1).sum()
    tet = np.einsum("ij,ij->i", a, np.cross(b, c)) / 6.0
    volume = tet.sum()
    centroid = ((a + b + c) / 4.0 * tet[:, None]).sum(axis=0) / volume
    return area, volume, centroid


def vertex_solid_angles(unit: np.ndarray, faces: np.ndarray) -> np.ndarray:
    """A third of the area of every adjacent triangle of the points projected on the unit sphere."""
    a, b, c = unit[faces[:, 0]], unit[faces[:, 1]], unit[faces[:, 2]]
    tri = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    w = np.zeros(len(unit))
    for k in range(3):
        np.add.at(w, faces[:, k], tri / 3.0)
    return w


def fit_shape(points: np.ndarray, faces: np.ndarray, lmax: int, centre: np.ndarray):
    """Least-squares harmonic coefficients a_lm (nm) of r(Omega) about `centre`.

    Weighted by the solid angle each point stands for. About the centroid of the enclosed
    volume the l = 1 terms are of second order in the amplitudes (to first order the centroid
    is where they vanish), and what they leave in l >= 2 is of third order, so the centroid
    is the centre and no iteration is needed; the l = 1 coefficients are kept as a check.
    """
    rel = points - centre
    r = np.linalg.norm(rel, axis=1)
    unit = rel / r[:, None]
    w = vertex_solid_angles(unit, faces)
    Y = real_sph_harm(lmax, unit)
    Yw = Y * w[:, None]
    return cho_solve(cho_factor(Y.T @ Yw), Yw.T @ r)


# --------------------------------------------------------------------------------------
# a run
# --------------------------------------------------------------------------------------
def read_params(path: str) -> dict:
    out = {}
    with open(path) as fh:
        for line in fh:
            line = line.split("#", 1)[0].strip()
            if "=" in line:
                key, value = (s.strip() for s in line.split("=", 1))
                out[key] = value
    return out


def read_faces(path: str) -> np.ndarray:
    return np.loadtxt(path, delimiter=",", dtype=int, usecols=(0, 1, 2), ndmin=2)


def read_trajectory(path: str, n_vertices: int) -> np.ndarray:
    import pandas as pd

    table = pd.read_csv(path, header=None, usecols=range(3 * n_vertices), dtype=np.float64, engine="c").to_numpy()
    # A run that is still writing may end on a half-written row, which reads as NaN.
    table = table[np.isfinite(table).all(axis=1)]
    return table.reshape(len(table), n_vertices, 3)


def face_frame_index(run_dir: str, prefix: str = "input"):
    """iteration -> path of the face file written at that iteration."""
    out = {}
    for path in glob.glob(os.path.join(run_dir, f"{prefix}face_*.csv")):
        tag = os.path.basename(path)[len(prefix) + 5:-4]
        if tag.isdigit():
            out[int(tag)] = path
    return out


_STATE = {}


def _reduce_chunk(args):
    lo, hi = args
    s = _STATE
    lmax = s["lmax"]
    n_modes = (lmax + 1) ** 2
    u = np.empty((hi - lo, n_modes), np.float32)
    radius = np.empty(hi - lo)
    centre = np.empty((hi - lo, 3))
    geometry = []
    faces = None
    surface = surface2 = None
    current = None
    for k, frame in enumerate(range(lo, hi)):
        iteration = frame * s["interval"]
        usable = s["face_iterations"][s["face_iterations"] <= iteration]
        key = int(usable.max()) if usable.size else -1
        if key != current:
            faces = read_faces(s["face_files"][key]) if key >= 0 else s["base_faces"]
            surface = SubdividedSurface(faces, s["n_vertices"], levels=1)
            surface2 = None
            current = key
        control = s["coords"][frame]
        points = surface.limit_points(control)
        area1, volume1, centroid = area_volume_centroid(points, surface.faces)
        coeff = fit_shape(points, surface.faces, lmax, centroid)
        r0 = coeff[0] / np.sqrt(4 * np.pi)
        u[k] = coeff / r0
        radius[k], centre[k] = r0, centroid
        if frame % s["geometry_every"] == 0:
            if surface2 is None:
                surface2 = SubdividedSurface(faces, s["n_vertices"], levels=2)
            area2, volume2, _ = area_volume_centroid(surface2.limit_points(control), surface2.faces)
            geometry.append((frame, area2 + (area2 - area1) / 3.0, volume2 + (volume2 - volume1) / 3.0))
    return lo, u, radius, centre, geometry


def reduce_run(run_dir: str, lmax: int = 20, workers: int = 4, geometry_every: int = 10, prefix: str = "input",
               max_frames: int | None = None) -> dict:
    params = read_params(os.path.join(run_dir, f"{prefix}.params"))
    base_faces = read_faces(os.path.join(run_dir, f"{prefix}face.csv"))
    n_vertices = int(base_faces.max()) + 1
    coords = read_trajectory(os.path.join(run_dir, f"meshpoint{prefix}.csv"), n_vertices)
    if max_frames is not None:
        coords = coords[:max_frames]
    n_frames = len(coords)
    interval = int(params["meshpointOutputInterval"])
    face_files = face_frame_index(run_dir, prefix)

    _STATE.update(lmax=lmax, interval=interval, coords=coords, base_faces=base_faces, n_vertices=n_vertices,
                  face_files=face_files, face_iterations=np.array(sorted(face_files), dtype=np.int64),
                  geometry_every=geometry_every)
    edges = np.linspace(0, n_frames, max(1, min(workers * 8, n_frames // 50 + 1)) + 1).astype(int)
    chunks = [(a, b) for a, b in zip(edges[:-1], edges[1:]) if b > a]
    if workers > 1:
        # fork, so that the trajectory read above is shared with the workers and not pickled
        with multiprocessing.get_context("fork").Pool(workers) as pool:
            parts = pool.map(_reduce_chunk, chunks)
    else:
        parts = [_reduce_chunk(c) for c in chunks]
    parts.sort(key=lambda p: p[0])

    l, m = mode_table(lmax)
    geometry = np.array([g for p in parts for g in p[4]])
    energy = np.genfromtxt(os.path.join(run_dir, "EnergyForce.csv"), delimiter=",", skip_header=1)
    dt = float(params["timeStep"])
    with open(os.path.join(run_dir, f"{prefix}.params")) as fh:
        params_text = fh.read()
    return dict(
        u_lm=np.concatenate([p[1] for p in parts]), l=l.astype(np.int16), m=m.astype(np.int16),
        radius_nm=np.concatenate([p[2] for p in parts]), centre_nm=np.concatenate([p[3] for p in parts]),
        geometry_frame=geometry[:, 0].astype(np.int64), area_nm2=geometry[:, 1], volume_nm3=geometry[:, 2],
        # EnergyForce.csv: row 0 is the starting configuration, row k the state after step k
        energy_curvature=energy[0::interval, 0][:n_frames], energy_area=energy[0::interval, 1][:n_frames],
        time_step_us=dt, frame_interval_steps=interval, n_vertices=n_vertices,
        kc_pN_nm=float(params["kcMembraneBending"]), kbt_pN_nm=float(params["KBT"]),
        ka_pN_per_nm=float(params["usMembraneStretching"]), kv_pN_per_nm2=float(params["uvVolumeConstraint"]),
        diff_const_nm2_per_us=float(params["diffConst"]), l_face_nm=float(params["lFace"]),
        radius_target_nm=float(params["rSphere"]), edge_flips=params.get("edgeFlipEnabled", "false") == "true",
        input_params=params_text,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("run_dir")
    parser.add_argument("out")
    parser.add_argument("--lmax", type=int, default=20)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--geometry-every", type=int, default=10)
    parser.add_argument("--max-frames", type=int, default=None)
    args = parser.parse_args()
    result = reduce_run(args.run_dir, args.lmax, args.workers, args.geometry_every, max_frames=args.max_frames)
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    np.savez_compressed(args.out, **result)
    u, l = result["u_lm"], result["l"]
    print(f"{args.run_dir}: {len(u)} frames, {result['n_vertices']} vertices, mean radius "
          f"{result['radius_nm'].mean():.3f} nm, r.m.s. u_1m {np.sqrt((u[:, l == 1] ** 2).mean()):.1e} against "
          f"u_2m {np.sqrt((u[:, l == 2] ** 2).mean()):.1e} -> {args.out}")


if __name__ == "__main__":
    main()
