#!/usr/bin/env python3
"""Reduce one run of the implicit-assembly campaign to reduced.npz (works on a run in progress).

    python reduce.py <run dir> [--tail 0.5] [--depth N] [--stride N] [--budradius 5.0]

Per trajectory frame (meshpoint<prefix>.csv, first line = the initial configuration):
  t          us
  bud        height of the Loop limit surface over the lattice's centroid (limit points within
             --budradius nm of it in xy) above the far field (free vertices beyond 0.35 side), nm
  rim        the same at the lattice's rim (|rho - R_lattice| < budradius): the membrane at the edge
  lift       rise of the lattice centroid since the seed was placed, nm (inputassembly.csv)
  drift      lateral distance of the centroid from where it started, nm
  sagitta    highest minus lowest monomer, nm (inputproteins.csv)
  nn_max     the largest nearest-neighbour distance among the assembled monomers, nm: a lattice
             that has come apart shows here
  active, E_bond, E_lattice, max_stretch, cg (CG iterations per relaxation), from inputassembly.csv
  E_bend     the bending energy, pN.nm: the per-face file (localOutput = true) summed per frame,
             else EnergyForce.csv (only there when the run has ended) block-averaged per frame
             interval (E_bend_steps, one per step, is kept too)
  E_mesh     the mesh-term energy the same way where available
Tail statistics (mean, std over the last --tail of the frames), the mesh health at the last frame
(smallest free-face altitude and the free edge range), the assembled count the log reports, whether
every energy stayed finite, and the throughput (time.txt of the local driver or timing.txt of the
cluster job: steps per second).
"""

import argparse
import glob
import json
import os
import re
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from protein_assembly_limit_surface import AssemblyLimitRun  # noqa: E402
from protein_assembly_inplane_compare import face_geometry, read_table  # noqa: E402

KT = 4.17


def read_log(directory):
    out = {"assembled": None, "complete": False, "diverged": False, "substeps": None, "finished": False}
    path = os.path.join(directory, "run.log")
    if not os.path.exists(path):
        return out
    with open(path, errors="replace") as handle:
        for line in handle:
            m = re.search(r"Protein assembly: (\d+) of (\d+) monomers assembled", line)
            if m:
                out["assembled"] = int(m.group(1))
                out["complete"] = "lattice is complete" in line
                out["finished"] = True
            if "diverg" in line.lower() or "not finite" in line.lower():
                out["diverged"] = True
            m = re.search(r"meshForceSubsteps = (\d+)", line)
            if m:
                out["substeps"] = int(m.group(1))
    return out


def throughput(directory, steps_done, dt):
    """Steps per second from time.txt (local driver) or timing.txt (cluster heartbeat)."""
    local = os.path.join(directory, "time.txt")
    if os.path.exists(local):
        m = re.search(r"after (\d+) s", open(local).read())
        if m and int(m.group(1)) > 0:
            return steps_done / float(m.group(1)), "time.txt"
    beat = os.path.join(directory, "timing.txt")
    if os.path.exists(beat):
        rows = np.array([[float(v) for v in l.split()[:2]] for l in open(beat) if len(l.split()) >= 2])
        if len(rows) >= 2 and rows[-1, 1] > rows[0, 1]:
            # columns: epoch seconds, iteration reached
            slope = np.polyfit(rows[:, 0], rows[:, 1], 1)[0]
            return float(slope), "timing.txt"
    return float("nan"), None


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run")
    parser.add_argument("--prefix", default="input")
    parser.add_argument("--tail", type=float, default=0.5)
    parser.add_argument("--depth", type=int, default=None, help="limit-surface depth (default 2, 3 at lFace >= 15)")
    parser.add_argument("--stride", type=int, default=None, help="frame stride for the series (default: ~300 frames)")
    parser.add_argument("--budradius", type=float, default=5.0)
    parser.add_argument("--out", default=None)
    args = parser.parse_args()
    directory = args.run.rstrip("/")

    run = AssemblyLimitRun(directory, args.prefix, depth=args.depth or (3 if float(
        open(os.path.join(directory, "input.params")).read().split("lFace =")[1].split()[0]) >= 15 else 2))
    pc = run.protein_columns
    n = run.n_frames
    dt, interval = run.dt, run.interval
    stride = args.stride or max(1, n // 300)
    first_tail = int(round((1.0 - args.tail) * (n - 1)))
    frames = sorted(set(range(0, n, stride)) | set(range(first_tail, n, max(1, stride // 2))) | {n - 1})

    log_columns, log = read_table(os.path.join(directory, f"{args.prefix}assembly.csv"))
    log_it = log[:, log_columns["iteration"]]
    assembly_at = {int(it): i for i, it in enumerate(log_it)}

    series = {k: [] for k in ("t", "frame", "bud", "rim", "lift", "drift", "sagitta", "nn_max", "active",
                              "E_bond", "E_lattice", "max_stretch", "cg")}
    seed_rows = run.proteins_at(0)
    start = seed_rows[:, [pc["x"], pc["y"], pc["z"]]].mean(axis=0)
    R_lat = 23.3  # the 109-mer's in-plane radius, nm
    for k in frames:
        it = int(run.frame_iterations[k])
        rows = run.proteins_at(k)
        if len(rows) == 0:
            continue
        p = rows[:, [pc["x"], pc["y"], pc["z"]]]
        centre = p.mean(axis=0)
        limit = run.limit_points(k)
        far = run.far_mean(k, limit)
        rho = np.hypot(limit[:, 0] - centre[0], limit[:, 1] - centre[1])
        near = rho < args.budradius
        bud = float(limit[near, 2].mean() - far) if near.any() else np.nan
        at_rim = np.abs(rho - R_lat) < args.budradius
        rim = float(limit[at_rim, 2].mean() - far) if at_rim.any() else np.nan
        if len(p) > 1:
            d = np.linalg.norm(p[:, None] - p[None], axis=-1)
            d[np.arange(len(p)), np.arange(len(p))] = np.inf
            nn_max = float(d.min(axis=1).max())
        else:
            nn_max = 0.0
        row = log[assembly_at[it]] if it in assembly_at else None
        series["t"].append(it * dt)
        series["frame"].append(k)
        series["bud"].append(bud)
        series["rim"].append(rim)
        series["lift"].append(float(centre[2] - start[2]))
        series["drift"].append(float(np.hypot(centre[0] - start[0], centre[1] - start[1])))
        series["sagitta"].append(float(p[:, 2].max() - p[:, 2].min()))
        series["nn_max"].append(nn_max)
        series["active"].append(len(p))
        for key, col in (("E_bond", "E_bond"), ("E_lattice", "E_lattice"), ("max_stretch", "max_bond_stretch"),
                         ("cg", "solver_iterations_mean")):
            series[key].append(float(row[log_columns[col]]) if row is not None and col in log_columns else np.nan)
    S = {k: np.array(v, float) for k, v in series.items()}

    # Energies per frame.
    E_bend = E_mesh = None
    E_bend_steps = None
    face_file = os.path.join(directory, f"faceenergy{args.prefix}.csv")
    if os.path.exists(face_file) and os.path.getsize(face_file) > 0:
        eb, em = [], []
        with open(face_file) as handle:
            for line in handle:
                vals = np.array(line.rstrip(",\n").split(","), float)
                if vals.size % 4:
                    break
                vals = vals.reshape(-1, 4)
                eb.append(vals[:, 0].sum())
                em.append(vals[:, 1].sum())
        E_bend, E_mesh = np.array(eb), np.array(em)
    energy_file = os.path.join(directory, "EnergyForce.csv")
    if os.path.exists(energy_file) and os.path.getsize(energy_file) > 0:
        E = np.genfromtxt(energy_file, delimiter=",", skip_header=1)
        if E.ndim == 2 and len(E) > 1:
            E_bend_steps = E[:, 0]
            if E_bend is None:
                # Block means over each frame interval (row i = after step i; row 0 = the start).
                nb = len(E) // interval
                E_bend = np.array([E[0, 0]] + [E[1 + b * interval: 1 + (b + 1) * interval, 0].mean() for b in range(nb)])
                E_mesh = np.array([E[0, 2]] + [E[1 + b * interval: 1 + (b + 1) * interval, 2].mean() for b in range(nb)])
            finite_all = bool(np.isfinite(E[:, 6]).all())
        else:
            finite_all = True
    else:
        finite_all = True
    finite_all = finite_all and bool(np.isfinite(S["E_bond"][~np.isnan(S["E_bond"])]).all()) and bool(
        np.isfinite(run.frames[-1]).all())

    # Mesh health at the last frame.
    k = n - 1
    xyz, faces = run.frames[k], run.faces_at(k)
    free_faces = faces[run.free[faces].all(axis=1)]
    lengths, altitude = face_geometry(xyz, free_faces)

    info = read_log(directory)
    if info["substeps"] is None:
        m = re.search(r"meshForceSubsteps\s*=\s*(\d+)", open(os.path.join(directory, "input.params")).read())
        info["substeps"] = int(m.group(1)) if m else 1
    tail = S["t"] >= S["t"][first_tail < len(S["t"]) and np.searchsorted(S["frame"], first_tail) or 0]
    tail_mask = S["frame"] >= first_tail

    def stat(key, arr=None):
        v = (S[key] if arr is None else arr)[tail_mask if arr is None else slice(None)]
        v = v[np.isfinite(v)]
        return (float(v.mean()), float(v.std())) if v.size else (np.nan, np.nan)

    e_tail = None
    if E_bend is not None and len(E_bend) > 1:
        e_tail = E_bend[int(round((1.0 - args.tail) * (len(E_bend) - 1))):]
    steps_done = int(run.frame_iterations[-1])
    sps, sps_source = throughput(directory, steps_done, dt)
    summary = {
        "run": os.path.basename(directory),
        "lFace": run.lface, "dt": dt, "steps_done": steps_done, "t_end_us": steps_done * dt,
        "frames": n, "substeps": info["substeps"],
        "bud": stat("bud"), "rim": stat("rim"), "lift": stat("lift"), "drift": stat("drift"),
        "sagitta": stat("sagitta"), "nn_max": stat("nn_max"),
        "E_bond_kT": tuple(x / KT for x in stat("E_bond")),
        "E_lattice_kT": tuple(x / KT for x in stat("E_lattice")),
        "max_stretch": stat("max_stretch"), "cg": stat("cg"),
        "E_bend_kT": (float(e_tail.mean() / KT), float(e_tail.std() / KT)) if e_tail is not None else (np.nan, np.nan),
        "E_bend_source": "faceenergy" if os.path.exists(face_file) and os.path.getsize(face_file) > 0 else (
            "EnergyForce" if E_bend is not None else None),
        "min_altitude": float(altitude.min()), "min_altitude_over_lface": float(altitude.min() / run.lface),
        "edge_min": float(lengths.min()), "edge_max": float(lengths.max()),
        "edge_min_over_lface": float(lengths.min() / run.lface), "edge_max_over_lface": float(lengths.max() / run.lface),
        "assembled_log": info["assembled"], "complete": info["complete"], "finished": info["finished"],
        "diverged": info["diverged"], "finite": finite_all and not info["diverged"],
        "active_last": int(S["active"][-1]),
        "steps_per_s": sps, "steps_per_s_source": sps_source,
        "n_free_vertices": int(run.free.sum()), "n_faces": int(len(faces)),
    }
    out = args.out or os.path.join(directory, "reduced.npz")
    np.savez(out, E_bend=E_bend if E_bend is not None else np.array([]),
             E_mesh=E_mesh if E_mesh is not None else np.array([]),
             E_bend_steps=E_bend_steps if E_bend_steps is not None else np.array([]),
             frame_interval=interval, summary=json.dumps(summary, default=float), **S)
    print(json.dumps(summary, indent=1, default=float))
    return 0


if __name__ == "__main__":
    sys.exit(main())
