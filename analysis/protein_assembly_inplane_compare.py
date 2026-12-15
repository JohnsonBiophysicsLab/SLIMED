#!/usr/bin/env python3
"""Compare height-only, in-plane and edge-flip membranes under the protein assembly.

    python analysis/protein_assembly_inplane_compare.py [--root ~/slimed_runs/protein_assembly_inplane]
        [--cases r25_rigid ...] [--variants z fixed flip] [--depth 2] [--tail 0.2]
        [--output <root>/comparison]

Reads the run directories `analysis/protein_assembly_inplane_runs.py` wrote
(<case>_z: membrane moves along z only; <case>_fixed: in-plane motion with
the connectivity fixed; <case>_flip: in-plane motion with edge flips) and, for
every run that has finished, measures over the last `--tail` fraction of its
frames (mean, with the frame-to-frame standard deviation):

  bud      height of the Loop limit surface over the lattice's centroid (limit
           points within 3 nm of it in xy) above the far-field mean, nm
  lift     rise of the lattice's centroid since the seed was placed, nm
  sagitta  highest minus lowest monomer, nm
  drift    lateral distance of the lattice's centroid from where it started, nm
  E_bond   membrane-monomer bond energy, kT, and the largest bond stretch, nm
  tilt     mean angle of the monomer -> bonded-vertex vector from the z axis,
           and its mean in-plane component, nm: zero-ish when the bond can
           only act vertically, larger when vertices are pulled sideways
  d_xy     r.m.s. in-plane displacement of the free control points since the
           start, over the sheet and under the lattice's footprint, nm
  n_foot   control points inside the lattice's footprint (its largest in-plane
           radius + lFace/2 about its centroid) relative to the flat lattice's
           count there: > 1 when membrane vertices are drawn under the cluster
  edge     mean control-edge length under the footprint / lFace
  mesh     smallest triangle altitude and the range of edge lengths among the
           free faces, nm (the altitude floor is 0.4 lFace)
  flips    accepted / attempted edge flips, the fraction of the starting
           mesh's free edges still present, the fraction of free vertices of
           valence 6
  rebind   fraction of frame-to-frame steps in which a monomer's bonded vertex
           changed

It prints the table, writes it as <output>.md, and draws two figures:
<output>_timeseries.png (bud height, lattice lift and lateral drift against
time, one row per case, one line per variant) and <output>_profiles.png (the
tail-averaged radial height profile of the limit surface about the lattice's
centroid, with the monomers raised by the bond's rest length).  The three
variants of a case share the seed, and the z-only and fixed-edge runs share
the vertical noise, so their difference is a paired one.  One seed per run: differences below the thermal
roughness (the std columns) are not significant.
"""

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from protein_assembly_limit_surface import AssemblyLimitRun  # noqa: E402

VARIANT_LABEL = {"z": "z only", "fixed": "in-plane, edges fixed", "flip": "in-plane, edge flips"}
VARIANT_COLOUR = {"z": "#7f7f7f", "fixed": "#1f77b4", "flip": "#d95f02"}
DEFAULT_CASES = ["r25_rigid", "r25_bonded", "r45_rigid", "r45_bonded",
                 "r109_rigid", "r109_bonded", "r109_bonded_stiff"]


def read_table(path):
    with open(path) as handle:
        header = [name.strip() for name in handle.readline().strip().split(",")]
    data = np.genfromtxt(path, delimiter=",", skip_header=1)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return {name: i for i, name in enumerate(header)}, data


def finished(directory):
    """True when the run wrote its final vertex file and its energy stayed finite."""
    return os.path.exists(os.path.join(directory, "inputvertex_final.csv"))


def face_geometry(xyz, faces):
    a, b, c = xyz[faces[:, 0]], xyz[faces[:, 1]], xyz[faces[:, 2]]
    lengths = np.stack([np.linalg.norm(b - a, axis=1), np.linalg.norm(c - b, axis=1),
                        np.linalg.norm(a - c, axis=1)], axis=1)
    area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    altitude = 2.0 * area / lengths.max(axis=1)
    return lengths, altitude


def measure(directory, depth, tail, stride):
    run = AssemblyLimitRun(directory, depth=depth)
    pc = run.protein_columns
    kT = float(run.params.get("KBT", 4.17))
    n = run.n_frames
    first_tail = int(round((1.0 - tail) * (n - 1)))
    frames = sorted(set(range(0, n, stride)) | set(range(first_tail, n)))
    xyz0 = run.frames[0]
    seed = run.proteins_at(0)
    start = seed[:, [pc["x"], pc["y"], pc["z"]]].mean(axis=0)

    series = {key: [] for key in ("t", "bud", "lift", "drift", "sagitta")}
    tail_rows = {key: [] for key in ("bud", "lift", "drift", "sagitta", "tilt", "bond_xy", "bond_len",
                                     "dxy_all", "dxy_foot", "n_foot", "edge_foot")}
    r_bins = np.arange(0.0, 0.47 * run.side, 2.5)
    profile, profile_n = np.zeros(len(r_bins) - 1), np.zeros(len(r_bins) - 1)
    monomer_r, monomer_h = [], []
    for k in frames:
        limit = run.limit_points(k)
        far = run.far_mean(k, limit)
        rows = run.proteins_at(k)
        p = rows[:, [pc["x"], pc["y"], pc["z"]]]
        centre = p.mean(axis=0)
        rho = np.hypot(limit[:, 0] - centre[0], limit[:, 1] - centre[1])
        bud = float(limit[rho < 3.0, 2].mean() - far)
        lift = float(centre[2] - start[2])
        drift = float(np.hypot(centre[0] - start[0], centre[1] - start[1]))
        sagitta = float(p[:, 2].max() - p[:, 2].min())
        series["t"].append(run.frame_iterations[k] * run.dt)
        for key, value in (("bud", bud), ("lift", lift), ("drift", drift), ("sagitta", sagitta)):
            series[key].append(value)
        if k < first_tail:
            continue
        xyz = run.frames[k]
        bond = xyz[rows[:, pc["vertex"]].astype(int)] - p
        length = np.linalg.norm(bond, axis=1)
        horizontal = np.hypot(bond[:, 0], bond[:, 1])
        footprint = np.hypot(p[:, 0] - centre[0], p[:, 1] - centre[1]).max() + 0.5 * run.lface
        under = run.free & (np.hypot(xyz[:, 0] - centre[0], xyz[:, 1] - centre[1]) < footprint)
        under0 = run.free & (np.hypot(xyz0[:, 0] - centre[0], xyz0[:, 1] - centre[1]) < footprint)
        dxy = np.hypot(xyz[:, 0] - xyz0[:, 0], xyz[:, 1] - xyz0[:, 1])
        edges = run.control_edges_at(k)
        e_under = under[edges].all(axis=1)
        e_len = np.linalg.norm(xyz[edges[:, 0]] - xyz[edges[:, 1]], axis=1)
        for key, value in (("bud", bud), ("lift", lift), ("drift", drift), ("sagitta", sagitta),
                           ("tilt", float(np.degrees(np.arctan2(horizontal, np.abs(bond[:, 2]))).mean())),
                           ("bond_xy", float(horizontal.mean())), ("bond_len", float(length.mean())),
                           ("dxy_all", float(np.sqrt((dxy[run.free] ** 2).mean()))),
                           ("dxy_foot", float(np.sqrt((dxy[under] ** 2).mean())) if under.any() else np.nan),
                           ("n_foot", under.sum() / max(1, under0.sum())),
                           ("edge_foot", float(e_len[e_under].mean() / run.lface) if e_under.any() else np.nan)):
            tail_rows[key].append(value)
        which = np.digitize(rho, r_bins) - 1
        ok = (which >= 0) & (which < len(profile))
        profile += np.bincount(which[ok], weights=limit[ok, 2] - far, minlength=len(profile))
        profile_n += np.bincount(which[ok], minlength=len(profile))
        monomer_r.append(np.hypot(p[:, 0] - centre[0], p[:, 1] - centre[1]))
        monomer_h.append(p[:, 2] - far)

    # Mesh quality and fluidity at the last frame.
    k = n - 1
    xyz, faces = run.frames[k], run.faces_at(k)
    free_faces = faces[run.free[faces].all(axis=1)]
    lengths, altitude = face_geometry(xyz, free_faces)
    edges0 = {tuple(e) for e in run.control_edges_at(0) if run.free[e].all()}
    edges1 = {tuple(e) for e in run.control_edges_at(k)}
    valence = np.bincount(run.control_edges_at(k).ravel(), minlength=run.n_vertices)[run.free]
    interior = run.free & ~np.isin(np.arange(run.n_vertices),
                                   np.unique(run.control_edges_at(0)[~run.free[run.control_edges_at(0)].all(axis=1)]))
    valence_in = np.bincount(run.control_edges_at(k).ravel(), minlength=run.n_vertices)[interior]
    accepted = attempts = 0
    flip_file = os.path.join(directory, f"{run.prefix}EdgeFlips.csv")
    if os.path.exists(flip_file) and os.path.getsize(flip_file) > 0:
        columns, flips = read_table(flip_file)
        attempts = len(flips)
        accepted = int(flips[:, columns["accepted"]].sum())
    # Rebinding between consecutive frames.
    changes = steps = 0
    P = run.proteins
    order = np.lexsort((P[:, pc["iteration"]], P[:, pc["monomer"]]))
    Q = P[order]
    same = Q[1:, pc["monomer"]] == Q[:-1, pc["monomer"]]
    changes = int(((Q[1:, pc["vertex"]] != Q[:-1, pc["vertex"]]) & same).sum())
    steps = int(same.sum())

    log_columns, log = read_table(os.path.join(directory, f"{run.prefix}assembly.csv"))
    tail_log = log[int(round((1.0 - tail) * (len(log) - 1))):]
    energy = np.genfromtxt(os.path.join(directory, "EnergyForce.csv"), delimiter=",", skip_header=1)
    e_total = energy[:, 6]

    def stat(key):
        values = np.array(tail_rows[key], float)
        return float(np.nanmean(values)), float(np.nanstd(values))

    result = {key: stat(key) for key in tail_rows}
    result.update({
        "run": run, "series": {key: np.array(value) for key, value in series.items()},
        "profile_r": 0.5 * (r_bins[1:] + r_bins[:-1]), "profile_h": profile / np.maximum(profile_n, 1),
        "monomer_r": np.concatenate(monomer_r), "monomer_h": np.concatenate(monomer_h),
        "assembled": int(log[-1, log_columns["active"]]), "n_monomers": run.n_monomers,
        "E_bond": float(tail_log[:, log_columns["E_bond"]].mean() / kT),
        "E_lattice": float(tail_log[:, log_columns["E_lattice"]].mean() / kT),
        "stretch": float(tail_log[:, log_columns["max_bond_stretch"]].mean()),
        "min_altitude": float(altitude.min()), "edge_min": float(lengths.min()), "edge_max": float(lengths.max()),
        "accepted": accepted, "attempts": attempts,
        "survival": len(edges0 & edges1) / max(1, len(edges0)),
        "valence6": float((valence_in == 6).mean()) if valence_in.size else float((valence == 6).mean()),
        "rebind": changes / max(1, steps),
        "finite": bool(np.isfinite(e_total).all() and np.abs(e_total).max() < 1e7),
        "t_end": run.frame_iterations[-1] * run.dt,
    })
    return result


def pm(value, digits=2):
    return f"{value[0]:.{digits}f} ± {value[1]:.{digits}f}"


def table(results, cases, variants):
    lines = ["| case | membrane | N | bud (nm) | lift (nm) | sagitta (nm) | drift (nm) | E_bond (kT) | max stretch (nm) "
             "| bond tilt (deg) | bond xy (nm) | d_xy sheet / footprint (nm) | n_foot | edge/lFace | min alt (nm) "
             "| edges (nm) | flips acc/att | edges kept | valence 6 | rebind |",
             "|" + "---|" * 20]
    for case in cases:
        for variant in variants:
            r = results.get((case, variant))
            if r is None:
                continue
            flips = f"{r['accepted']}/{r['attempts']}" if r["attempts"] else "-"
            lines.append(
                f"| {case} | {VARIANT_LABEL[variant]}{'' if r['finite'] else ' (DIVERGED)'} | {r['assembled']}/{r['n_monomers']} "
                f"| {pm(r['bud'])} | {pm(r['lift'])} | {pm(r['sagitta'])} | {pm(r['drift'])} | {r['E_bond']:.1f} "
                f"| {r['stretch']:.2f} | {pm(r['tilt'], 1)} | {pm(r['bond_xy'])} "
                f"| {r['dxy_all'][0]:.2f} / {r['dxy_foot'][0]:.2f} | {pm(r['n_foot'])} | {pm(r['edge_foot'])} "
                f"| {r['min_altitude']:.2f} | {r['edge_min']:.2f}-{r['edge_max']:.2f} | {flips} "
                f"| {r['survival']:.2f} | {r['valence6']:.2f} | {r['rebind']:.2f} |")
    return "\n".join(lines)


def figures(results, cases, variants, output):
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams.update({"font.family": "Arial", "font.size": 12})
    import matplotlib.pyplot as plt

    present = [case for case in cases if any((case, v) in results for v in variants)]
    quantities = [("bud", "bud height (nm)"), ("lift", "lattice lift (nm)"), ("drift", "lateral drift (nm)")]
    fig, axes = plt.subplots(len(present), 3, figsize=(13, 2.6 * len(present)), squeeze=False, sharex="row")
    for i, case in enumerate(present):
        for j, (key, label) in enumerate(quantities):
            ax = axes[i, j]
            for variant in variants:
                r = results.get((case, variant))
                if r is None:
                    continue
                ax.plot(r["series"]["t"], r["series"][key], color=VARIANT_COLOUR[variant], lw=1.2,
                        label=VARIANT_LABEL[variant])
            ax.set_ylabel(label)
            ax.text(0.02, 0.95, case, transform=ax.transAxes, ha="left", va="top", fontsize=11)
            if i == len(present) - 1:
                ax.set_xlabel("time (µs)")
    axes[0, 0].legend(loc="lower right", fontsize=9, frameon=False)
    fig.tight_layout()
    fig.savefig(output + "_timeseries.png", dpi=130)
    plt.close(fig)

    columns = min(4, len(present))
    rows = int(np.ceil(len(present) / columns))
    fig, axes = plt.subplots(rows, columns, figsize=(4.2 * columns, 3.4 * rows), squeeze=False)
    for index, case in enumerate(present):
        ax = axes[index // columns, index % columns]
        for variant in variants:
            r = results.get((case, variant))
            if r is None:
                continue
            ax.plot(r["profile_r"], r["profile_h"], color=VARIANT_COLOUR[variant], lw=1.6, label=VARIANT_LABEL[variant])
            # The monomers, raised by the bond's rest length so that they lie
            # on the membrane they would hold with every bond relaxed.
            ax.scatter(r["monomer_r"][::7], r["monomer_h"][::7] + r["run"].lbond, s=3,
                       color=VARIANT_COLOUR[variant], alpha=0.25)
        ax.set_xlabel("distance from the lattice centre (nm)")
        ax.set_ylabel("height above the far field (nm)")
        ax.text(0.97, 0.95, case, transform=ax.transAxes, ha="right", va="top", fontsize=11)
    axes[0, 0].legend(loc="center right", fontsize=9, frameon=False)
    for index in range(len(present), rows * columns):
        axes[index // columns, index % columns].axis("off")
    fig.tight_layout()
    fig.savefig(output + "_profiles.png", dpi=130)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--root", default=os.path.expanduser("~/slimed_runs/protein_assembly_inplane"))
    parser.add_argument("--cases", nargs="*", default=DEFAULT_CASES)
    parser.add_argument("--variants", nargs="*", default=["z", "fixed", "flip"])
    parser.add_argument("--depth", type=int, default=2)
    parser.add_argument("--tail", type=float, default=0.2)
    parser.add_argument("--stride", type=int, default=5, help="frame stride of the time series")
    parser.add_argument("--output", default=None)
    args = parser.parse_args()

    results = {}
    for case in args.cases:
        for variant in args.variants:
            directory = os.path.join(args.root, f"{case}_{variant}")
            if not finished(directory):
                print(f"  {case}_{variant}: not finished, skipped", flush=True)
                continue
            results[(case, variant)] = measure(directory, args.depth, args.tail, args.stride)
            print(f"  {case}_{variant}: measured", flush=True)
    if not results:
        print("no finished run")
        return 1
    text = table(results, args.cases, args.variants)
    output = args.output or os.path.join(args.root, "comparison")
    with open(output + ".md", "w") as handle:
        handle.write(f"Tail = last {args.tail:.0%} of each run's frames; mean ± frame-to-frame std.\n\n" + text + "\n")
    print(text)
    figures(results, args.cases, args.variants, output)
    print(f"wrote {output}.md, {output}_timeseries.png, {output}_profiles.png")
    return 0


if __name__ == "__main__":
    sys.exit(main())
