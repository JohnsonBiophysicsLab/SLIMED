#!/usr/bin/env python3
"""Crack opening, lattice lift and energies of a cracked-cap run.

    python crack_report.py <run dir> <lattice dir> [--output <png>]

Reads inputproteins.csv (monomer positions per frame), inputassembly.csv
(E_bond, E_lattice) and the cracked JSON's broken edges (lattice_ref.json
metadata).  Panels: the distance across every broken bond relative to its
initial value (mean and the widest), the lattice centroid height and the
membrane height under the apex above the far field, and the bond / lattice
energies.  Prints a short table of the start, the middle and the tail.
"""

import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from protein_assembly_limit_surface import AssemblyLimitRun, read_proteins  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run")
    p.add_argument("lattice_dir")
    p.add_argument("--depth", type=int, default=2)
    p.add_argument("--output", default=None)
    a = p.parse_args()

    with open(os.path.join(a.lattice_dir, "lattice_ref.json")) as handle:
        broken = np.array(json.load(handle)["metadata"]["broken_edges"], dtype=int)
    edges = np.loadtxt(os.path.join(a.lattice_dir, "edges.csv"), delimiter=",", skiprows=1, dtype=int)
    run = AssemblyLimitRun(a.run, depth=a.depth)
    pc, prot = run.protein_columns, run.proteins
    t = run.frame_iterations * run.dt

    # Monomer positions per frame (complete frames only).
    gap, gap_max, bond_len, centroid_z, apex_h, n_active = [], [], [], [], [], []
    for k, it in enumerate(run.frame_iterations):
        rows = prot[prot[:, pc["iteration"]] == it]
        n_active.append(len(rows))
        pos = {int(m): r for m, r in zip(rows[:, pc["monomer"]], rows[:, [pc["x"], pc["y"], pc["z"]]])}
        d = np.array([np.linalg.norm(pos[i] - pos[j]) for i, j in broken if i in pos and j in pos])
        gap.append(d)
        l = np.array([np.linalg.norm(pos[i] - pos[j]) for i, j in edges if i in pos and j in pos])
        bond_len.append(l)
        centroid_z.append(rows[:, pc["z"]].mean() if len(rows) else np.nan)
        limit = run.limit_points(k)
        far = run.far_mean(k, limit)
        if len(rows):
            apex = rows[np.argmax(rows[:, pc["z"]])]
            r2 = (limit[:, 0] - apex[pc["x"]]) ** 2 + (limit[:, 1] - apex[pc["y"]]) ** 2
            apex_h.append(limit[np.argmin(r2), 2] - far)
        else:
            apex_h.append(np.nan)
    complete = np.array([len(g) == len(broken) for g in gap])
    k0 = int(np.argmax(complete))
    gap0 = gap[k0]
    rel = np.array([g - gap0 if len(g) == len(gap0) else np.full(len(gap0), np.nan) for g in gap])
    bl0 = bond_len[k0]
    stretch = np.array([np.abs(l - bl0).mean() if len(l) == len(bl0) else np.nan for l in bond_len])

    asm = np.genfromtxt(os.path.join(a.run, "inputassembly.csv"), delimiter=",", skip_header=1)
    with open(os.path.join(a.run, "inputassembly.csv")) as handle:
        ac = {n: i for i, n in enumerate(handle.readline().strip().split(","))}
    ta = asm[:, ac["iteration"]] * run.dt

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(3, 1, figsize=(7, 9), sharex=True)
    ax = axes[0]
    ax.plot(t, np.nanmean(rel, axis=1), label="mean over the 16 broken bonds")
    ax.plot(t, np.nanmax(rel, axis=1), label="widest")
    ax.plot(t, np.nanmin(rel, axis=1), label="narrowest")
    ax.axhline(0, color="0.5", lw=0.5)
    ax.set_ylabel("crack opening (nm)\ndistance across a broken bond − initial")
    ax.legend(fontsize=8)
    ax = axes[1]
    ax.plot(t, centroid_z, label="lattice centroid z")
    ax.plot(t, apex_h, label="membrane height over the apex (above far field)")
    ax.set_ylabel("nm")
    ax.legend(fontsize=8)
    ax = axes[2]
    ax.plot(ta, asm[:, ac["E_bond"]] / 4.17, label="E_bond / kT (membrane–monomer)")
    ax.plot(ta, asm[:, ac["E_lattice"]] / 4.17, label="E_lattice / kT")
    ax.set_ylabel("kT")
    ax.set_xlabel("t (µs)")
    ax.legend(fontsize=8)
    fig.suptitle(os.path.basename(os.path.abspath(a.run)))
    fig.tight_layout()
    out = a.output or os.path.join(a.run, "crack_report.png")
    fig.savefig(out, dpi=120)

    picks = [k0, len(t) // 4, len(t) // 2, 3 * len(t) // 4, len(t) - 1]
    print("t(us)  active  crack_mean  crack_max  crack_min  centroid_z  apex_h  mean|dl|  E_bond/kT  E_lat/kT")
    for k in picks:
        i = np.searchsorted(ta, t[k])
        i = min(i, len(ta) - 1)
        print(f"{t[k]:7.1f} {n_active[k]:5d} {np.nanmean(rel[k]):9.2f} {np.nanmax(rel[k]):9.2f} {np.nanmin(rel[k]):9.2f} "
              f"{centroid_z[k]:9.2f} {apex_h[k]:8.2f} {stretch[k]:8.3f} {asm[i, ac['E_bond']] / 4.17:9.1f} {asm[i, ac['E_lattice']] / 4.17:8.2f}")
    tail = slice(3 * len(t) // 4, len(t))
    print(f"tail mean (last quarter): crack {np.nanmean(rel[tail]):.2f} nm (max {np.nanmean(np.nanmax(rel[tail], axis=1)):.2f}), "
          f"apex height {np.nanmean(np.array(apex_h)[tail]):.2f} nm, centroid z {np.nanmean(np.array(centroid_z)[tail]):.2f} nm")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
