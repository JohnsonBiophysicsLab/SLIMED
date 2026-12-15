#!/usr/bin/env python3
"""Summarise a protein-assembly run (docs/protein_assembly.md).

    python analysis/protein_assembly_analysis.py <run directory> [--prefix input]
        [--output <png>] [--far 35]

Reads input.params, <prefix>assembly.csv, <prefix>proteins.csv and the
meshpoint trajectory of a membrane_dynamics run with proteinAssemblyEnabled,
prints the growth and the membrane's response, and writes one figure:

  (a) assembled monomers, membrane-bond and lattice energies against time;
  (b) the bud height (membrane height at the cluster's centre minus the far
      field) against time, with the lattice's sagitta for comparison;
  (c) the final membrane height map with the assembled monomers;
  (d) the final radial profile of the membrane and of the lattice about the
      cluster's centre.
"""

import argparse
import os
import sys

import numpy as np


def read_params(path):
    params = {}
    with open(path) as handle:
        for line in handle:
            line = line.split("#", 1)[0].strip()
            if "=" not in line:
                continue
            key, value = line.split("=", 1)
            params[key.strip()] = value.strip()
    return params


def read_frames(path):
    """A (frames, vertices, 3) array; a partial last line is dropped."""
    rows = []
    with open(path) as handle:
        for line in handle:
            line = line.strip().rstrip(",")
            if line:
                rows.append(np.fromstring(line, sep=","))
    widths = {}
    for row in rows:
        widths[len(row)] = widths.get(len(row), 0) + 1
    width = max(widths, key=widths.get)
    rows = [row for row in rows if len(row) == width]
    return np.array(rows).reshape(len(rows), -1, 3)


def read_csv(path):
    with open(path) as handle:
        header = handle.readline().strip().split(",")
    data = np.genfromtxt(path, delimiter=",", skip_header=1)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return header, data


class AssemblyRun:
    def __init__(self, directory, prefix="input", far=35.0):
        self.directory = directory
        self.prefix = prefix
        self.params = read_params(os.path.join(directory, "input.params"))
        self.dt = float(self.params.get("timeStep", 0.001))
        self.interval = int(self.params.get("meshpointOutputInterval", 1))
        self.lbond = float(self.params.get("scaffoldingBondLength", 9.0))
        self.mode = self.params.get("proteinAssemblyMode", "rigid")
        self.far = far

        header, log = read_csv(os.path.join(directory, f"{prefix}assembly.csv"))
        self.log_columns = {name: i for i, name in enumerate(header)}
        self.log = log
        header, proteins = read_csv(os.path.join(directory, f"{prefix}proteins.csv"))
        self.protein_columns = {name: i for i, name in enumerate(header)}
        self.proteins = proteins

        self.frames = read_frames(os.path.join(directory, f"meshpoint{prefix}.csv"))
        self.frame_iterations = np.arange(self.frames.shape[0]) * self.interval
        # The sheet is centred on the origin; the two clamped rings sit at
        # the edge, so the far field is the free annulus beyond `far`.
        xy0 = self.frames[0, :, :2]
        self.radius0 = np.hypot(xy0[:, 0], xy0[:, 1])
        side = min(float(self.params.get("sideX", 100.0)), float(self.params.get("sideY", 100.0)))
        self.free = (np.abs(xy0[:, 0]) < 0.5 * side - 2.5 * float(self.params.get("lFace", 5.0))) & (
            np.abs(xy0[:, 1]) < 0.5 * side - 2.5 * float(self.params.get("lFace", 5.0)))
        self.far_mask = self.free & (self.radius0 > far)

    def col(self, name):
        return self.log[:, self.log_columns[name]]

    def proteins_at(self, iteration):
        rows = self.proteins[self.proteins[:, self.protein_columns["iteration"]] == iteration]
        return rows

    def bud_height(self):
        """Membrane height at the cluster's centre minus the far-field mean, per frame."""
        heights = np.zeros(self.frames.shape[0])
        for k, iteration in enumerate(self.frame_iterations):
            rows = self.proteins_at(iteration)
            if rows.size == 0:
                heights[k] = np.nan
                continue
            cx = rows[:, self.protein_columns["x"]].mean()
            cy = rows[:, self.protein_columns["y"]].mean()
            xy = self.frames[k, :, :2]
            near = self.free & (np.hypot(xy[:, 0] - cx, xy[:, 1] - cy) < 4.0)
            if not near.any():
                heights[k] = np.nan
                continue
            heights[k] = self.frames[k, near, 2].mean() - self.frames[k, self.far_mask, 2].mean()
        return heights

    def lattice_sagitta(self, iteration):
        """Height of the assembled lattice's highest monomer above its lowest."""
        rows = self.proteins_at(iteration)
        z = rows[:, self.protein_columns["z"]]
        return z.max() - z.min()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directory")
    parser.add_argument("--prefix", default="input")
    parser.add_argument("--output", default=None)
    parser.add_argument("--far", type=float, default=35.0)
    parser.add_argument("--title", default=None)
    args = parser.parse_args()

    run = AssemblyRun(args.directory, args.prefix, args.far)
    kT = float(run.params.get("KBT", 4.17))
    t_log = run.col("iteration") * run.dt
    active = run.col("active")
    e_bond = run.col("E_bond")
    e_lat = run.col("E_lattice")
    stretch = run.col("max_bond_stretch")
    bud = run.bud_height()
    t_frames = run.frame_iterations * run.dt
    last_iteration = int(run.frame_iterations[-1])
    final = run.proteins_at(last_iteration)
    n_total = int(run.params.get("__n", 0)) or int(active.max())
    complete_at = t_log[np.argmax(active == active.max())] if active.max() > 1 else np.nan

    print(f"run: {args.directory} ({run.mode} mode)")
    print(f"  frames: {run.frames.shape[0]}, last iteration {last_iteration} ({t_frames[-1]:.2f} us)")
    print(f"  monomers assembled: {int(active[-1])}, reached {int(active.max())} at {complete_at:.2f} us")
    print(f"  membrane-bond energy at the end: {e_bond[-1]:.2f} pN.nm ({e_bond[-1]/kT:.2f} kT), "
          f"max bond stretch {stretch[-1]:.2f} nm")
    if run.mode == "bonded":
        print(f"  lattice energy at the end: {e_lat[-1]:.2f} pN.nm ({e_lat[-1]/kT:.2f} kT)")
    tail = ~np.isnan(bud) & (t_frames > 0.8 * t_frames[-1])
    print(f"  bud height over the last 20% of the run: {np.nanmean(bud[tail]):.2f} +- {np.nanstd(bud[tail]):.2f} nm "
          f"(lattice sagitta {run.lattice_sagitta(last_iteration):.2f} nm)")
    cz = run.col("centroid_z")
    print(f"  cluster centroid z: {cz[0]:.2f} nm at the start, {cz[-1]:.2f} nm at the end")
    if run.mode == "rigid":
        print(f"  rigid translation: ({run.col('translation_x')[-1]:.2f}, {run.col('translation_y')[-1]:.2f}, "
              f"{run.col('translation_z')[-1]:.2f}) nm")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    ax = axes[0, 0]
    ax.plot(t_log, active, color="#1f77b4", label="assembled monomers")
    ax.set_xlabel("t (us)")
    ax.set_ylabel("monomers", color="#1f77b4")
    ax2 = ax.twinx()
    ax2.plot(t_log, e_bond / kT, color="#d62728", lw=0.8, label="membrane bonds")
    if run.mode == "bonded":
        ax2.plot(t_log, e_lat / kT, color="#2ca02c", lw=0.8, label="lattice bonds")
    ax2.set_ylabel("energy (kT)")
    ax2.legend(loc="center right", fontsize=8)
    ax.set_title("(a) growth and strain")

    ax = axes[0, 1]
    ax.plot(t_frames, bud, color="#1f77b4", lw=0.8)
    ax.axhline(run.lattice_sagitta(last_iteration), color="0.4", ls="--", lw=0.8, label="lattice sagitta")
    ax.set_xlabel("t (us)")
    ax.set_ylabel("centre minus far field (nm)")
    ax.legend(fontsize=8)
    ax.set_title("(b) bud height")

    ax = axes[1, 0]
    xy = run.frames[-1, :, :2]
    z = run.frames[-1, :, 2] - run.frames[-1, run.far_mask, 2].mean()
    free = run.free
    tri = ax.tricontourf(xy[free, 0], xy[free, 1], z[free], levels=24, cmap="viridis")
    fig.colorbar(tri, ax=ax, label="membrane height above far field (nm)")
    px = final[:, run.protein_columns["x"]]
    py = final[:, run.protein_columns["y"]]
    ax.scatter(px, py, s=12, c="white", edgecolors="k", linewidths=0.4, label="monomers")
    ax.set_aspect("equal")
    ax.set_xlim(-30, 30)
    ax.set_ylim(-30, 30)
    ax.set_xlabel("x (nm)")
    ax.set_ylabel("y (nm)")
    ax.set_title(f"(c) final membrane, {int(active[-1])} monomers")

    ax = axes[1, 1]
    cx, cy = px.mean(), py.mean()
    r_membrane = np.hypot(xy[free, 0] - cx, xy[free, 1] - cy)
    ax.scatter(r_membrane, run.frames[-1, free, 2], s=5, color="#1f77b4", alpha=0.6, label="membrane vertices")
    pz = final[:, run.protein_columns["z"]]
    r_protein = np.hypot(px - cx, py - cy)
    ax.scatter(r_protein, pz, s=14, color="#d62728", label="monomers")
    ax.scatter(r_protein, pz + run.lbond, s=10, marker="_", color="#d62728", alpha=0.6,
               label="monomers + lbond")
    ax.set_xlim(0, 45)
    ax.set_xlabel("distance from the cluster centre (nm)")
    ax.set_ylabel("z (nm)")
    ax.legend(fontsize=8)
    ax.set_title("(d) final radial profile")

    fig.suptitle(args.title or f"{os.path.basename(os.path.abspath(args.directory))}: {run.mode} mode")
    fig.tight_layout()
    output = args.output or os.path.join(args.directory, "assembly_summary.png")
    fig.savefig(output, dpi=130)
    print(f"  wrote {output}")


if __name__ == "__main__":
    sys.exit(main())
