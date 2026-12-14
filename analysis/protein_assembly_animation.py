#!/usr/bin/env python3
"""Animate a protein-assembly run (docs/protein_assembly.md).

    python analysis/protein_assembly_animation.py <run directory> [--prefix input]
        [--output <gif>] [--stride 4] [--fps 12] [--strip 2.5]

Each frame of the GIF has two panels:

  left   a side view: the membrane's control points in the row of the mesh
         through the cluster's centre (|y - y_c| < strip), joined as the
         membrane's cross-section, and every assembled monomer projected
         onto the x-z plane, coloured by the order it was added, with the
         bond length drawn as a bar above the monomers in the strip;
  right  a top-down height map of the membrane (its height above the far
         field, fixed colour scale over the run) with the assembled monomers
         on it.

The monomer count, the time and the bud height are written on every frame,
so the growth of the lattice and the membrane's response can be followed
together. Reads the same files as protein_assembly_analysis.py.
"""

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from protein_assembly_analysis import AssemblyRun  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directory")
    parser.add_argument("--prefix", default="input")
    parser.add_argument("--output", default=None)
    parser.add_argument("--stride", type=int, default=4, help="trajectory frames per animation frame")
    parser.add_argument("--fps", type=int, default=12)
    parser.add_argument("--strip", type=float, default=2.5, help="half-width of the side-view strip, nm")
    parser.add_argument("--far", type=float, default=35.0)
    parser.add_argument("--title", default=None)
    args = parser.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter

    run = AssemblyRun(args.directory, args.prefix, args.far)
    frames = run.frames
    n_frames = frames.shape[0]
    indices = list(range(0, n_frames, max(1, args.stride)))
    if indices[-1] != n_frames - 1:
        indices.append(n_frames - 1)
    bud = run.bud_height()
    lbond = run.lbond
    free = run.free
    xy0 = frames[0, :, :2]
    pc = run.protein_columns
    n_total = int(run.proteins[:, pc["monomer"]].max()) + 1

    # Fixed scales for the whole run: the height map against the far
    # field, the side view around the membrane's resting height.
    far_mean = np.array([frames[k, run.far_mask, 2].mean() for k in range(n_frames)])
    rel = frames[:, :, 2] - far_mean[:, None]
    vmax = max(1.0, float(np.nanpercentile(np.abs(rel[:, free]), 99.5)))
    z_all_protein = run.proteins[:, pc["z"]]
    z_low = min(float(z_all_protein.min()) - 2.0, float(frames[:, free, 2].min()) - 1.0)
    z_high = float(frames[:, free, 2].max()) + 1.0

    fig, (ax_side, ax_top) = plt.subplots(1, 2, figsize=(13, 5.6), gridspec_kw={"width_ratios": [1.15, 1.0]})
    cmap = plt.get_cmap("plasma")

    def draw(frame_index):
        k = indices[frame_index]
        iteration = int(run.frame_iterations[k])
        t = iteration * run.dt
        rows = run.proteins_at(iteration)
        order = np.argsort(rows[:, pc["added_at"]])
        rows = rows[order]
        px, py, pz = rows[:, pc["x"]], rows[:, pc["y"]], rows[:, pc["z"]]
        colours = cmap(np.linspace(0.0, 0.9, max(len(rows), 2))[: len(rows)])
        cx, cy = (px.mean(), py.mean()) if len(rows) else (0.0, 0.0)
        xyz = frames[k]

        # Side view: the mesh row through the cluster, joined in x.
        ax_side.cla()
        in_strip = free & (np.abs(xy0[:, 1] - cy) < args.strip)
        # The mesh's rows alternate their x offset, so fall back to the
        # nearest row when the centre falls between two.
        if in_strip.sum() < 4:
            row_y = xy0[free, 1]
            nearest = row_y[np.argmin(np.abs(row_y - cy))]
            in_strip = free & (np.abs(xy0[:, 1] - nearest) < 1e-6)
        strip_order = np.argsort(xyz[in_strip, 0])
        sx = xyz[in_strip, 0][strip_order]
        sz = xyz[in_strip, 2][strip_order]
        ax_side.plot(sx, sz, "-", color="#1f77b4", lw=1.5, label="membrane control points (row through the cluster)")
        ax_side.plot(sx, sz, "o", color="#1f77b4", ms=3)
        # Every other free vertex, faint, for the sheet's roughness.
        ax_side.scatter(xyz[free, 0], xyz[free, 2], s=2, color="#1f77b4", alpha=0.12)
        if len(rows):
            ax_side.scatter(px, pz, s=28, c=colours, edgecolors="k", linewidths=0.4, zorder=5,
                            label="assembled monomers (colour: order added)")
            near = np.abs(py - cy) < args.strip
            if near.any():
                ax_side.vlines(px[near], pz[near], pz[near] + lbond, color="0.5", lw=0.6, alpha=0.7)
                ax_side.scatter(px[near], pz[near] + lbond, s=12, marker="_", color="k", zorder=6,
                                label="monomer + lbond")
        ax_side.set_xlim(-50, 50)
        ax_side.set_ylim(z_low, z_high)
        ax_side.set_xlabel("x (nm)")
        ax_side.set_ylabel("z (nm)")
        ax_side.set_title(f"side view, t = {t:.1f} us, {len(rows)} of {n_total} monomers")
        ax_side.legend(loc="lower left", fontsize=7)
        ax_side.text(0.98, 0.95, f"bud height {bud[k]:+.2f} nm", transform=ax_side.transAxes,
                     ha="right", va="top", fontsize=9)

        # Top view: height above the far field with the monomers.
        ax_top.cla()
        z = rel[k]
        ax_top.tricontourf(xyz[free, 0], xyz[free, 1], z[free], levels=np.linspace(-vmax, vmax, 25),
                           cmap="viridis", extend="both")
        if len(rows):
            ax_top.scatter(px, py, s=16, c=colours, edgecolors="k", linewidths=0.4, zorder=5)
        ax_top.set_aspect("equal")
        ax_top.set_xlim(-45, 45)
        ax_top.set_ylim(-45, 45)
        ax_top.set_xlabel("x (nm)")
        ax_top.set_ylabel("y (nm)")
        ax_top.set_title("membrane height above the far field (nm)")
        return []

    # One colour bar for the fixed scale.
    draw(0)
    mappable = plt.cm.ScalarMappable(cmap="viridis", norm=plt.Normalize(-vmax, vmax))
    fig.colorbar(mappable, ax=ax_top, fraction=0.046, pad=0.04)
    fig.suptitle(args.title or f"{os.path.basename(os.path.abspath(args.directory))}: {run.mode} mode")
    fig.tight_layout()

    animation = FuncAnimation(fig, draw, frames=len(indices), blit=False)
    output = args.output or os.path.join(args.directory, "assembly_animation.gif")
    animation.save(output, writer=PillowWriter(fps=args.fps), dpi=90)
    print(f"wrote {output}: {len(indices)} frames from {n_frames} trajectory frames")


if __name__ == "__main__":
    sys.exit(main())
