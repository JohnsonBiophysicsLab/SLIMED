#!/usr/bin/env python3
"""Two-panel animation of a protein-assembly run whose membrane may move in-plane.

    python analysis/protein_assembly_inplane_animation.py <run directory> [--prefix input]
        [--output <gif>] [--depth 2] [--stride 4] [--fps 12] [--strip 2.5] [--title ...]
        [--side-scale auto|equal|free]

The same picture as analysis/protein_assembly_animation.py (side view on the
left, height map on the right, time, monomer count and bud height on every
frame), for the runs of analysis/protein_assembly_inplane_runs.py.  That
script joins the control points of one mesh row, picked by where the vertices
started; once the vertices move in the plane, and all the more once edges
flip, there is no such row.  Here the membrane's cross-section is the Loop
limit surface cut by the vertical plane y = y_c through the lattice's
centroid, which is exact for any mesh:

  left   side view: that cut (line), the control points within `--strip` of
         the plane (dots), every free control point in the window (faint),
         the monomers projected onto x-z and coloured by the order they were
         added, and the real bond of every monomer in the strip: a line to the
         control point it is bonded to (ringed).  The bond is a spring on that
         3D distance, so the line is tilted wherever no vertex sits overhead.
         Under scaffoldingBindingSite = surface the line ends on the monomer's
         own point of the limit surface (the proteins file's bound_x/y/z).
         For a bud (the one-scale view of --side-scale) the whole limit surface
         projected along y lies behind all that, light: the neck of a bud is a
         few nm across and usually not in the plane of the cut, where the bud
         then looks cut off from the sheet;
  right  the height of the limit surface above the far field (fixed colour
         scale over the run) with the monomers on it.

The bud height is the one of protein_assembly_inplane_compare.py: the limit
surface within 3 nm of the lattice's centroid, above the far-field mean.  The
GIF uses one palette for all frames, so the colour bar does not flicker.
"""

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from protein_assembly_limit_surface import AssemblyLimitRun  # noqa: E402
from protein_assembly_styled_gifs import Scene, render, save_gif  # noqa: E402

MEMBRANE = "#1f77b4"
OUTLINE = "#d6e6f5"


def plane_cut(points, faces, y_cut):
    """Segments (n, 2, 3) where the triangles cross the plane y = y_cut."""
    side = points[:, 1] - y_cut
    s = side[faces]
    crossing = (s.min(axis=1) < 0.0) & (s.max(axis=1) >= 0.0)
    tri, s = faces[crossing], s[crossing]
    segments = np.zeros((tri.shape[0], 2, 3))
    filled = np.zeros(tri.shape[0], dtype=np.int64)
    for a, b in ((0, 1), (1, 2), (2, 0)):
        sa, sb = s[:, a], s[:, b]
        cut = (sa < 0.0) != (sb < 0.0)
        w = np.where(cut, sa / np.where(cut, sa - sb, 1.0), 0.0)
        hit = points[tri[:, a]] + w[:, None] * (points[tri[:, b]] - points[tri[:, a]])
        rows = np.where(cut & (filled < 2))[0]
        segments[rows, filled[rows]] = hit[rows]
        filled[rows] += 1
    return segments[filled == 2]


def variant_label(run):
    if not run.in_plane:
        return "membrane moves along z only"
    if run.periodic:
        return "periodic box, in-plane motion" + (", edge flips" if run.flips else "")
    return "in-plane motion, edge flips" if run.flips else "in-plane motion, edges fixed"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directory")
    parser.add_argument("--prefix", default="input")
    parser.add_argument("--output", default=None)
    parser.add_argument("--depth", type=int, default=2, help="Loop subdivision levels of the limit surface")
    parser.add_argument("--stride", type=int, default=4, help="trajectory frames per animation frame")
    parser.add_argument("--fps", type=int, default=12)
    parser.add_argument("--first-frame", type=int, default=0,
                        help="start at this trajectory frame (a close-up of the end of a run)")
    parser.add_argument("--strip", type=float, default=2.5, help="half-width of the side-view strip, nm")
    parser.add_argument("--window", type=float, default=50.0, help="half-width of the side view, nm")
    parser.add_argument("--colors", type=int, default=128)
    parser.add_argument("--title", default=None)
    parser.add_argument("--marker-scale", type=float, default=1.0,
                        help="monomer marker area times this (0.25 for a lattice of thousands)")
    parser.add_argument("--side-scale", choices=["auto", "equal", "free"], default="auto",
                        help="side view: x and z to one scale (equal), or z stretched to fill the panel "
                             "(free, the picture of a shallow dome); auto = equal once the run's z range is "
                             "at least 0.3 of the x range (a bud)")
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection, PolyCollection
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    from matplotlib.tri import Triangulation

    run = AssemblyLimitRun(args.directory, args.prefix, depth=args.depth)
    pc = run.protein_columns
    indices = list(range(min(max(0, args.first_frame), run.n_frames - 1), run.n_frames, max(1, args.stride)))
    if indices[-1] != run.n_frames - 1:
        indices.append(run.n_frames - 1)
    scene = Scene(run, indices, args.window)
    free = run.free
    n_total = run.n_monomers
    top = 0.9 * args.window
    ms = args.marker_scale
    # scaffoldingBindingSite = surface: the proteins file carries the point of the limit surface
    # each monomer is bonded to.
    surface_bond = "bound_x" in pc

    # Fixed scales for the whole run, as in protein_assembly_animation.py.
    rel_max, z_low, z_high, bud = 0.0, np.inf, -np.inf, {}
    for k in indices:
        data = scene.frame(k)
        points, rows = data["points"], data["rows"]
        shown = (np.abs(points[:, 0]) < top) & (np.abs(points[:, 1]) < top)
        rel_max = max(rel_max, float(np.percentile(np.abs(points[shown, 2] - data["far"]), 99.5)))
        z_low = min(z_low, float(points[:, 2].min()) - 1.0, float(rows[:, pc["z"]].min()) - 2.0)
        # the monomers too: under a plain (unsigned) bond they can sit above the membrane
        z_high = max(z_high, float(points[:, 2].max()) + 1.0, float(rows[:, pc["z"]].max()) + 2.0)
        centre = rows[:, [pc["x"], pc["y"]]].mean(axis=0)
        rho = np.hypot(points[:, 0] - centre[0], points[:, 1] - centre[1])
        # The top sheet only: under a bud past its equator the column over the centre also holds
        # points of the underside, the neck or the sheet, and the stretched top may have no
        # sample within 3 nm at all. So: the sheet within 5 nm of the highest point over a 10 nm
        # disc, and of it the points within 3 nm of the centre (the three nearest if there are
        # none). Over a dome that is a height over the plane this is the 3 nm column as before.
        near = rho < 10.0
        if near.any():
            sheet = np.flatnonzero(near & (points[:, 2] > points[near, 2].max() - 5.0))
            column = sheet[rho[sheet] < 3.0]
            if not len(column):
                column = sheet[np.argsort(rho[sheet])[:3]]
            bud[k] = float(points[column, 2].mean() - data["far"])
        else:
            bud[k] = float("nan")
    vmax = max(1.0, rel_max)
    # One scale for x and z once the membrane stands up: a bud drawn with z stretched to the
    # panel looks elliptical. A shallow dome keeps the stretched z, or it would be a thin strip.
    side_equal = args.side_scale == "equal" or (args.side_scale == "auto" and z_high - z_low >= 0.3 * 2.0 * args.window)

    fig, (ax_side, ax_top) = plt.subplots(1, 2, figsize=(13, 5.6), dpi=90, gridspec_kw={"width_ratios": [1.15, 1.0]})
    cmap = plt.get_cmap("plasma")
    handles = [
        Line2D([], [], color=MEMBRANE, lw=1.5, marker="o", ms=3,
               label="membrane: limit surface cut at the cluster's y; control points near it"),
        Line2D([], [], color="none", marker="o", ms=5, markerfacecolor=cmap(0.0), markeredgecolor="k",
               markeredgewidth=0.4, label="assembled monomers (colour: order added)"),
        Line2D([], [], color="0.35", lw=0.7, marker="o", ms=5, markerfacecolor="none", markeredgecolor="k",
               markeredgewidth=0.6, label="bond: monomer near the cut to its own point of the limit surface"
               if surface_bond else "bond: monomer near the cut to its bonded control point"),
    ]
    if side_equal:
        handles.insert(0, Patch(facecolor=OUTLINE, edgecolor="none",
                                label="membrane seen from the side: the whole limit surface, projected along y"))

    def draw(k):
        data = scene.frame(k)
        points, faces, rows = data["points"], data["faces"], data["rows"]
        t = run.frame_iterations[k] * run.dt
        px, py, pz = rows[:, pc["x"]], rows[:, pc["y"]], rows[:, pc["z"]]
        colours = cmap(np.linspace(0.0, 0.9, max(n_total, 2))[: len(rows)])
        cy = float(py.mean())
        xyz = run.frames[k]

        ax_side.cla()
        window = free & (np.abs(xyz[:, 0]) < args.window) & (np.abs(xyz[:, 1]) < args.window)
        ax_side.scatter(xyz[window, 0], xyz[window, 2], s=2, color=MEMBRANE, alpha=0.12)
        if side_equal:
            # A bud's neck is a few nm across and need not lie in the plane of the cut, where the
            # bud then looks cut off from the sheet. The whole surface projected along y shows
            # what the cut misses.
            shown = np.abs(points[faces][:, :, 1] - cy).max(axis=1) < args.window
            ax_side.add_collection(PolyCollection(points[faces[shown]][:, :, [0, 2]], facecolors=OUTLINE,
                                                  edgecolors=OUTLINE, linewidths=0.3, zorder=0))
        cut = plane_cut(points, faces, cy)
        ax_side.add_collection(LineCollection(cut[:, :, [0, 2]], colors=MEMBRANE, linewidths=1.5))
        in_strip = window & (np.abs(xyz[:, 1] - cy) < args.strip)
        ax_side.plot(xyz[in_strip, 0], xyz[in_strip, 2], "o", color=MEMBRANE, ms=3)
        ax_side.scatter(px, pz, s=28 * ms, c=colours, edgecolors="k", linewidths=0.4 * ms ** 0.5, zorder=5)
        # The real bonds of the monomers near the cut: each to the control
        # point it is bonded to (a 3D distance; this is its x-z projection).
        near = np.abs(py - cy) < args.strip
        if near.any():
            if surface_bond:
                bonded = rows[near][:, [pc["bound_x"], pc["bound_y"], pc["bound_z"]]]
            else:
                bonded = xyz[rows[near, pc["vertex"]].astype(int)]
            start = np.stack([px[near], pz[near]], axis=1)
            ax_side.add_collection(LineCollection(np.stack([start, bonded[:, [0, 2]]], axis=1),
                                                  colors="0.35", linewidths=0.7, alpha=0.8))
            ax_side.scatter(bonded[:, 0], bonded[:, 2], s=26, facecolors="none", edgecolors="k",
                            linewidths=0.6, zorder=6)
        ax_side.set_xlim(-args.window, args.window)
        ax_side.set_ylim(z_low, z_high)
        ax_side.set_aspect("equal" if side_equal else "auto", adjustable="box")
        ax_side.set_xlabel("x (nm)")
        ax_side.set_ylabel("z (nm)")
        ax_side.set_title(f"side view, t = {t:.1f} us, {len(rows)} of {n_total} monomers")
        if side_equal:
            # under the panel: inside, it would lie over the sheet and the neck
            ax_side.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.0, -0.13), fontsize=7, frameon=False)
        else:
            ax_side.legend(handles=handles, loc="lower left", fontsize=7)
        ax_side.text(0.98, 0.95, f"bud height {bud[k]:+.2f} nm", transform=ax_side.transAxes,
                     ha="right", va="top", fontsize=9)

        ax_top.cla()
        ax_top.tricontourf(Triangulation(points[:, 0], points[:, 1], faces), points[:, 2] - data["far"],
                           levels=np.linspace(-vmax, vmax, 25), cmap="viridis", extend="both")
        ax_top.scatter(px, py, s=16 * ms, c=colours, edgecolors="k", linewidths=0.4 * ms ** 0.5, zorder=5)
        if data["box"] is not None:
            from matplotlib.patches import Rectangle
            bx, by, lx, ly = data["box"]
            ax_top.add_patch(Rectangle((bx - lx / 2, by - ly / 2), lx, ly, fill=False, edgecolor="white",
                                       linewidth=1.0, linestyle=(0, (4, 3)), zorder=6))
        ax_top.set_aspect("equal")
        ax_top.set_xlim(-top, top)
        ax_top.set_ylim(-top, top)
        ax_top.set_xlabel("x (nm)")
        ax_top.set_ylabel("y (nm)")
        ax_top.set_title("membrane height above the far field (nm)")

    draw(indices[0])
    mappable = plt.cm.ScalarMappable(cmap="viridis", norm=plt.Normalize(-vmax, vmax))
    fig.colorbar(mappable, ax=ax_top, fraction=0.046, pad=0.04)
    name = os.path.basename(os.path.abspath(args.directory))
    fig.suptitle(args.title or f"{name}: {run.mode} mode, {variant_label(run)}")
    fig.tight_layout()

    images = []
    for i, k in enumerate(indices):
        draw(k)
        images.append(render(fig))
        if not args.quiet and (i % 10 == 0 or i == len(indices) - 1):
            print(f"  frame {i + 1}/{len(indices)} (trajectory frame {k})", flush=True)
    output = args.output or os.path.join(args.directory, "assembly_animation.gif")
    save_gif(images, output, args.fps, colors=args.colors)
    print(f"wrote {output}: {len(indices)} frames from {run.n_frames} trajectory frames")
    return 0


if __name__ == "__main__":
    sys.exit(main())
