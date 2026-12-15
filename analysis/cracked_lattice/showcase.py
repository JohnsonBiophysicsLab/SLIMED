#!/usr/bin/env python3
"""Side-by-side showcase: the lattice as read vs the lattice on the membrane.

    python showcase.py <lattice dir> <run dir> [--frame -1] [--zscale 3]
                       [--elev 12] [--azim -60] [--output <png>]

Left: the monomers and intact bonds of lattice.csv / edges.csv (the cracked
cap as it entered the run).  Right: the same monomers and bonds at trajectory
frame --frame of the run (default the last complete one), aligned onto the
input (--align rigid: best rigid-body fit, so only the deformation shows; z:
rotation about z only), with the membrane's Loop limit surface of that frame
(--depth levels) drawn over them, carried by the same alignment, cropped to a
disk of --membrane-crop nm about the lattice and composited at
--membrane-alpha (--no-membrane leaves it out).  Both panels are centred on the
lattice centroid and drawn in the same box with z multiplied by --zscale, no
axes, no text: geometry only.
"""

import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from protein_assembly_limit_surface import AssemblyLimitRun, read_proteins  # noqa: E402


def load_run_frame(run, frame):
    pc, prot = read_proteins(os.path.join(run, "inputproteins.csv"))
    iterations = np.unique(prot[:, pc["iteration"]])
    n_total = int(prot[:, pc["monomer"]].max()) + 1
    complete = [it for it in iterations if (prot[:, pc["iteration"]] == it).sum() == n_total]
    it = complete[frame]
    rows = prot[prot[:, pc["iteration"]] == it]
    order = np.argsort(rows[:, pc["monomer"]])
    rows = rows[order]
    assert np.array_equal(rows[:, pc["monomer"]].astype(int), np.arange(n_total))
    return rows[:, [pc["x"], pc["y"], pc["z"]]], float(it)


def kabsch(a, b):
    """Rotation R (3x3) with a @ R.T closest to b, both centred."""
    h = a.T @ b
    u, _, vt = np.linalg.svd(h)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1] *= -1
        r = vt.T @ u.T
    return r


def align(moving, target, mode):
    """Centre both; rotate `moving` onto `target` about z only ("z": the tilt the
    lattice acquired on the membrane stays visible) or by the best rigid-body
    rotation ("rigid": only the deformation remains)."""
    a = moving - moving.mean(axis=0)
    b = target - target.mean(axis=0)
    if mode == "rigid":
        return a @ kabsch(a, b).T, kabsch(a, b)
    h = a[:, :2].T @ b[:, :2]
    u, _, vt = np.linalg.svd(h)
    r2 = vt.T @ u.T
    if np.linalg.det(r2) < 0:
        vt[-1] *= -1
        r2 = vt.T @ u.T
    rot = np.eye(3)
    rot[:2, :2] = r2
    return a @ rot.T, rot


def fit_sphere(points):
    lhs = np.column_stack([points, np.ones(len(points))])
    rhs = -np.sum(points * points, axis=1)
    coeffs, *_ = np.linalg.lstsq(lhs, rhs, rcond=None)
    centre = -0.5 * coeffs[:3]
    return centre, float(np.sqrt(np.dot(centre, centre) - coeffs[3]))


def draw(ax, xyz, edges, zscale, lim, zlim, elev, azim, color, surface=None):
    from mpl_toolkits.mplot3d.art3d import Line3DCollection
    p = xyz.copy()
    p[:, 2] *= zscale
    seg = np.stack([p[edges[:, 0]], p[edges[:, 1]]], axis=1)
    ax.add_collection3d(Line3DCollection(seg, colors="#202020", linewidths=1.3, zorder=1))
    ax.scatter(p[:, 0], p[:, 1], p[:, 2], s=34, c=color, edgecolors="k", linewidths=0.6,
               depthshade=False, zorder=2)
    if surface is not None:
        from matplotlib.colors import Normalize
        pts, faces, wire = surface
        q = pts.copy()
        q[:, 2] *= zscale
        surf = ax.plot_trisurf(q[:, 0], q[:, 1], q[:, 2], triangles=faces, cmap="viridis",
                               norm=Normalize(q[:, 2].min(), q[:, 2].max()),
                               linewidth=0.0, edgecolor="none", antialiased=False, shade=False, zorder=3)
        surf.set_array(q[faces, 2].mean(axis=1))
        if wire is not None:
            w, wedges = wire
            w = w.copy()
            w[:, 2] *= zscale
            ax.add_collection3d(Line3DCollection(np.stack([w[wedges[:, 0]], w[wedges[:, 1]]], axis=1),
                                                 colors="0.1", linewidths=0.4, alpha=0.6, zorder=4))
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_zlim(zlim[0], zlim[1])
    ax.set_box_aspect((2 * lim, 2 * lim, zlim[1] - zlim[0]))
    ax.set_proj_type("ortho")
    ax.view_init(elev=elev, azim=azim)
    ax.set_axis_off()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("lattice_dir")
    p.add_argument("run")
    p.add_argument("--frame", type=int, default=-1)
    p.add_argument("--align", choices=["rigid", "z"], default="rigid",
                   help="rigid: best rigid-body fit onto the input (deformation only); z: rotate about z only")
    p.add_argument("--broken", default=None, help="CSV/JSON of broken pairs to mark (default: none)")
    p.add_argument("--zscale", type=float, default=3.0)
    p.add_argument("--elev", type=float, default=12.0)
    p.add_argument("--azim", type=float, default=-60.0)
    p.add_argument("--dpi", type=int, default=200)
    p.add_argument("--depth", type=int, default=2, help="Loop subdivision levels of the limit surface")
    p.add_argument("--membrane-crop", type=float, default=None,
                   help="radius (nm) of the membrane disk drawn (default 1.3 x the lattice's rim radius)")
    p.add_argument("--membrane-alpha", type=float, default=0.55)
    p.add_argument("--wire-depth", type=int, default=1,
                   help="Loop levels of the limit net drawn as a wireframe over the membrane (-1: none)")
    p.add_argument("--no-membrane", dest="membrane", action="store_false")
    p.add_argument("--output", default=None)
    a = p.parse_args()

    raw = np.loadtxt(os.path.join(a.lattice_dir, "lattice.csv"), delimiter=",", skiprows=1)
    edges = np.loadtxt(os.path.join(a.lattice_dir, "edges.csv"), delimiter=",", skiprows=1, dtype=int)
    run_xyz, it = load_run_frame(a.run, a.frame)
    raw_c = raw - raw.mean(axis=0)
    run_c, rot = align(run_xyz, raw, a.align)

    # The membrane's limit surface at that frame, in the aligned frame of the lattice.
    surface = None
    if a.membrane:
        run = AssemblyLimitRun(a.run, depth=a.depth)
        k = int(np.where(run.frame_iterations == it)[0][0])
        limit = run.limit_points(k)
        faces = run.fine_faces_at(k)
        limit_c = (limit - run_xyz.mean(axis=0)) @ rot.T
        rim = np.hypot(raw_c[:, 0], raw_c[:, 1]).max()
        crop = a.membrane_crop or 1.3 * rim
        inside = np.hypot(limit_c[:, 0], limit_c[:, 1]) < crop
        faces = faces[inside[faces].all(axis=1)]
        used = np.unique(faces)
        remap = -np.ones(limit_c.shape[0], dtype=np.int64)
        remap[used] = np.arange(used.size)
        wire = None
        if a.wire_depth >= 0:
            coarse = run if a.wire_depth == a.depth else AssemblyLimitRun(a.run, depth=a.wire_depth)
            wpts = (coarse.limit_points(k) - run_xyz.mean(axis=0)) @ rot.T
            wfaces = coarse.fine_faces_at(k)
            wfaces = wfaces[(np.hypot(wpts[:, 0], wpts[:, 1]) < crop)[wfaces].all(axis=1)]
            wedges = np.vstack([wfaces[:, [0, 1]], wfaces[:, [1, 2]], wfaces[:, [2, 0]]])
            wedges = np.unique(np.sort(wedges, axis=1), axis=0)
            wire = (wpts, wedges)
        surface = (limit_c[used], remap[faces], wire)

    lim = 1.05 * max(np.abs(raw_c[:, :2]).max(), np.abs(run_c[:, :2]).max())
    if surface is not None:
        lim = max(lim, 1.02 * np.abs(surface[0][:, :2]).max())
    zs = a.zscale * np.concatenate([raw_c[:, 2], run_c[:, 2]] + ([surface[0][:, 2]] if surface is not None else []))
    zlim = (zs.min() - 2.0, zs.max() + 2.0)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image

    def render(points, color, surf):
        fig = plt.figure(figsize=(6, 5.2), dpi=a.dpi)
        ax = fig.add_axes([0.0, 0.0, 1.0, 1.0], projection="3d", computed_zorder=False)
        draw(ax, points, edges, a.zscale, lim, zlim, a.elev, a.azim, color, surf)
        fig.canvas.draw()
        img = np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy()
        plt.close(fig)
        return img

    def panel(points, color, surf=None):
        # One panel per figure, rendered and trimmed to its ink: a 3D axes
        # reports its whole box to bbox_inches="tight", so the trim is done on
        # the pixels.  The membrane is composited: rendered opaque and
        # blended with the render without it (a translucent Poly3DCollection
        # shows a seam on every triangle).
        img = render(points, color, None)
        if surf is not None:
            with_surface = render(points, color, surf).astype(np.float32)
            img = np.clip(a.membrane_alpha * with_surface + (1.0 - a.membrane_alpha) * img.astype(np.float32),
                          0, 255).astype(np.uint8)
        ink = np.where((img < 250).any(axis=2))
        pad = int(0.02 * a.dpi * 6)
        r0, r1 = max(ink[0].min() - pad, 0), min(ink[0].max() + pad, img.shape[0])
        c0, c1 = max(ink[1].min() - pad, 0), min(ink[1].max() + pad, img.shape[1])
        return img[r0:r1, c0:c1]

    left = panel(raw_c, "#4c78a8")
    right = panel(run_c, "#e45756", surface)
    gap = int(0.5 * a.dpi)
    height = max(left.shape[0], right.shape[0])

    def pad_to(img, h):
        top = (h - img.shape[0]) // 2
        out = np.full((h, img.shape[1], 3), 255, dtype=np.uint8)
        out[top:top + img.shape[0]] = img
        return out

    sheet = np.concatenate([pad_to(left, height), np.full((height, gap, 3), 255, np.uint8), pad_to(right, height)], axis=1)
    out = a.output or os.path.join(a.run, "showcase_raw_vs_membrane.png")
    Image.fromarray(sheet).save(out)

    # Numbers behind the picture: sagitta along the fitted cap axis, sphere fit,
    # rigid tilt of the cap on the membrane, and the opening of the broken bonds.
    def sagitta(points):
        c, r = fit_sphere(points)
        axis = points.mean(axis=0) - c
        axis /= np.linalg.norm(axis)
        h = (points - c) @ axis
        return h.max() - h.min(), r
    sag_raw, r_raw = sagitta(raw_c)
    sag_run, r_run = sagitta(run_c)
    rigid = kabsch(run_xyz - run_xyz.mean(axis=0), raw_c)
    tilt = np.degrees(np.arccos(np.clip(rigid[2, 2], -1, 1)))
    # the lattice's own axis against +z in the run frame
    c_run, _ = fit_sphere(run_xyz)
    axis_run = run_xyz.mean(axis=0) - c_run
    axis_run /= np.linalg.norm(axis_run)
    tilt_axis = np.degrees(np.arccos(np.clip(axis_run[2], -1, 1)))
    msg = (f"frame iteration {it:g} ({a.align} alignment): sagitta {sag_raw:.2f} -> {sag_run:.2f} nm, "
           f"sphere radius {r_raw:.1f} -> {r_run:.1f} nm, cap axis tilted {tilt_axis:.1f} deg from z "
           f"(rigid fit rotation {tilt:.1f} deg)")
    ref = os.path.join(a.lattice_dir, "lattice_ref.json")
    if os.path.exists(ref):
        import json
        with open(ref) as handle:
            broken = np.array(json.load(handle)["metadata"]["broken_edges"], dtype=int)
        if len(broken):
            d0 = np.linalg.norm(raw[broken[:, 0]] - raw[broken[:, 1]], axis=1)
            d1 = np.linalg.norm(run_xyz[broken[:, 0]] - run_xyz[broken[:, 1]], axis=1)
            msg += f"; crack opening mean {np.mean(d1 - d0):+.2f} nm, widest {np.max(d1 - d0):+.2f} nm"
    bl0 = np.linalg.norm(raw[edges[:, 0]] - raw[edges[:, 1]], axis=1)
    bl1 = np.linalg.norm(run_xyz[edges[:, 0]] - run_xyz[edges[:, 1]], axis=1)
    msg += f"; bond length change mean |dl| {np.abs(bl1 - bl0).mean():.3f} nm"
    print(msg + f"; z exaggerated x{a.zscale:g}; wrote {out}")


if __name__ == "__main__":
    main()
