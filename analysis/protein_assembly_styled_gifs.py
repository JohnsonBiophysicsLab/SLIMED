#!/usr/bin/env python3
"""Slide-ready GIFs of a protein-assembly run drawn from the Loop limit surface.

    python analysis/protein_assembly_styled_gifs.py topdown  <run directory> [options]
    python analysis/protein_assembly_styled_gifs.py sideview <run directory> [options]

    options: --depth 3        Loop subdivision levels (2 for the 300 nm sheets)
             --stride N       trajectory frames per GIF frame (default: at most
                              --max-frames 100 GIF frames, the last one included)
             --crop R         plot the square |x|, |y| < R nm (default 40 for a
                              sheet up to 150 nm, 80 beyond)
             --fps 12  --dpi 100  --colors 128  --output <gif>  --prefix input
             --azim -55  --elev 20  --zoom 0.95  --surface-alpha 0.6  --no-trim   (sideview only)
             --height-range LO HI   colour scale (nm) in place of the run's own percentiles
             --z-range LO HI        sideview: z limits of the box (nm); both for a set of runs
                              that should share one scale
             --bonds <csv>    explicit lattice bonds (i,j per line, header) in place of the
                              distance cutoff; drawn in both views (a cracked lattice)
             --marker-scale F monomer marker area and line widths of the lattice times F
                              (0.25 for a lattice of thousands, whose markers otherwise merge)

Both GIFs are one panel, 7 x 6 inches, Arial throughout, no title or legend,
only a time stamp "t = 12.0 µs, 45/109" (time, assembled monomers / total)
in a corner.  The membrane is the Loop limit surface of the control points
(protein_assembly_limit_surface.AssemblyLimitRun, one subdivision matrix per
connectivity: one per run, or one per frame when edges flip), and its height is measured above the far-field mean of that frame: the
mean limit height of the free control points beyond 0.35 x the sheet's side,
so a drifting sheet does not change the colours.  One colour scale, from the
0.1 to the 99.9 percentile of the heights plotted over the whole run, serves
every frame of both GIFs.

topdown   <run>/topdown_limit.gif: the height of the limit surface as a
          Gouraud-shaded tripcolor map on the subdivided triangulation
          (viridis), equal aspect, with the assembled monomers drawn on top as
          small markers coloured by the order they were added (plasma, first
          dark, last yellow) and a colour bar labelled "height (nm)".

sideview  <run>/sideview_3d.gif: a 3D orthographic view at elevation 20 deg
          with the same scale on x, y and z (the box aspect is the data's
          range, so a 10 nm bud is 10 nm tall against the sheet): the limit
          surface as a semi-transparent surface coloured by height, the
          control mesh as a thin wireframe of the triangle edges, the
          assembled monomers below the surface coloured by addition order,
          a thin line from each monomer to the control point it is bonded to
          (the proteins file's "vertex" column; under scaffoldingBindingSite =
          surface, to its point of the limit surface, the "bound_x/y/z"
          columns) and the lattice bonds between
          monomers closer than 1.5 x the shortest pair distance in the file.

          The surface's transparency is composited: each frame is rendered
          once with the surface opaque and once without it and the two images
          are blended (--surface-alpha 0.6), because a semi-transparent
          Poly3DCollection of tens of thousands of triangles shows a seam on
          every triangle edge and turns opaque.  The flat box leaves white
          bands above and below the drawing at 7 x 6 inches; they are trimmed
          (the same rows in every frame) unless --no-trim is given.

The GIF is assembled with PIL from the rendered frames: one median-cut
palette of --colors colours fitted to a sample of the run's frames and shared
by all of them (a palette per frame makes the colour bar flicker), dithered,
1000/fps ms per frame, looping.
"""

from __future__ import annotations

import argparse
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from protein_assembly_limit_surface import AssemblyLimitRun  # noqa: E402

TICK_SIZE = 16
LABEL_SIZE = 18
STAMP_SIZE = 16
HEIGHT_CMAP = "viridis"
ORDER_CMAP = "plasma"


def style():
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams.update({
        "font.family": "Arial",
        "font.size": TICK_SIZE,
        "axes.labelsize": LABEL_SIZE,
        "xtick.labelsize": TICK_SIZE,
        "ytick.labelsize": TICK_SIZE,
        "axes.titlesize": LABEL_SIZE,
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def frame_indices(n_frames, stride, max_frames):
    if stride is None or stride < 1:
        stride = max(1, math.ceil((n_frames - 1) / max(1, max_frames - 1)))
    indices = list(range(0, n_frames, stride))
    if indices[-1] != n_frames - 1:
        indices.append(n_frames - 1)
    return indices


def default_crop(run):
    return 40.0 if run.side <= 150.0 else 80.0


def stamp(run, k, rows):
    t = run.frame_iterations[k] * run.dt
    return f"t = {t:.1f} µs, {len(rows)}/{run.n_monomers}"


def monomer_colours(n_rows, n_total):
    """Colour by the position in the addition order over the whole run."""
    from matplotlib import pyplot as plt
    cmap = plt.get_cmap(ORDER_CMAP)
    if n_rows == 0:
        return np.zeros((0, 4))
    return cmap(np.linspace(0.0, 0.9, max(n_total, 2))[:n_rows])


class Scene:
    """Per-frame data shared by both GIFs: cropped limit surface, far field, monomers.

    The crop and the triangulation are taken per frame: with in-plane motion
    the vertices move, and with edge flips the connectivity changes.
    """

    def __init__(self, run, indices, crop, bonds=None):
        self.run = run
        self.indices = indices
        self.crop = crop
        self.margin = 1.5 * run.lface
        # Explicit lattice bonds (monomer index pairs, from --bonds): drawn
        # instead of the distance-cutoff pairs, so a lattice with broken
        # bonds (a crack) is drawn with them missing.
        self.bonds = None if bonds is None else np.asarray(bonds, dtype=int).reshape(-1, 2)
        self._cutoff = None
        self.cache = {}

    @property
    def cutoff(self):
        """Distance cutoff of the lattice bonds, found on first use: it compares every pair of
        monomers in every frame, which a lattice of thousands with its own --bonds need not pay."""
        if self._cutoff is None:
            self._cutoff = self.run.lattice_bond_length()
        return self._cutoff

    def pairs(self, rows):
        """Row index pairs of the lattice bonds among the monomers in `rows`."""
        if self.bonds is None:
            return self.run.lattice_pairs(rows, self.cutoff)
        pc = self.run.protein_columns
        monomer = rows[:, pc["monomer"]].astype(int)
        row_of = {m: r for r, m in enumerate(monomer)}
        keep = [(row_of[i], row_of[j]) for i, j in self.bonds if i in row_of and j in row_of]
        return np.array(keep, dtype=int).reshape(-1, 2)

    def frame(self, k):
        if k not in self.cache:
            run, reach = self.run, self.crop + self.margin
            limit = run.limit_points(k)
            far = run.far_mean(k, limit)
            fine = run.fine_faces_at(k)
            xyz = run.frames[k]
            edges = run.control_edges_at(k)
            segments = np.stack([xyz[edges[:, 0]], xyz[edges[:, 1]]], axis=1)
            box = run.box_at(k)
            if box is not None:
                # A periodic sheet: the energy faces are one tile with a ragged, drifting edge.
                # Copies of it shifted by the box fill the window.
                used = np.unique(fine)
                remap = -np.ones(limit.shape[0], dtype=np.int64)
                remap[used] = np.arange(used.size)
                tile, tile_faces = limit[used], remap[fine]
                lo, hi = tile[:, :2].min(axis=0), tile[:, :2].max(axis=0)
                points, faces, lines = [], [], []
                for i in (-1, 0, 1):
                    for j in (-1, 0, 1):
                        shift = np.array([i * box[2], j * box[3], 0.0])
                        if ((lo + shift[:2] > reach) | (hi + shift[:2] < -reach)).any():
                            continue
                        faces.append(tile_faces + sum(len(p) for p in points))
                        points.append(tile + shift)
                        lines.append(segments + shift)
                limit, fine, segments = np.concatenate(points), np.concatenate(faces), np.concatenate(lines)
            inside = (np.abs(limit[:, 0]) < reach) & (np.abs(limit[:, 1]) < reach)
            fine = fine[inside[fine].all(axis=1)]
            used = np.unique(fine)
            remap = -np.ones(limit.shape[0], dtype=np.int64)
            remap[used] = np.arange(used.size)
            near = (np.abs(segments[:, :, :2]) < reach).all(axis=(1, 2))
            self.cache[k] = {
                "points": limit[used],                 # cropped limit points
                "faces": remap[fine],                  # their triangles
                "far": far,
                "rows": run.proteins_at(k),
                "segments": segments[near],            # the control mesh's edges, (n, 2, 3)
                "box": box,
            }
        return self.cache[k]

    def height_range(self):
        """Fixed colour scale: percentiles of the plotted heights over the whole run."""
        values = np.concatenate([self.frame(k)["points"][:, 2] - self.frame(k)["far"] for k in self.indices])
        lo, hi = np.percentile(values, [0.1, 99.9])
        lo = min(math.floor(lo), -1.0)
        hi = max(math.ceil(hi), 1.0)
        return lo, hi

    def z_range(self):
        """Absolute z of everything drawn in the 3D view, over the run."""
        lo, hi = np.inf, -np.inf
        pc = self.run.protein_columns
        for k in self.indices:
            data = self.frame(k)
            z, rows = data["points"][:, 2], data["rows"]
            lo, hi = min(lo, z.min()), max(hi, z.max())
            if len(rows):
                lo, hi = min(lo, rows[:, pc["z"]].min()), max(hi, rows[:, pc["z"]].max())
        return lo - 1.0, hi + 1.0


def save_gif(images, output, fps, colors=128, palette_frames=16):
    """Write the frames as a GIF with ONE palette shared by every frame.

    A palette fitted per frame (what PIL does by default) requantises the
    colour bar and the height map differently in each frame, so static
    colours flicker.  The palette is fitted once by median cut on a mosaic
    of up to `palette_frames` frames spread over the run, and every frame is
    dithered onto it.
    """
    from PIL import Image
    pil = [Image.fromarray(image) for image in images]
    sample = pil[:: max(1, math.ceil(len(pil) / palette_frames))]
    if sample[-1] is not pil[-1]:
        sample.append(pil[-1])
    width, height = sample[0].size
    mosaic = Image.new("RGB", (width, height * len(sample)))
    for i, frame in enumerate(sample):
        mosaic.paste(frame, (0, i * height))
    palette = mosaic.quantize(colors=colors, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE)
    frames = [frame.quantize(palette=palette, dither=Image.Dither.FLOYDSTEINBERG) for frame in pil]
    frames[0].save(output, save_all=True, append_images=frames[1:],
                   duration=int(round(1000.0 / fps)), loop=0, optimize=False)


def render(fig):
    fig.canvas.draw()
    return np.asarray(fig.canvas.buffer_rgba())[:, :, :3].copy()


# ---------------------------------------------------------------------------
def topdown(run, scene, args):
    import matplotlib.pyplot as plt
    import matplotlib.tri as mtri
    from matplotlib.colors import Normalize

    vmin, vmax = args.height_range or scene.height_range()
    norm = Normalize(vmin, vmax)
    crop = scene.crop
    pc = run.protein_columns
    ms, lw = args.marker_scale, math.sqrt(args.marker_scale)
    fig = plt.figure(figsize=(7.0, 6.0), dpi=args.dpi)
    ax = fig.add_axes([0.13, 0.13, 0.68, 0.84])
    cax = fig.add_axes([0.84, 0.13, 0.035, 0.84])
    mappable = plt.cm.ScalarMappable(cmap=HEIGHT_CMAP, norm=norm)
    cbar = fig.colorbar(mappable, cax=cax)
    cbar.set_label("height (nm)", fontsize=LABEL_SIZE)
    cbar.ax.tick_params(labelsize=TICK_SIZE)

    images = []
    for n, k in enumerate(scene.indices):
        data = scene.frame(k)
        points, rows = data["points"], data["rows"]
        ax.cla()
        # Seen from above: the triangles are drawn from the lowest to the highest, so that where
        # the surface overhangs (a bud past its equator) the top side covers the underside. For a
        # surface that is a height over the plane the order changes nothing.
        faces = np.asarray(data["faces"])
        faces = faces[np.argsort(points[faces, 2].mean(axis=1), kind="stable")]
        tri = mtri.Triangulation(points[:, 0], points[:, 1], faces)
        h = points[:, 2] - data["far"]
        ax.tripcolor(tri, h, shading="gouraud", cmap=HEIGHT_CMAP, norm=norm, rasterized=True)
        if len(rows):
            if scene.bonds is not None:
                from matplotlib.collections import LineCollection
                pairs = scene.pairs(rows)
                if len(pairs):
                    pxy = rows[:, [pc["x"], pc["y"]]]
                    ax.add_collection(LineCollection(np.stack([pxy[pairs[:, 0]], pxy[pairs[:, 1]]], axis=1),
                                                     colors="#303030", linewidths=1.0 * lw, zorder=4))
            top_last = np.argsort(rows[:, pc["z"]], kind="stable")  # the same order for the monomers
            ax.scatter(rows[top_last, pc["x"]], rows[top_last, pc["y"]], s=22 * ms,
                       c=monomer_colours(len(rows), run.n_monomers)[top_last],
                       edgecolors="k", linewidths=0.5 * lw, zorder=5)
        if data["box"] is not None:
            # the periodic box of this frame (an elastic box changes size)
            from matplotlib.patches import Rectangle
            cx, cy, lx, ly = data["box"]
            ax.add_patch(Rectangle((cx - lx / 2, cy - ly / 2), lx, ly, fill=False, edgecolor="white",
                                   linewidth=1.2, linestyle=(0, (4, 3)), zorder=6))
        ax.set_xlim(-crop, crop)
        ax.set_ylim(-crop, crop)
        ax.set_aspect("equal")
        ax.set_xlabel("x (nm)")
        ax.set_ylabel("y (nm)")
        ax.tick_params(labelsize=TICK_SIZE)
        ax.text(0.03, 0.97, stamp(run, k, rows), transform=ax.transAxes, ha="left", va="top",
                fontsize=STAMP_SIZE, color="k",
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", alpha=0.8, edgecolor="none"))
        images.append(render(fig))
        if args.verbose and (n % 10 == 0 or n == len(scene.indices) - 1):
            print(f"  topdown frame {n + 1}/{len(scene.indices)} (trajectory frame {k})", flush=True)
    plt.close(fig)
    return images


# ---------------------------------------------------------------------------
def sideview(run, scene, args):
    import matplotlib.pyplot as plt
    from matplotlib.colors import Normalize
    from matplotlib.ticker import FixedLocator, MaxNLocator
    from mpl_toolkits.mplot3d.art3d import Line3DCollection

    vmin, vmax = args.height_range or scene.height_range()
    norm = Normalize(vmin, vmax)
    crop = scene.crop
    z_lo, z_hi = args.z_range or scene.z_range()
    pc = run.protein_columns
    ms, lw = args.marker_scale, math.sqrt(args.marker_scale)
    fig = plt.figure(figsize=(7.0, 6.0), dpi=args.dpi)
    ax = fig.add_axes([-0.07, -0.02, 1.0, 1.04], projection="3d", computed_zorder=False)
    ax.set_proj_type("ortho")
    ticks = [-0.75 * crop, 0.0, 0.75 * crop]

    def draw(k, with_surface):
        data = scene.frame(k)
        points, far, rows = data["points"], data["far"], data["rows"]
        xyz = run.frames[k]
        ax.cla()
        # (c, d) monomers and bonds, under the surface.
        if len(rows):
            px, py, pz = rows[:, pc["x"]], rows[:, pc["y"]], rows[:, pc["z"]]
            if "bound_x" in pc:
                # scaffoldingBindingSite = surface: the bond ends on the monomer's own point of the
                # limit surface, which the proteins file carries.
                anchors = rows[:, [pc["bound_x"], pc["bound_y"], pc["bound_z"]]]
            else:
                anchors = xyz[rows[:, pc["vertex"]].astype(int)]
            segments = np.stack([np.column_stack([px, py, pz]), anchors], axis=1)
            ax.add_collection3d(Line3DCollection(segments, colors="0.45", linewidths=0.7 * lw, zorder=1))
            pairs = scene.pairs(rows)
            if len(pairs):
                p = np.column_stack([px, py, pz])
                ax.add_collection3d(Line3DCollection(np.stack([p[pairs[:, 0]], p[pairs[:, 1]]], axis=1),
                                                     colors="#303030", linewidths=1.2 * lw, zorder=2))
            ax.scatter(px, py, pz, s=26 * ms, c=monomer_colours(len(rows), run.n_monomers),
                       edgecolors="k", linewidths=0.5 * lw, depthshade=False, zorder=3)
        # (a) the limit surface, coloured by height above the far field.
        if with_surface:
            x, y, z = points[:, 0], points[:, 1], points[:, 2]
            surf = ax.plot_trisurf(x, y, z, triangles=data["faces"], cmap=HEIGHT_CMAP, norm=norm,
                                   linewidth=0.0, edgecolor="none", antialiased=False, shade=False, zorder=4)
            surf.set_array((z - far)[data["faces"]].mean(axis=1))
        # (b) the control mesh.
        ax.add_collection3d(Line3DCollection(data["segments"], colors="0.15", linewidths=0.35, alpha=0.45,
                                             zorder=5))
        ax.set_xlim(-crop, crop)
        ax.set_ylim(-crop, crop)
        ax.set_zlim(z_lo, z_hi)
        ax.set_box_aspect((2 * crop, 2 * crop, z_hi - z_lo), zoom=args.zoom)
        ax.view_init(elev=args.elev, azim=args.azim)
        ax.set_xlabel("x (nm)", labelpad=22)
        ax.set_ylabel("y (nm)", labelpad=22)
        ax.set_zlabel("z (nm)", labelpad=2)
        ax.xaxis.set_major_locator(FixedLocator(ticks))
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.zaxis.set_major_locator(MaxNLocator(nbins=3, steps=[1, 2, 5, 10]))
        ax.tick_params(labelsize=TICK_SIZE, pad=4)
        ax.tick_params(axis="z", pad=3)
        for artist in list(fig.texts):
            artist.remove()
        fig.text(0.03, 0.96, stamp(run, k, rows), ha="left", va="top", fontsize=STAMP_SIZE, color="k")

    a = float(args.surface_alpha)
    images = []
    for n, k in enumerate(scene.indices):
        draw(k, True)
        with_surface = render(fig).astype(np.float32)
        draw(k, False)
        without = render(fig).astype(np.float32)
        images.append(np.clip(a * with_surface + (1.0 - a) * without, 0, 255).astype(np.uint8))
        if args.verbose and (n % 10 == 0 or n == len(scene.indices) - 1):
            print(f"  sideview frame {n + 1}/{len(scene.indices)} (trajectory frame {k})", flush=True)
    plt.close(fig)
    if args.trim:
        images = trim_white_rows(images, margin=12)
    return images


def trim_white_rows(images, margin=12):
    """Cut the white bands above and below the content, the same rows in every frame."""
    stack = np.stack(images)
    content = (stack < 250).any(axis=(0, 2, 3))
    rows = np.where(content)[0]
    if rows.size == 0:
        return images
    lo = max(0, rows[0] - margin)
    hi = min(stack.shape[1], rows[-1] + 1 + margin)
    return [image[lo:hi] for image in images]


# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("view", choices=["topdown", "sideview"])
    parser.add_argument("directory")
    parser.add_argument("--prefix", default="input")
    parser.add_argument("--depth", type=int, default=3)
    parser.add_argument("--stride", type=int, default=None)
    parser.add_argument("--max-frames", type=int, default=100)
    parser.add_argument("--first-frame", type=int, default=0,
                        help="start at this trajectory frame (a close-up of the end of a run); "
                             "--stride and --max-frames then apply to the frames from there on")
    parser.add_argument("--crop", type=float, default=None)
    parser.add_argument("--fps", type=int, default=12)
    parser.add_argument("--dpi", type=int, default=100)
    parser.add_argument("--colors", type=int, default=128,
                        help="GIF palette size, one palette for the whole GIF (128 keeps the gradients)")
    parser.add_argument("--azim", type=float, default=-55.0)
    parser.add_argument("--elev", type=float, default=20.0)
    parser.add_argument("--zoom", type=float, default=0.95, help="sideview: box zoom in the figure")
    parser.add_argument("--surface-alpha", type=float, default=0.6, help="sideview: surface opacity")
    parser.add_argument("--no-trim", dest="trim", action="store_false",
                        help="sideview: keep the white bands above and below the flat 3D box")
    parser.add_argument("--height-range", type=float, nargs=2, default=None, metavar=("LO", "HI"),
                        help="colour scale of the height (nm) in place of the run's own percentiles, "
                             "so that several runs share one scale")
    parser.add_argument("--z-range", type=float, nargs=2, default=None, metavar=("LO", "HI"),
                        help="sideview: z limits of the box (nm) in place of the run's own range")
    parser.add_argument("--bonds", default=None,
                        help="CSV of monomer index pairs (i,j) to draw as the lattice bonds instead of the "
                             "distance-cutoff pairs; the topdown view then draws them too")
    parser.add_argument("--marker-scale", type=float, default=1.0,
                        help="monomer marker area times this, lattice line widths times its square root")
    parser.add_argument("--output", default=None)
    parser.add_argument("--quiet", dest="verbose", action="store_false")
    args = parser.parse_args()

    style()
    run = AssemblyLimitRun(args.directory, args.prefix, args.depth)
    first = min(max(0, args.first_frame), run.n_frames - 1)
    indices = [first + k for k in frame_indices(run.n_frames - first, args.stride, args.max_frames)]
    crop = args.crop if args.crop else default_crop(run)
    bonds = None
    if args.bonds:
        # the first two columns; a third (the bond's kind, analysis/nerdss_lattice) is ignored
        bonds = np.loadtxt(args.bonds, delimiter=",", skiprows=1, dtype=int, usecols=(0, 1))
    scene = Scene(run, indices, crop, bonds)
    if args.verbose:
        print(f"{args.directory}: {run.n_frames} trajectory frames -> {len(indices)} GIF frames, "
              f"depth {run.depth} ({len(scene.frame(indices[0])['faces'])} triangles in |x|,|y| < {crop:g} nm), "
              + (f"{len(scene.bonds)} lattice bonds from {args.bonds}" if scene.bonds is not None
                 else f"lattice bond cutoff {scene.cutoff:.2f} nm"), flush=True)
    if args.view == "topdown":
        images = topdown(run, scene, args)
        output = args.output or os.path.join(args.directory, "topdown_limit.gif")
    else:
        images = sideview(run, scene, args)
        output = args.output or os.path.join(args.directory, "sideview_3d.gif")
    save_gif(images, output, args.fps, args.colors)
    print(f"wrote {output}: {len(images)} frames at {args.fps} fps")
    return 0


if __name__ == "__main__":
    sys.exit(main())
