#!/usr/bin/env python3
"""The Loop limit surface of a protein-assembly run, frame by frame.

    python analysis/protein_assembly_limit_surface.py <run directory> [--prefix input]
        [--depth 3] [--frame -1]

Reads the files a membrane_dynamics run with proteinAssemblyEnabled writes
(docs/protein_assembly.md) and builds the Loop limit surface of every
trajectory frame from the control points:

  input.params                timeStep, meshpointOutputInterval, lFace, sideX/Y,
                              scaffoldingBondLength, proteinAssemblyMode
  meshpoint<prefix>.csv       x,y,z of every control point per frame
  surfacepoint<prefix>.csv    the limit positions of the vertices (cross-check)
  <prefix>face.csv            the triangles of the starting mesh
  <prefix>face_<iter>.csv     the triangles in force from that iteration on; an
                              edge-flip run writes one whenever the connectivity
                              changed since the last frame (absent otherwise)
  <prefix>vertex_type_begin.csv  x, y, z, type, mirror; type 1 = clamped
  <prefix>proteins.csv        iteration, monomer, x, y, z, nx, ny, nz, vertex, added_at

The subdivision itself is `membrane_fluid_surface.SubdividedSurface`: the
control net is subdivided `depth` times with the Loop rules SLIMED applies
(even vertex of valence n: 1 - n*beta on itself and beta on each neighbour
with Warren's beta = 3/(8n), which equals the cosine form
(1/n)(5/8 - (3/8 + cos(2 pi/n)/4)^2) at n = 6, the only interior valence of
these meshes; odd vertex: 3/8, 3/8, 1/8, 1/8; crease rule 3/4, 1/8, 1/8 and
the edge midpoint on the open outer boundary), and the subdivided net is then
pushed to the limit with the mask 1/2 self, 1/(2n) per neighbour.  The limit
positions of the original vertices come out equal to SLIMED's
surfacepoint*.csv to 1e-6 nm, which the command line prints as a check.

Everything is one sparse matrix per connectivity, applied to each frame that
uses it: one matrix for a run without flips, one per frame at most for a
fluid run (a frame takes the latest face file written at or before its
iteration).  With flips the mesh has vertices of valence other than 6; the
rules above are SLIMED's at every valence, so the cross-check against
surfacepoint*.csv holds there too.  `AssemblyLimitRun` holds the readers and
the matrices and is what `protein_assembly_styled_gifs.py` draws from.
"""

from __future__ import annotations

import argparse
import glob
import math
import os
import re
import sys
from collections import OrderedDict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from membrane_fluid_surface import SubdividedSurface  # noqa: E402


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
    """A (frames, vertices, 3) array; a trailing comma and a partial last line are dropped."""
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


def read_faces(path):
    faces = np.loadtxt(path, delimiter=",", dtype=np.int64)
    return faces.reshape(-1, 3)


def read_vertex_types(path):
    """(x, y, z, type, mirror) per vertex; a trailing comma is tolerated."""
    rows = []
    with open(path) as handle:
        for line in handle:
            line = line.strip().rstrip(",")
            if line:
                rows.append(np.fromstring(line, sep=","))
    return np.array(rows)


def read_proteins(path):
    with open(path) as handle:
        header = handle.readline().strip().split(",")
    data = np.genfromtxt(path, delimiter=",", skip_header=1)
    if data.ndim == 1:
        data = data.reshape(1, -1)
    return {name: i for i, name in enumerate(header)}, data


class AssemblyLimitRun:
    """A protein-assembly run with its Loop limit surface at `depth` levels.

    `limit_points(k)` is the fine net of frame k, `(n_fine, 3)`; its first N
    rows are the limit positions of the original vertices.  `fine_faces_at(k)`
    is the fine triangulation of that frame, `faces_at(k)` and
    `control_edges_at(k)` the control mesh's triangles and unique edges,
    `free` the vertices SLIMED moves (type 0).  The far field of a frame is
    the mean limit height of the free vertices currently beyond `far_radius`.
    `fine_faces`, `faces` and `control_edges` are those of frame 0.
    """

    def __init__(self, directory, prefix="input", depth=3, far_radius=None, cache=4):
        self.directory = directory
        self.prefix = prefix
        self.depth = int(depth)
        self.params = read_params(os.path.join(directory, "input.params"))
        self.dt = float(self.params.get("timeStep", 0.001))
        self.interval = int(self.params.get("meshpointOutputInterval", 1))
        self.lface = float(self.params.get("lFace", 5.0))
        self.side = min(float(self.params.get("sideX", 100.0)), float(self.params.get("sideY", 100.0)))
        # A periodic sheet: the generated mesh is the tile plus three image cells a side, and
        # `side` is the tile's.
        self.periodic = self.params.get("boundaryTypeX", "") == "Periodic" and \
            self.params.get("boundaryTypeY", "") == "Periodic"
        if self.periodic:
            self.side = min(float(self.params["sideX"]) - 6.0 * self.lface,
                            float(self.params["sideY"]) - 6.0 * math.sqrt(3.0) / 2.0 * self.lface)
        self.lbond = float(self.params.get("scaffoldingBondLength", 9.0))
        self.mode = self.params.get("proteinAssemblyMode", "rigid")
        self.in_plane = self.params.get("inPlaneDynamicsEnabled", "false") == "true"
        self.flips = self.params.get("edgeFlipEnabled", "false") == "true"

        self.frames = read_frames(os.path.join(directory, f"meshpoint{prefix}.csv"))
        self.n_frames, self.n_vertices = self.frames.shape[:2]
        self.frame_iterations = np.arange(self.n_frames) * self.interval

        # Connectivity: the face file in force at each frame.
        self.face_frames = {}
        pattern = re.compile(re.escape(prefix) + r"face_(\d+)\.csv$")
        for path in glob.glob(os.path.join(directory, f"{prefix}face_*.csv")):
            match = pattern.search(os.path.basename(path))
            if match:
                self.face_frames[int(match.group(1))] = read_faces(path)
        if not self.face_frames:
            self.face_frames[0] = read_faces(os.path.join(directory, f"{prefix}face.csv"))
        self._face_iterations = np.array(sorted(self.face_frames))
        self.faces = self.faces_at(0)
        # The faces that carry energy (<prefix>mesh_faces.csv, copy flag 0).  The copies of the
        # periodic image band are not re-mirrored after a flip and go stale: they are never drawn.
        # A flip rewrites its two faces in place, so the flag stays with the face's index.
        self.energy_face = None
        flags = os.path.join(directory, f"{prefix}mesh_faces.csv")
        if os.path.exists(flags):
            with open(flags) as handle:
                copy = np.array([int(line.split(",")[3]) for line in handle
                                 if line.strip() and not line.startswith("#")]) == 1
            if copy.any() and len(copy) == len(self.faces):
                self.energy_face = ~copy
        # The box of every frame (<prefix>box.csv of an elastic-box run), else the tile as built.
        self.box = None
        if self.periodic:
            tile = (float(self.params["sideX"]) - 6.0 * self.lface,
                    float(self.params["sideY"]) - 6.0 * math.sqrt(3.0) / 2.0 * self.lface)
            self.box = np.tile(np.array(tile), (self.n_frames, 1))
            log = os.path.join(directory, f"{prefix}box.csv")
            if os.path.exists(log):
                rows = np.genfromtxt(log, delimiter=",", names=True)
                at = np.searchsorted(rows["iteration"], self.frame_iterations, side="right") - 1
                at = np.clip(at, 0, len(rows) - 1)
                self.box = np.column_stack([rows["boxLengthX_nm"][at], rows["boxLengthY_nm"][at]])
            own = self.frames[0][np.unique(self.faces if self.energy_face is None else self.faces[self.energy_face])]
            self.box_centre = 0.5 * (own[:, :2].min(axis=0) + own[:, :2].max(axis=0))

        types = read_vertex_types(os.path.join(directory, f"{prefix}vertex_type_begin.csv"))
        self.free = types[:, 3] == 0
        xy0 = self.frames[0, :, :2]
        self.far_radius = 0.35 * self.side if far_radius is None else float(far_radius)
        self.far = self.free & (np.hypot(xy0[:, 0], xy0[:, 1]) > self.far_radius)
        self.protein_columns, self.proteins = read_proteins(os.path.join(directory, f"{prefix}proteins.csv"))
        # The lattice's size: the rows of the scaffolding file when it is
        # readable from here, else the largest monomer id seen so far.
        self.n_monomers = int(self.proteins[:, self.protein_columns["monomer"]].max()) + 1
        lattice_file = self.params.get("scaffoldingFileName", "")
        if os.path.exists(lattice_file):
            with open(lattice_file) as handle:
                rows = [line for line in handle if line.strip()]
            self.n_monomers = max(self.n_monomers, len(rows) - 1)

        self._surfaces = OrderedDict()
        self._cache = int(cache)
        self.surface = self.surface_at(0)
        self.fine_faces = self.surface.faces
        self.n_fine = self.surface.n_fine
        self.control_edges = self.control_edges_at(0)

    # -- connectivity --------------------------------------------------------
    def face_key(self, k):
        """Iteration of the face file in force at frame k."""
        usable = self._face_iterations[self._face_iterations <= self.frame_iterations[k]]
        return int(usable[-1]) if usable.size else int(self._face_iterations[0])

    def faces_at(self, k):
        return self.face_frames[self.face_key(k)]

    def surface_at(self, k):
        key = self.face_key(k)
        surface = self._surfaces.get(key)
        if surface is None:
            surface = SubdividedSurface(self.face_frames[key], self.n_vertices, levels=self.depth)
            self._surfaces[key] = surface
            while len(self._surfaces) > self._cache:
                self._surfaces.popitem(last=False)
        else:
            self._surfaces.move_to_end(key)
        return surface

    def fine_faces_at(self, k):
        """The fine triangulation of frame k; on a periodic sheet, of its energy faces only."""
        fine = self.surface_at(k).faces
        if self.energy_face is None:
            return fine
        # each level appends the four children of every face in four blocks, in face order
        parent = np.arange(len(fine))
        for level in range(self.depth, 0, -1):
            parent %= len(self.faces) * 4 ** (level - 1)
        return fine[self.energy_face[parent]]

    def box_at(self, k):
        """(centre x, centre y, length x, length y) of the periodic box in frame k, or None."""
        if self.box is None:
            return None
        lx, ly = self.box[k]
        cx, cy = self.box_centre * self.box[k] / self.box[0]
        return float(cx), float(cy), float(lx), float(ly)

    def control_edges_at(self, k):
        faces = self.faces_at(k)
        if self.energy_face is not None:
            faces = faces[self.energy_face]
        edges = np.vstack([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]])
        edges.sort(axis=1)
        return np.unique(edges, axis=0)

    # -- per frame -----------------------------------------------------------
    def limit_points(self, k):
        return self.surface_at(k).limit_points(self.frames[k])

    def far_mean(self, k, limit=None):
        """Mean limit height of the free vertices beyond far_radius in frame k."""
        if limit is None:
            limit = self.limit_points(k)
        own = limit[: self.n_vertices]
        far = self.free & (np.hypot(own[:, 0], own[:, 1]) > self.far_radius)
        return float(own[far, 2].mean())

    def proteins_at(self, k):
        """The monomers present at frame k, sorted by the iteration they were added."""
        pc = self.protein_columns
        rows = self.proteins[self.proteins[:, pc["iteration"]] == self.frame_iterations[k]]
        order = np.argsort(rows[:, pc["added_at"]], kind="stable")
        return rows[order]

    def lattice_bond_length(self):
        """1.5 times the shortest monomer pair distance anywhere in the proteins file."""
        pc = self.protein_columns
        shortest = np.inf
        for iteration in np.unique(self.proteins[:, pc["iteration"]]):
            rows = self.proteins[self.proteins[:, pc["iteration"]] == iteration]
            if len(rows) < 2:
                continue
            xyz = rows[:, [pc["x"], pc["y"], pc["z"]]]
            d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
            d[np.arange(len(rows)), np.arange(len(rows))] = np.inf
            shortest = min(shortest, float(d.min()))
        return 1.5 * shortest if np.isfinite(shortest) else 0.0

    def lattice_pairs(self, rows, cutoff):
        """Index pairs (i, j), i < j, of monomers in `rows` closer than `cutoff`."""
        pc = self.protein_columns
        xyz = rows[:, [pc["x"], pc["y"], pc["z"]]]
        d = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
        i, j = np.where(np.triu(d < cutoff, k=1))
        return np.column_stack([i, j])

    # -- checks ----------------------------------------------------------------
    def check_against_surfacepoints(self, k=-1):
        """Max distance between the original vertices' limit positions and surfacepoint*.csv."""
        path = os.path.join(self.directory, f"surfacepoint{self.prefix}.csv")
        if not os.path.exists(path):
            return None
        written = read_frames(path)
        k = k % min(self.n_frames, written.shape[0])
        limit = self.limit_points(k)[: self.n_vertices]
        return float(np.abs(limit - written[k])[self.free].max())


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directory")
    parser.add_argument("--prefix", default="input")
    parser.add_argument("--depth", type=int, default=3)
    parser.add_argument("--frame", type=int, default=-1)
    args = parser.parse_args()

    run = AssemblyLimitRun(args.directory, args.prefix, args.depth)
    k = args.frame % run.n_frames
    limit = run.limit_points(k)
    control = run.frames[k]
    print(f"{args.directory}: {run.n_frames} frames, {run.n_vertices} control points, "
          f"{run.n_fine} limit points and {len(run.fine_faces)} triangles at depth {run.depth}")
    err = run.check_against_surfacepoints(k)
    if err is not None:
        print(f"  frame {k}: original-vertex limits vs surfacepoint{run.prefix}.csv: max |diff| {err:.2e} nm")
    print(f"  in-plane dynamics {'on' if run.in_plane else 'off'}, edge flips {'on' if run.flips else 'off'}, "
          f"{len(run.face_frames)} face file(s)")
    offset = (limit[: run.n_vertices, 2] - control[:, 2])[run.far]
    print(f"  frame {k}: limit surface minus control points in the far field: "
          f"mean {offset.mean():+.4f} nm, max |.| {np.abs(offset).max():.4f} nm")
    print(f"  far field at frame {k}: {run.far_mean(k, limit):.3f} nm from {int(run.far.sum())} vertices "
          f"beyond r = {run.far_radius:.0f} nm")
    rows = run.proteins_at(k)
    print(f"  monomers at frame {k}: {len(rows)} of {run.n_monomers}; "
          f"lattice bond cutoff {run.lattice_bond_length():.2f} nm")
    return 0


if __name__ == "__main__":
    sys.exit(main())
