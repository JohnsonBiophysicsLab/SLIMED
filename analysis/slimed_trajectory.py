#!/usr/bin/env python3
"""Read, export and write the binary trajectory of the dynamics driver.

A run with ``trajectoryFormat = binary`` leaves one ``trajectory<name>.sltrj``
in place of meshpoint/surfacepoint/faceenergy/vertexforce<name>.csv,
<name>face_<n>.csv, <name>proteins.csv and EnergyForce.csv. The layout is in
include/io/Trajectory_file.hpp, the keys in docs/binary_trajectory.md.

In a script::

    from slimed_trajectory import Trajectory
    t = Trajectory("run_dir")              # or the file itself
    t.iterations                           # iteration of every frame
    t.mesh(k), t.faces(k), t.surface(k)    # (N, 3), (F, 3), (N, 3)
    t.array("mesh")                        # all frames, (frames, N, 3)
    t.proteins(k)                          # dict of columns, one row per monomer
    t.energies()                           # every step, (steps + 1, 8)

From the shell::

    python slimed_trajectory.py info   RUN
    python slimed_trajectory.py export RUN [--out DIR]   # the CSV files again
    python slimed_trajectory.py pack   RUN               # CSV run -> .sltrj

``export`` is for the scripts that read the CSV files. From a file written
with ``trajectoryPrecision = double`` it gives them back byte for byte; from
a single-precision one the numbers agree to float32 (relative 6e-8).
``pack`` converts a run written as CSV and compares every number it stored
with the text; it never deletes anything.

Only numpy is needed (scipy for ``surface()`` of a file without the surface).
"""

import argparse
import glob
import itertools
import os
import re
import struct
import sys
import zlib

import numpy as np

FILE_MAGIC = b"SLMTRAJ\n"
FILE_HEADER = struct.Struct("<8sII")
VERSION, BYTE_ORDER = 1, 0x01020304
CHUNK_HEADER = struct.Struct("<4sIqQII")
METADATA, FRAME, ENERGY = 1, 2, 3
DTYPES = {"f": "<f4", "d": "<f8", "i": "<i4", "b": "u1"}

PROTEIN_COLUMNS = (  # (CSV columns, array)
    (("monomer",), "protein_monomer"),
    (("x", "y", "z"), "protein_position"),
    (("nx", "ny", "nz"), "protein_normal"),
    (("vertex",), "protein_vertex"),
    (("added_at",), "protein_added_at"),
    (("face",), "protein_face"),
    (("v0", "v1", "v2"), "protein_corners"),
    (("b0", "b1", "b2"), "protein_barycentric"),
    (("bound_x", "bound_y", "bound_z"), "protein_bound_point"),
)


# ---------------------------------------------------------------------------
# chunks
# ---------------------------------------------------------------------------
def _decode(payload, wanted=None):
    """The arrays of a chunk, all of them or those named in `wanted`."""
    arrays = {}
    count, = struct.unpack_from("<I", payload, 0)
    at = 4
    for _ in range(count):
        length = payload[at]
        name = payload[at + 1:at + 1 + length].decode()
        at += 1 + length
        kind, codec, dimensions = struct.unpack_from("<BBB", payload, at)
        at += 3
        shape = struct.unpack_from("<%dq" % dimensions, payload, at)
        at += 8 * dimensions
        stored, = struct.unpack_from("<Q", payload, at)
        at += 8
        if wanted is None or name in wanted:
            dtype = np.dtype(DTYPES[chr(kind)])
            data = payload[at:at + stored]
            if codec == 1:
                data = np.frombuffer(zlib.decompress(data), np.uint8).reshape(dtype.itemsize, -1).T.tobytes()
            elif codec != 0:
                raise ValueError("array %s has an unknown codec %d" % (name, codec))
            arrays[name] = np.frombuffer(data, dtype).reshape(shape, order="F")
        at += stored
    return arrays


def _encode(arrays):
    parts = [struct.pack("<I", len(arrays))]
    for name, values in arrays.items():
        values = np.asarray(values)
        kind = next(k for k, d in DTYPES.items() if np.dtype(d) == values.dtype)
        plain = values.tobytes(order="F")
        packed = zlib.compress(
            np.frombuffer(plain, np.uint8).reshape(-1, values.dtype.itemsize).T.tobytes(), 6)
        codec, data = (1, packed) if len(packed) < len(plain) else (0, plain)
        parts.append(struct.pack("<B", len(name)) + name.encode()
                     + struct.pack("<BBB", ord(kind), codec, values.ndim)
                     + struct.pack("<%dq" % values.ndim, *values.shape) + struct.pack("<Q", len(data)))
        parts.append(data)
    return b"".join(parts)


class _Writer:
    def __init__(self, path, metadata):
        self.handle = open(path, "wb")
        self.handle.write(FILE_HEADER.pack(FILE_MAGIC, VERSION, BYTE_ORDER))
        text = "".join("%s = %s\n" % item for item in metadata.items()).encode()
        self.write(METADATA, 0, {"text": np.frombuffer(text, np.uint8).reshape(-1, 1)})

    def write(self, kind, iteration, arrays):
        payload = _encode(arrays)
        head = CHUNK_HEADER.pack(b"SLCK", kind, iteration, len(payload), zlib.crc32(payload), 0)[:-4]
        self.handle.write(head + struct.pack("<I", zlib.crc32(head)) + payload)


def find_trajectory(path, prefix=None):
    """The .sltrj file at `path`: the file itself, or the one in that run directory."""
    if os.path.isfile(path):
        return path
    found = sorted(glob.glob(os.path.join(path, "trajectory%s.sltrj" % ("*" if prefix is None else prefix))))
    if len(found) != 1:
        raise FileNotFoundError("%s holds %d trajectory files, not one" % (path, len(found)))
    return found[0]


class Trajectory:
    """One .sltrj file. Opening it reads the chunk headers only, so a run in
    progress can be opened: its frames so far are there, and a chunk that is
    still being written is left out (`truncated` is then True)."""

    def __init__(self, path, prefix=None):
        self.path = find_trajectory(path, prefix)
        self.metadata = {}
        self.truncated = False
        self._handle = open(self.path, "rb")
        self._frames, self._energies = [], []
        self._faces_at = None
        size = os.fstat(self._handle.fileno()).st_size
        header = self._handle.read(FILE_HEADER.size)
        if len(header) < FILE_HEADER.size or not header.startswith(FILE_MAGIC):
            raise ValueError("%s is not a SLIMED trajectory" % self.path)
        _, version, order = FILE_HEADER.unpack(header)
        if (version, order) != (VERSION, BYTE_ORDER):
            raise ValueError("%s: version %d or its byte order is not supported" % (self.path, version))
        at, iterations = FILE_HEADER.size, []
        while at < size:
            self._handle.seek(at)
            head = self._handle.read(CHUNK_HEADER.size)
            if len(head) < CHUNK_HEADER.size:
                self.truncated = True
                break
            magic, kind, iteration, length, crc, head_crc = CHUNK_HEADER.unpack(head)
            if magic != b"SLCK" or zlib.crc32(head[:-4]) != head_crc:
                raise ValueError("%s is damaged at byte %d" % (self.path, at))
            at += CHUNK_HEADER.size
            if at + length > size:
                self.truncated = True
                break
            chunk = (at, length, crc)
            if kind == FRAME:
                self._frames.append(chunk)
                iterations.append(iteration)
            elif kind == ENERGY:
                self._energies.append(chunk)
            elif kind == METADATA:
                text = _decode(self._payload(chunk))["text"].tobytes().decode()
                self.metadata.update(line.split(" = ", 1) for line in text.splitlines())
            at += length
        self.iterations = np.array(iterations, dtype=np.int64)
        self.prefix = re.sub(r"^trajectory|\.sltrj$", "", os.path.basename(self.path))

    def __len__(self):
        return len(self._frames)

    def close(self):
        self._handle.close()

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()

    def _payload(self, chunk):
        at, length, crc = chunk
        self._handle.seek(at)
        payload = self._handle.read(length)
        if zlib.crc32(payload) != crc:
            raise ValueError("%s: the chunk at byte %d is damaged" % (self.path, at))
        return payload

    def frame(self, k, names=None):
        """Every array of frame k as stored (`names`: only those)."""
        return _decode(self._payload(self._frames[k]), names)

    def _one(self, k, name):
        arrays = self.frame(k, (name,))
        if name not in arrays:
            raise KeyError("%s: frame %d has no %s" % (self.path, k, name))
        return arrays[name]

    def mesh(self, k):
        """Control points of frame k, what meshpoint<name>.csv holds."""
        return self._one(k, "mesh")

    def faces(self, k):
        """The triangles of frame k: those of the last frame at or before it that stored them."""
        if self._faces_at is None:
            self._faces_at = [i for i in range(len(self)) if "faces" in self.frame(i, ("faces",))]
        k = range(len(self))[k]
        return self._one(max(i for i in self._faces_at if i <= k), "faces")

    def face_frames(self):
        """{iteration: triangles} of every frame that stored them."""
        out = {}
        for k in range(len(self)):
            arrays = self.frame(k, ("faces",))
            if "faces" in arrays:
                out[int(self.iterations[k])] = arrays["faces"]
        return out

    def surface(self, k):
        """Limit positions of the vertices in frame k: the stored ones, what
        surfacepoint<name>.csv holds, or those of the control points when the
        run left them out (trajectorySurfaceOutput = false). The two are the
        same on a clamped sheet; with periodic images or the elastic box the
        stored surface is from before the images are copied and the box is
        rescaled, and differs, most of all on the images."""
        arrays = self.frame(k, ("surface", "mesh"))
        if "surface" in arrays:
            return arrays["surface"]
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from membrane_fluid_surface import Connectivity, limit_mask_matrix
        mesh = arrays["mesh"].astype(float)
        return limit_mask_matrix(Connectivity(self.faces(k), len(mesh))) @ mesh

    def proteins(self, k):
        """{array: values} of the assembled monomers of frame k, in the order they were added."""
        return {name: values for name, values in self.frame(k).items() if name.startswith("protein_")}

    def array(self, name, frames=slice(None)):
        """One array of many frames, stacked. For those whose size does not change: not the proteins."""
        return np.stack([self._one(k, name) for k in range(len(self))[frames]])

    def energies(self):
        """The rows of EnergyForce.csv: row 0 the starting state, row k the state after step k.
        `metadata['energy_columns']` names the columns."""
        rows = list(self.energy_blocks())
        return np.concatenate(rows) if rows else np.empty((0, 8))

    def energy_blocks(self):
        """The same rows, a chunk at a time: a long run has more than fit in memory."""
        for chunk in self._energies:
            yield _decode(self._payload(chunk))["energy"]


# ---------------------------------------------------------------------------
# export: .sltrj -> the CSV files
# ---------------------------------------------------------------------------
def _csv_line(values, digits):
    flat = np.asarray(values, dtype=float).ravel()
    return ("%%.%dg," % digits * flat.size) % tuple(flat.tolist()) + "\n"


def export_csv(trajectory, directory):
    """Write the CSV files the run would have written; returns their names."""
    t, prefix = trajectory, trajectory.prefix
    os.makedirs(directory, exist_ok=True)
    handles, written = {}, []

    def out(name):
        if name not in handles:
            written.append(name)
            path = os.path.join(directory, name)
            if os.path.exists(path):
                raise FileExistsError("%s is already there; export into another directory (--out)" % path)
            handles[name] = open(path, "w")
        return handles[name]

    per_frame = (("mesh", "meshpoint", 8), ("surface", "surfacepoint", 8),
                 ("face_energy", "faceenergy", 7), ("vertex_force", "vertexforce", 7))
    try:
        for k, iteration in enumerate(t.iterations):
            arrays = t.frame(k)
            for name, stem, digits in per_frame:
                if name in arrays:
                    out("%s%s.csv" % (stem, prefix)).write(_csv_line(arrays[name], digits))
            if "faces" in arrays and t.metadata.get("edgeFlipEnabled") == "true":
                np.savetxt(out("%sface_%d.csv" % (prefix, iteration)), arrays["faces"], fmt="%d", delimiter=",")
                handles.pop("%sface_%d.csv" % (prefix, iteration)).close()
            if "protein_monomer" in arrays:
                present = [(columns, arrays[name]) for columns, name in PROTEIN_COLUMNS if name in arrays]
                fresh = prefix + "proteins.csv" not in handles
                handle = out(prefix + "proteins.csv")
                if fresh:
                    handle.write(",".join(["iteration"] + [c for columns, _ in present for c in columns]) + "\n")
                form = "%d" % iteration + "".join(
                    ",%d" if values.dtype.kind == "i" else ",%.10g" for _, values in present
                    for _ in range(values.shape[1])) + "\n"
                columns = [column.tolist() for _, values in present for column in values.T]
                handle.writelines(form % row for row in zip(*columns))
        for k, block in enumerate(t.energy_blocks()):
            handle = out("EnergyForce.csv")
            if k == 0:
                handle.write(t.metadata["energy_columns"] + "\n")
            form = ", ".join(["%.6g"] * block.shape[1]) + "\n"
            handle.writelines(form % tuple(row) for row in block.tolist())
    finally:
        for handle in handles.values():
            handle.close()
    return written


# ---------------------------------------------------------------------------
# pack: the CSV files -> .sltrj
# ---------------------------------------------------------------------------
def _read_params(path):
    params = {}
    with open(path) as handle:
        for line in handle:
            line = line.split("#")[0]
            if "=" in line:
                key, value = line.split("=", 1)
                params[key.strip()] = value.strip()
    return params


def _whole_lines(path):
    """The finished lines of a file: a killed run can leave half of one at the end."""
    if not os.path.exists(path):
        return
    with open(path) as handle:
        for line in handle:
            if line.endswith("\n"):
                yield line


def _numbers(line):
    return np.fromstring(line.rstrip().rstrip(","), sep=",")


def _protein_frames(path):
    """(header, {iteration: rows}) one iteration at a time."""
    header, rows, current = None, [], None
    for line in _whole_lines(path):
        if header is None:
            header = line.strip().split(",")
            continue
        row = _numbers(line)
        if len(row) != len(header):
            return  # cut short
        if current is not None and row[0] != current:
            yield header, int(current), np.array(rows)
            rows = []
        current = row[0]
        rows.append(row)
    if rows:
        yield header, int(current), np.array(rows)


def _csv_frames(directory, prefix, interval):
    """The frames of a CSV run, as (iteration, arrays in float64 / int32)."""
    path = lambda name: os.path.join(directory, name)
    meshes = _whole_lines(path("meshpoint%s.csv" % prefix))
    others = {name: _whole_lines(path("%s%s.csv" % (stem, prefix)))
              for name, stem in (("surface", "surfacepoint"), ("face_energy", "faceenergy"),
                                 ("vertex_force", "vertexforce"))
              if os.path.exists(path("%s%s.csv" % (stem, prefix)))}
    columns = {"surface": 3, "face_energy": 4, "vertex_force": 12}
    # A log with a row per frame knows the iterations, a seeded run's start included.
    iterations = None
    for log in ("assembly", "box", "lipid", "bead"):
        rows = list(_whole_lines(path("%s%s.csv" % (prefix, log))))[1:]
        if rows:
            iterations = [int(float(row.split(",")[0])) for row in rows]
            break
    faces = {int(re.search(r"face_(\d+)\.csv$", p).group(1)): p
             for p in glob.glob(path(glob.escape(prefix) + "face_*.csv"))}
    read_faces = lambda p: np.loadtxt(p, delimiter=",", dtype=np.int32, ndmin=2)
    proteins = _protein_frames(path(prefix + "proteins.csv"))
    waiting = next(proteins, None)

    for k, line in enumerate(meshes):
        if iterations is not None and k >= len(iterations):
            return
        iteration = k * interval if iterations is None else iterations[k]
        arrays = {"mesh": _numbers(line).reshape(-1, 3)}
        for name, lines in others.items():
            other = next(lines, None)
            if other is None:
                return  # the run was stopped inside this frame
            arrays[name] = _numbers(other).reshape(-1, columns[name])
        if iteration in faces:
            arrays["faces"] = read_faces(faces[iteration])
        elif k == 0:
            arrays["faces"] = read_faces(path(prefix + "face.csv"))
        while waiting is not None and waiting[1] < iteration:
            waiting = next(proteins, None)
        if waiting is not None and waiting[1] == iteration:
            header, _, rows = waiting
            for names, array in PROTEIN_COLUMNS:
                if names[0] in header:
                    values = rows[:, [header.index(n) for n in names]]
                    whole = array in ("protein_monomer", "protein_vertex", "protein_added_at", "protein_face",
                                      "protein_corners")
                    arrays[array] = values.astype(np.int32) if whole else values
        yield iteration, arrays


def _energy_blocks(path, size=20000):
    rows = []
    for k, line in enumerate(_whole_lines(path)):
        if k:
            rows.append(line)
        if len(rows) == size:
            yield np.array([_numbers(row) for row in rows])
            rows = []
    if rows:
        yield np.array([_numbers(row) for row in rows])


def pack_csv(directory, output=None, prefix="input", double=False, surface=True, energies=True):
    """Convert a CSV run to .sltrj and check the result against the text.

    Returns (output path, bytes of the CSV files it holds, bytes written)."""
    path = lambda name: os.path.join(directory, name)
    if not os.path.exists(path("meshpoint%s.csv" % prefix)):
        raise FileNotFoundError("%s has no meshpoint%s.csv" % (directory, prefix))
    output = output or path("trajectory%s.sltrj" % prefix)
    if os.path.exists(output):
        raise FileExistsError(output + " is already there")
    params = _read_params(path(prefix + ".params"))
    interval = int(params.get("meshpointOutputInterval", 1))
    energy_path = path("EnergyForce.csv")
    energies = energies and os.path.exists(energy_path)
    face_files = glob.glob(path(glob.escape(prefix) + "face_*.csv"))
    metadata = {"timeStep": params.get("timeStep", "unknown"), "meshpointOutputInterval": interval,
                "trajectoryPrecision": "double" if double else "single",
                "edgeFlipEnabled": "true" if face_files else "false", "packed_from": "csv"}
    if energies:
        metadata["energy_columns"] = next(_whole_lines(energy_path)).strip()
    real = np.dtype("<f8" if double else "<f4")

    def stored(arrays):
        return {name: values.astype(real) if values.dtype.kind == "f" else values.astype("<i4")
                for name, values in arrays.items() if surface or name != "surface"}

    partial = output + ".part"
    writer = _Writer(partial, metadata)
    with writer.handle, np.errstate(over="ignore"):
        frames = 0
        for iteration, arrays in _csv_frames(directory, prefix, interval):
            writer.write(FRAME, iteration, stored(arrays))
            frames += 1
        if energies:
            for block in _energy_blocks(energy_path):
                writer.write(ENERGY, 0, stored({"energy": block}))

    # Read the file back and the text again: the same frames, the same numbers.
    tolerance = 0.0 if double else 2.0 ** -24

    def same(text, binary):
        text, binary = np.asarray(text, dtype=float), np.asarray(binary, dtype=float)
        if text.shape != binary.shape:
            return False
        close = np.abs(text - binary) <= tolerance * np.abs(text) + (0.0 if double else 1e-45)
        return bool(np.all(close | (text == binary) | ~np.isfinite(binary)))

    with Trajectory(partial) as t:
        good = len(t) == frames and not t.truncated
        for k, (iteration, arrays) in enumerate(_csv_frames(directory, prefix, interval)):
            back = t.frame(k)
            good = good and t.iterations[k] == iteration and all(
                same(values, back[name]) for name, values in arrays.items() if surface or name != "surface")
        if good and energies:
            good = all(text is not None and block is not None and same(text, block) for text, block
                       in itertools.zip_longest(_energy_blocks(energy_path), t.energy_blocks()))
    if not good:
        raise RuntimeError("%s does not read back as the CSV files; the CSV files are untouched" % partial)
    os.rename(partial, output)

    held = [path("%s%s.csv" % (stem, prefix)) for stem in ("meshpoint", "faceenergy", "vertexforce")]
    held += [path(prefix + "proteins.csv")] + face_files
    held += [path("surfacepoint%s.csv" % prefix)] if surface else []
    held += [energy_path] if energies else []
    return output, sum(os.path.getsize(p) for p in held if os.path.exists(p)), os.path.getsize(output)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    info = commands.add_parser("info", help="what a trajectory holds")
    export = commands.add_parser("export", help="write the CSV files of a trajectory")
    pack = commands.add_parser("pack", help="convert the CSV files of a run")
    for command in (info, export):
        command.add_argument("run", help="run directory or .sltrj file")
    export.add_argument("--out", help="directory for the CSV files (default: beside the trajectory)")
    pack.add_argument("run", help="run directory")
    pack.add_argument("--prefix", default="input", help="name the driver was run with (default: input)")
    pack.add_argument("--output", help="default: <run>/trajectory<prefix>.sltrj")
    pack.add_argument("--double", action="store_true", help="float64 (exact) rather than float32")
    pack.add_argument("--no-surface", action="store_true", help="leave surfacepoint<prefix>.csv out")
    pack.add_argument("--no-energies", action="store_true", help="leave EnergyForce.csv out")
    args = parser.parse_args(argv)

    if args.command == "pack":
        output, before, after = pack_csv(args.run, args.output, args.prefix, args.double, not args.no_surface,
                                         not args.no_energies)
        print("%s: %.1f MB of CSV in %.1f MB (%.1fx), checked against the text; the CSV files are untouched"
              % (output, before / 1e6, after / 1e6, before / after))
        return
    with Trajectory(args.run) as t:
        if args.command == "export":
            print("\n".join(export_csv(t, args.out or os.path.dirname(os.path.abspath(t.path)))))
            return
        print("%s: %d frames, %.1f MB%s" % (t.path, len(t), os.path.getsize(t.path) / 1e6,
                                            ", and an unfinished chunk at the end" if t.truncated else ""))
        for key, value in t.metadata.items():
            print("  %s = %s" % (key, value))
        if len(t):
            print("  iterations %d to %d; the last frame:" % (t.iterations[0], t.iterations[-1]))
            for name, values in t.frame(-1).items():
                print("    %-20s %-8s %s" % (name, values.dtype, " x ".join(map(str, values.shape))))
        print("  %d rows of energies" % sum(len(block) for block in t.energy_blocks()))


if __name__ == "__main__":
    main()
