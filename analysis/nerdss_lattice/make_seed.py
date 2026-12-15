#!/usr/bin/env python
"""A seed for the dynamics driver from one trajectory frame of an earlier run.

    make_seed.py <run folder> <new run folder> [--iteration N] [--input FILE]
                 [--checkpoint-steps M] [--max-iterations K] [--set KEY=VALUE ...]

A run that ended without a checkpoint still has its frames. This reads one of
them out of the run's outputs (meshpointinput.csv, inputface_<n>.csv,
inputbox.csv, inputproteins.csv, inputassembly.csv; "input" being the name the
driver is run with) and writes, into the new run folder,

    seed.dat       the frame as the driver's seedStateFile reads it
                   (include/io/Dynamics_seed.hpp)
    input.params   the old run's input with `seedStateFile = seed.dat` added
                   (and the checkpoint keys with --checkpoint-steps)

The driver run in that folder starts a new trajectory at the frame's iteration:
see docs/protein_assembly.md, "Starting from a frame", for what a frame does
not hold. Without --iteration the last frame that every file holds whole is
used. --input names the parameter file to copy when it is not the run folder's
input.params (a folder brought back with `cluster.sh frames` has the cluster's
paths in input.params.cluster). --set replaces a key of the input or adds one:
for numerical settings only (the lattice solve, the outputs), since the seeded
run is meant to be the same model as the run the frame came from.

The numbers are copied as text, so the seed has the digits the run wrote.
"""
import argparse
import os
import re
import sys


def read_params(path):
    values = {}
    with open(path) as handle:
        for line in handle:
            line = line.split("#", 1)[0].strip()
            if "=" in line:
                key, value = line.split("=", 1)
                values[key.strip()] = value.strip()
    return values


def csv_rows(path):
    """Header and rows (lists of strings) of a comma-separated log; rows that
    are shorter than the header (a write cut off by the end of the job) are
    dropped."""
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split(",")
        rows = []
        for line in handle:
            if not line.endswith("\n"):
                continue
            fields = line.rstrip("\n").split(",")
            if len(fields) == len(header):
                rows.append(fields)
    return header, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run", help="folder of the run to take the frame from")
    parser.add_argument("new_run", help="folder to write seed.dat and input.params into")
    parser.add_argument("--iteration", type=int, default=None, help="the frame's iteration (default: the last whole one)")
    parser.add_argument("--input", default=None, help="parameter file to copy (default: <run>/input.params)")
    parser.add_argument("--name", default="input", help="the name the driver was run with (default: input)")
    parser.add_argument("--checkpoint-steps", type=int, default=None,
                        help="add checkpointOutputFile = run.ckpt and this checkpointOutputInterval")
    parser.add_argument("--max-iterations", type=int, default=None, help="replace maxIterations")
    parser.add_argument("--set", action="append", default=[], metavar="KEY=VALUE",
                        help="replace this key of the input, or add it (repeatable)")
    args = parser.parse_args()
    if args.checkpoint_steps is not None and args.checkpoint_steps <= 0:
        parser.error("--checkpoint-steps must be positive")
    overrides = []
    for item in args.set:
        if "=" not in item or not item.split("=", 1)[0].strip():
            parser.error("--set takes KEY=VALUE, not %r" % item)
        overrides.append(tuple(part.strip() for part in item.split("=", 1)))

    run = args.run
    name = args.name
    input_path = args.input or os.path.join(run, name + ".params")
    params = read_params(os.path.join(run, name + ".params"))
    path = lambda suffix: os.path.join(run, suffix)

    # The frames: one line of control points per frame in meshpoint<name>.csv,
    # in the order of the rows of the assembly and box logs.
    with open(path("meshpoint" + name + ".csv")) as handle:
        mesh_lines = [line for line in handle if line.endswith("\n")]
    if not mesh_lines:
        sys.exit("make_seed: meshpoint%s.csv holds no whole frame" % name)
    width = len(mesh_lines[0].rstrip("\n").rstrip(",").split(","))
    if width % 3:
        sys.exit("make_seed: the first frame has %d numbers, not three per vertex" % width)
    n_vertices = width // 3

    box = csv_rows(path(name + "box.csv")) if os.path.exists(path(name + "box.csv")) else None
    assembly = csv_rows(path(name + "assembly.csv")) if os.path.exists(path(name + "assembly.csv")) else None
    if assembly is not None:
        iterations = [int(row[0]) for row in assembly[1]]
    elif box is not None:
        iterations = [int(row[0]) for row in box[1]]
    else:
        every = int(params.get("meshpointOutputInterval", "0"))
        if every <= 0:
            sys.exit("make_seed: no log gives the frames' iterations and the input has no meshpointOutputInterval")
        iterations = [k * every for k in range(len(mesh_lines))]

    def whole_frame(k):
        if k >= len(mesh_lines) or k >= len(iterations):
            return False
        return len(mesh_lines[k].rstrip("\n").rstrip(",").split(",")) == width

    proteins = None
    if assembly is not None:
        header, rows = csv_rows(path(name + "proteins.csv"))
        proteins = (header, {})
        for row in rows:
            proteins[1].setdefault(int(row[0]), []).append(row)

    def usable(k):
        if not whole_frame(k):
            return False
        iteration = iterations[k]
        if box is not None and not any(int(row[0]) == iteration for row in box[1]):
            return False
        if assembly is not None:
            active = int(assembly[1][k][assembly[0].index("active")])
            if len(proteins[1].get(iteration, [])) != active:
                return False
        return True

    if args.iteration is None:
        candidates = [k for k in range(min(len(mesh_lines), len(iterations))) if usable(k)]
        if not candidates:
            sys.exit("make_seed: no frame is whole in every file")
        k = candidates[-1]
    else:
        if args.iteration not in iterations:
            sys.exit("make_seed: no frame at iteration %d" % args.iteration)
        k = iterations.index(args.iteration)
        if not usable(k):
            sys.exit("make_seed: the frame at iteration %d is not whole in every file" % args.iteration)
    iteration = iterations[k]

    coords = mesh_lines[k].rstrip("\n").rstrip(",").split(",")

    # The connectivity: the last face frame at or before the iteration (one is
    # written only when a flip changed it), else the starting one.
    face_file = path(name + "face.csv")
    best = -1
    for entry in os.listdir(run):
        match = re.fullmatch(re.escape(name) + r"face_(\d+)\.csv", entry)
        if match and best < int(match.group(1)) <= iteration:
            best = int(match.group(1))
            face_file = path(entry)
    with open(face_file) as handle:
        faces = [line.strip().split(",") for line in handle if line.strip()]
    if any(len(face) != 3 for face in faces):
        sys.exit("make_seed: %s is not three vertices per line" % face_file)

    scale = ["1", "1", "1"]
    if box is not None:
        row = next(row for row in box[1] if int(row[0]) == iteration)
        scale = [row[box[0].index(column)] for column in ("scaleX", "scaleY", "scaleZ")]

    subunits = []
    counters = ["-1", "-1", "-1"]
    if assembly is not None:
        header = proteins[0]
        column = {key: header.index(key) for key in header}
        surface = "face" in column
        for row in proteins[1][iteration]:
            fields = [row[column[key]] for key in ("monomer", "added_at", "x", "y", "z", "nx", "ny", "nz")]
            if surface:
                fields += [row[column[key]] for key in ("face", "v0", "v1", "v2", "b0", "b1", "b2")]
            else:
                fields += ["-1", "-1", "-1", "-1", "0", "0", "0"]
            subunits.append(fields)
        log = assembly[1][k]
        counters = [log[assembly[0].index(key)] for key in ("attempts", "accepted", "rejected")]

    os.makedirs(args.new_run, exist_ok=True)
    seed_path = os.path.join(args.new_run, "seed.dat")
    with open(seed_path, "w") as out:
        out.write("SLIMED_DYNAMICS_SEED_V1\n")
        out.write("# frame %d of %s (iteration %d), analysis/nerdss_lattice/make_seed.py\n"
                  % (k, os.path.abspath(run), iteration))
        out.write("# connectivity from %s\n" % os.path.basename(face_file))
        out.write("iteration %d\n" % iteration)
        out.write("box %s\n" % " ".join(scale))
        out.write("vertices %d\n" % n_vertices)
        for v in range(n_vertices):
            out.write(" ".join(coords[3 * v:3 * v + 3]) + "\n")
        out.write("faces %d\n" % len(faces))
        for face in faces:
            out.write(" ".join(face) + "\n")
        out.write("subunits %d %s\n" % (len(subunits), " ".join(counters)))
        for fields in subunits:
            out.write(" ".join(fields) + "\n")
        out.write("end\n")

    # The input: the old one, without the keys this sets.
    drop = {"seedStateFile", "seedFrom", "restartInputFile", "restartFrom"} | {key for key, _ in overrides}
    if args.checkpoint_steps is not None:
        drop |= {"checkpointOutputFile", "checkpointFile", "checkpointOutputInterval", "checkpointInterval"}
    with open(input_path) as handle:
        lines = handle.read().splitlines()
    kept = []
    for line in lines:
        key = line.split("#", 1)[0].split("=", 1)[0].strip()
        if "=" in line.split("#", 1)[0] and key in drop:
            continue
        if args.max_iterations is not None and key == "maxIterations" and "=" in line.split("#", 1)[0]:
            line = "maxIterations = %d" % args.max_iterations
        kept.append(line)
    time_step = float(params.get("timeStep", "nan"))
    kept.append("")
    kept.append("# Started from frame %d (iteration %d, %.6g us) of %s: a new trajectory from that"
                % (k, iteration, iteration * time_step, os.path.basename(os.path.abspath(run))))
    kept.append("# frame's configuration, not a continuation (docs/protein_assembly.md, \"Starting from a frame\").")
    kept.append("seedStateFile = seed.dat")
    for key, value in overrides:
        kept.append("%s = %s" % (key, value))
    if args.checkpoint_steps is not None:
        kept.append("checkpointOutputFile = run.ckpt")
        kept.append("checkpointOutputInterval = %d" % args.checkpoint_steps)
    with open(os.path.join(args.new_run, name + ".params"), "w") as out:
        out.write("\n".join(kept) + "\n")

    print("make_seed: frame %d of %d, iteration %d (%.6g us), %d vertices, %d faces from %s, box scale %s, %d subunits"
          % (k, len(mesh_lines), iteration, iteration * time_step, n_vertices, len(faces),
             os.path.basename(face_file), scale[0], len(subunits)))
    if assembly is not None:
        log = dict(zip(assembly[0], assembly[1][k]))
        print("make_seed: the run's own log at that frame: E_bond %s, E_lattice %s, max_bond_stretch %s"
              % (log.get("E_bond"), log.get("E_lattice"), log.get("max_bond_stretch")))
    print("make_seed: wrote %s and %s" % (seed_path, os.path.join(args.new_run, name + ".params")))


if __name__ == "__main__":
    main()
