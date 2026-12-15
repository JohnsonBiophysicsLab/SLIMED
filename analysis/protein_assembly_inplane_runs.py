#!/usr/bin/env python3
"""Write the in-plane variants of the protein-assembly runs (docs/protein_assembly.md).

    python analysis/protein_assembly_inplane_runs.py [--source ~/slimed_runs/protein_assembly]
        [--root ~/slimed_runs/protein_assembly_inplane] [--cases r25_rigid r25_bonded ...]

The first assembly runs moved the membrane along z only (the default,
inPlaneDynamicsEnabled = false), so the membrane-monomer bond, which is a
harmonic bond on the full 3D distance to the nearest control point, could only
act through its z component.  For every case in --source this writes three run
directories under --root whose input.params differ from the case's own only by
the block below:

  <case>_z      the case's own parameters (height-only membrane), rerun with
                the same binary as the other two so the three are comparable;
  <case>_fixed  inPlaneDynamicsEnabled = true with the mesh-quality terms an
                in-plane run needs (flat edge tether 0.7-1.75 lFace, altitude
                floor 0.4 lFace, crease wall at 60 deg: the fluid_e / bead_push
                set), connectivity fixed (edgeFlipEnabled = false);
  <case>_flip   the same with edgeFlipEnabled = true (0.5 attempts per edge
                per us, valences 4-8): a fluid membrane.

and a jobs.txt (cheapest first) plus run_one.sh that runs a directory with
<root>/bin/membrane_dynamics, or <root>/bin/slimed_asm_inplane when that copy
exists (copy the binary there first; the program reads ./input.params and
writes into the directory it is started from).

    cd <root> && xargs -P 6 -L 1 ./run_one.sh < jobs.txt

--set KEY=VALUE overrides a key in every variant (e.g. a scaffoldingFileName that
points at another machine); --inplane-set KEY=VALUE only in the in-plane ones.
The 300 nm cases keep their timeStep = 0.01 us that way: at lFace 4.2,
D = 1.415 the walls need timeStep / n <= ~0.00125 us, so

    ... --cases L300_109_rigid L300_109_bonded --jobs jobs_L300.txt \
        --set scaffoldingFileName=<repo>/data/sample_csv/GagR50S_109.csv \
        --inplane-set meshForceSubsteps=8

run_one.sh is left alone when it already has the right content: a shell that is
executing it re-reads a rewritten script and runs its job a second time.
"""

import argparse
import os
import stat
import sys

IN_PLANE = """
# In-plane motion and the mesh-quality terms it needs (the fluid_e / bead_push set).
inPlaneDynamicsEnabled = true
edgeSpringEnabled = true
edgeTetherShape = flat
edgeTetherMinRatio = 0.7
edgeTetherMaxRatio = 1.75
edgeSpringConstant = 83.4
triangleShapeEnabled = true
triangleShapeMinAltitudeRatio = 0.4
triangleShapeConstant = 83.4
creaseWallEnabled = true
creaseWallAngle = 60.0
creaseWallConstant = 500.0
edgeFlipEnabled = {flip}
edgeFlipAttemptRate = 0.5
edgeFlipInterval = 1
edgeFlipMinValence = 4
edgeFlipMaxValence = 8
"""

VARIANTS = {"z": None, "fixed": "false", "flip": "true"}
DEFAULT_CASES = ["r25_rigid", "r25_bonded", "r45_rigid", "r45_bonded",
                 "r109_rigid", "r109_bonded", "r109_bonded_stiff"]

RUN_ONE = """#!/bin/zsh
# usage: run_one.sh <run directory name>; one thread, the binary frozen in bin/.
root=${0:A:h}
cd $root/$1 || exit 1
start=$(date +%s)
# A copy of the binary under another name, when there is one: a name-based kill of
# "membrane_dynamics" from another session then leaves these runs alone.
binary=$root/bin/membrane_dynamics
[ -x $root/bin/slimed_asm_inplane ] && binary=$root/bin/slimed_asm_inplane
OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} $binary > run.log 2>&1
echo "$1 exit $? after $(( $(date +%s) - start )) s" >> $root/batch.log
"""


def override(text, pairs):
    """`text` with every KEY=VALUE of `pairs` set: the key's line replaced, or appended."""
    lines = text.rstrip("\n").split("\n")
    for pair in pairs:
        key, value = pair.split("=", 1)
        key, value = key.strip(), value.strip()
        hits = [i for i, line in enumerate(lines)
                if line.split("#", 1)[0].split("=", 1)[0].strip() == key and "=" in line.split("#", 1)[0]]
        if hits:
            for i in hits:
                lines[i] = f"{key} = {value}"
        else:
            lines.append(f"{key} = {value}")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--source", default=os.path.expanduser("~/slimed_runs/protein_assembly"))
    parser.add_argument("--root", default=os.path.expanduser("~/slimed_runs/protein_assembly_inplane"))
    parser.add_argument("--cases", nargs="*", default=DEFAULT_CASES)
    parser.add_argument("--variants", nargs="*", default=list(VARIANTS))
    parser.add_argument("--set", nargs="*", default=[], metavar="KEY=VALUE", dest="overrides",
                        help="override a key in every variant")
    parser.add_argument("--inplane-set", nargs="*", default=[], metavar="KEY=VALUE",
                        help="override a key in the in-plane variants only")
    parser.add_argument("--jobs", default="jobs.txt", help="name of the job list written under --root")
    args = parser.parse_args()

    os.makedirs(args.root, exist_ok=True)
    jobs = []
    for case in args.cases:
        with open(os.path.join(args.source, case, "input.params")) as handle:
            base = handle.read().rstrip("\n") + "\n"
        for variant in args.variants:
            name = f"{case}_{variant}"
            directory = os.path.join(args.root, name)
            os.makedirs(directory, exist_ok=True)
            flip = VARIANTS[variant]
            text = base if flip is None else base + IN_PLANE.format(flip=flip)
            text = override(text, args.overrides + ([] if flip is None else args.inplane_set))
            with open(os.path.join(directory, "input.params"), "w") as handle:
                handle.write(text)
            jobs.append(name)
    # Cheapest first: z, then fixed, then flip, each in the order of the cases.
    order = {variant: i for i, variant in enumerate(args.variants)}
    jobs.sort(key=lambda name: order[name.rsplit("_", 1)[1]])
    with open(os.path.join(args.root, args.jobs), "w") as handle:
        handle.write("\n".join(jobs) + "\n")
    script = os.path.join(args.root, "run_one.sh")
    current = open(script).read() if os.path.exists(script) else None
    if current != RUN_ONE:
        with open(script, "w") as handle:
            handle.write(RUN_ONE)
        os.chmod(script, os.stat(script).st_mode | stat.S_IXUSR)
    print(f"wrote {len(jobs)} run directories, {args.jobs} and run_one.sh under {args.root}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
