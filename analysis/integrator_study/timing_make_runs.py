#!/usr/bin/env python3
"""Timing runs at production scale for the lattice solve (docs/integrator_options.md section 9.6).

    ~/anaconda3/bin/python timing_make_runs.py <root> [--seen-as <root as the runs see it>]
        [--lattice ~/slimed_runs/gag_nerdss/lattice_run044]
        [--cap-sizes 250,500,1000] [--cap-add-steps 16]
        [--flat-sizes 250,500,1000,2000,3000,3761] [--flat-add-steps 2]
        [--after-steps 6000] [--frame-steps 1000]

Writes <root>/lattices/ and <root>/runs/<case>_N<N>_<variant>/input.params. The two cases are the
two production runs of analysis/nerdss_lattice (lFace 20, dt 0.06 us, bond on the limit surface
signed by the membrane normal, foot points re-found every 100 steps):

  c_K1000    300 nm clamped sheet, in-plane dynamics, no flips, gagK* = 1000
             (run044_K1000_normal_rebind100)
  f_Kth1e4   periodic 400 nm tile with the elastic box, edge flips at 0.05 per edge per us,
             gagKtheta = 1e4 and the other three 1000 (run044_p400_flip_Kth10000)

with a lattice of N subunits grown quickly and then held for --after-steps iterations: the step is
timed over the end of that hold, where nothing is added. The driver has no restart, so the state
of a production run at N subunits (one subunit per 1233 iterations, the membrane following) cannot
be loaded, and for a large lattice it cannot be reached quickly either: grown at one subunit per 4
iterations a 3000-subunit cap of the NERDSS sphere ends with bonds stretched by 17 to 29 nm and 60
to 70 % of the steps cut at the cap. Taking the membrane bond away does not help: the lattice has no
noise of its own, so without the membrane's it is at rest and its solve converges at once (1
iteration with the factor, 26 without, against 3 to 5 and about 50 in a run). So there are two sets:

  c_, f_     the first N subunits of the NERDSS lattice (timing_cap_lattice.py), one subunit per
             --cap-add-steps iterations, small lattices only: the membrane keeps up with those
             (at 1000 subunits: 5 % of the steps cut, largest bond stretch 1.9 nm)
  cp_, fp_   a flat lattice with the same bond network (timing_flat_lattice.py) under the flat
             sheet. It is at rest at any size, one bond length below the membrane, and is driven by
             the membrane's thermal motion through the same bond; every part of the step is paid at
             full size (the lattice solve at production stiffness and time step, the foot points on
             the limit surface, the membrane, the flips). What is missing is the curvature: the
             strain of a lattice that the membrane flattens, and the dome. The sizes the two sets
             share show what that is worth. The clamped sheet is 400 nm here (the 3761-subunit
             patch is 270 nm across, the free part of the 300 nm sheet 220 nm); cp300_ is the
             1000-subunit patch on the 300 nm sheet, for the cost of the larger sheet.

Each run is written twice, for the same binary:

  _old   proteinAssemblyImplicitPreconditioner = none, proteinAssemblyLatticeEnergy = mesh
         (the arithmetic of the binary of 3 December, which the production jobs run)
  _new   proteinAssemblyImplicitPreconditioner = factor, proteinAssemblyLatticeEnergy = kernel
         (the defaults)
"""

import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MAKE_RUN = os.path.join(HERE, "..", "nerdss_lattice", "make_run.py")
CASES = {
    "c_K1000": ["--K", "1000"],
    "f_Kth1e4": ["--K", "1000", "--Ktheta", "10000", "--periodic", "400", "--flips"],
}
VARIANTS = {
    "old": ["proteinAssemblyImplicitPreconditioner = none", "proteinAssemblyLatticeEnergy = mesh"],
    "new": ["proteinAssemblyImplicitPreconditioner = factor", "proteinAssemblyLatticeEnergy = kernel"],
}


def write_runs(root, seen, lattice, n, prefix_of, add_steps, after_steps, frame_steps, cases, side=None):
    info = os.path.join(root, "lattices", lattice, "lattice_info.json")
    for case in cases:
        for variant, keys in VARIANTS.items():
            name = f"{prefix_of(case)}_N{n}_{variant}"
            subprocess.run([sys.executable, MAKE_RUN, os.path.join(root, "runs"), os.path.join(seen, "lattices", lattice),
                            "--name", name, "--info", info, "--add-steps", str(add_steps), "--after-steps", str(after_steps),
                            "--frame-steps", str(frame_steps), "--rebind", "100"] + CASES[case], check=True)
            path = os.path.join(root, "runs", name, "input.params")
            lines = open(path).read().split("\n")
            for k, line in enumerate(lines):
                if line.startswith("# bonded") and "sphere radius 0.0" in line:
                    lines[k] = line.replace("(NERDSS, sphere radius 0.0 nm, 0.0 % covered)", "(flat patch, timing_flat_lattice.py)")
                if side is not None and line.split("=")[0].strip() in ("sideX", "sideY"):
                    lines[k] = f"{line.split('=')[0].strip()} = {side:g}"
                if side is not None and line.startswith("# 300 nm clamped sheet"):
                    lines[k] = line.replace("# 300 nm clamped sheet", f"# {side:g} nm clamped sheet")
            text = "\n".join(lines) + "\n\n# The lattice solve under test (timing_make_runs.py).\n" + "\n".join(keys) + "\n"
            with open(path, "w") as handle:
                handle.write(text)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root")
    ap.add_argument("--seen-as", default=None)
    ap.add_argument("--lattice", default=os.path.expanduser("~/slimed_runs/gag_nerdss/lattice_run044"))
    ap.add_argument("--cap-sizes", default="250,500,1000")
    ap.add_argument("--cap-add-steps", type=int, default=16)
    ap.add_argument("--flat-sizes", default="250,500,1000,2000,3000,3761")
    ap.add_argument("--flat-add-steps", type=int, default=2)
    ap.add_argument("--flat-clamped-side", type=float, default=400.0)
    ap.add_argument("--after-steps", type=int, default=6000)
    ap.add_argument("--frame-steps", type=int, default=1000)
    ap.add_argument("--cases", default=",".join(CASES))
    args = ap.parse_args()
    root = os.path.abspath(args.root)
    seen = args.seen_as or root
    cases = args.cases.split(",")
    common = (args.after_steps, args.frame_steps)
    for n in [int(s) for s in args.cap_sizes.split(",") if s]:
        subprocess.run([sys.executable, os.path.join(HERE, "timing_cap_lattice.py"), args.lattice,
                        os.path.join(root, "lattices", f"cap{n}"), str(n)], check=True)
        write_runs(root, seen, f"cap{n}", n, lambda case: case, args.cap_add_steps, *common, cases)
    for n in [int(s) for s in args.flat_sizes.split(",") if s]:
        subprocess.run([sys.executable, os.path.join(HERE, "timing_flat_lattice.py"),
                        os.path.join(root, "lattices", f"flat{n}"), str(n)], check=True)
        for case in cases:
            clamped = "--periodic" not in CASES[case]
            write_runs(root, seen, f"flat{n}", n, lambda c: c.replace("_", "p_", 1), args.flat_add_steps, *common, [case],
                       side=args.flat_clamped_side if clamped else None)
            if clamped and n == 1000:
                write_runs(root, seen, f"flat{n}", n, lambda c: c.replace("_", "p300_", 1), args.flat_add_steps, *common, [case])


if __name__ == "__main__":
    main()
