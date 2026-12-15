#!/usr/bin/env python3
"""Time-step ladder of the present scheme on the NERDSS lattice (docs/integrator_options.md).

    ~/anaconda3/bin/python make_ladder.py <out root> [--lattice DIR] [--set ladder|cap|fluid]

Writes <out root>/<name>/input.params for the production set-up of analysis/nerdss_lattice
(300 nm clamped sheet, lFace 20, bond on the limit surface, one-sided on the normal, bonded
lattice with the implicit step) with only the time step changed, and everything that is a
count of steps in the parameter file rescaled so that it stays the same *time*:

    one subunit every ADD_US, the foot points re-found every REBIND_US, a frame every FRAME_US,
    wall substeps of at most 0.04 us (the campaign's rule, 0.0025 (lFace/5)^2).

The lattice is grown fast (one subunit every 1.92 us against 74 us in production: 750 subunits in
the 1.44 ms of a run; additions go on to the end), so a run is a few minutes: it tests the scheme
under a strong drive, not the budding pathway. Each step is run at
T = 1 and as a T -> 0 descent (KBT and diffConst x 1e-6: every rate unchanged, no noise), where
runs at different steps follow the same deterministic trajectory and can be compared point by
point.

Sets:
  ladder  dt 0.03 .. 0.96 us, gagK* = 1000 and gagKtheta = 10^4, step cap 0.1 nm (production)
  cap     the same at K = 1000 with the cap scaled with the step (0.1 nm per 0.06 us)
  fluid   the periodic 400 nm tile with the elastic box and flips, gagKtheta = 10^4
"""

import argparse
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "nerdss_lattice"))
import make_run as nerdss  # noqa: E402

ADD_US = 1.92       # between additions
GROW = 500          # sets the run length with HOLD_US: 500 x 1.92 + 480 = 1440 us
HOLD_US = 480.0     # additions do not stop at GROW: 750 subunits by the end
REBIND_US = 5.76    # production: 100 steps of 0.06 us = 6 us
FRAME_US = 48.0
SUBSTEP_US = 0.04   # wall substep at lFace 20
T0_SCALE = 1.0e-6
DTS = [0.03, 0.06, 0.12, 0.24, 0.48, 0.96]


def one(name, lattice_dir, info, dt, K, k_theta, cold, cap, periodic=None, flips=False):
    add = max(1, int(round(ADD_US / dt)))
    total = GROW * add + int(round(HOLD_US / dt))
    frame = max(1, int(round(FRAME_US / dt)))
    total = (total // frame) * frame
    rebind = max(1, int(round(REBIND_US / dt)))
    text = nerdss.params(name, lattice_dir, info, K, add, total, frame, rebind, 1, "normal", info["seed"],
                         k_theta=k_theta, periodic=periodic, flips=flips)
    out = [f"# integrator study: dt {dt:g} us, cap {cap:g} nm, {'T -> 0' if cold else 'T = 1'}; the header below "
           f"is make_run.py's and quotes its own dt"]
    for line in text.split("\n"):
        key = line.split("=")[0].strip()
        if key == "timeStep":
            line = f"timeStep = {dt:g}"
        elif key == "meshForceSubsteps":
            line = f"meshForceSubsteps = {max(1, int(math.ceil(dt / SUBSTEP_US - 1e-9)))}"
        elif key == "proteinAssemblyImplicitMaxStep":
            line = f"proteinAssemblyImplicitMaxStep = {cap:g}"
        elif key == "KBT" and cold:
            line = f"KBT = {4.17 * T0_SCALE:.10g}"
        elif key == "diffConst" and cold:
            line = f"diffConst = {float(line.split('=')[1]) * T0_SCALE:.10g}"
        out.append(line)
    return "\n".join(out), total


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("--lattice", default=os.path.expanduser("~/slimed_runs/gag_nerdss/lattice_run044"))
    ap.add_argument("--set", default="ladder", choices=["ladder", "cap", "fluid"])
    args = ap.parse_args()
    with open(os.path.join(args.lattice, "lattice_info.json")) as handle:
        info = json.load(handle)
    runs = []
    for dt in DTS:
        for cold in (False, True):
            tag = "z" if cold else "t"
            if args.set == "ladder":
                runs.append((f"{tag}_K1000_dt{dt:g}", dt, 1000.0, None, cold, 0.1, None, False))
                runs.append((f"{tag}_Kth1e4_dt{dt:g}", dt, 1000.0, 10000.0, cold, 0.1, None, False))
            elif args.set == "cap" and dt > 0.06:
                runs.append((f"{tag}_K1000_dt{dt:g}_capv", dt, 1000.0, None, cold, 0.1 * dt / 0.06, None, False))
            elif args.set == "fluid" and not cold and dt >= 0.06:
                runs.append((f"f_Kth1e4_dt{dt:g}", dt, 1000.0, 10000.0, cold, 0.1, 400.0, True))
    for name, dt, K, k_theta, cold, cap, periodic, flips in runs:
        text, total = one(name, args.lattice, info, dt, K, k_theta, cold, cap, periodic, flips)
        os.makedirs(os.path.join(args.out, name), exist_ok=True)
        with open(os.path.join(args.out, name, "input.params"), "w") as handle:
            handle.write(text + "\n")
        print(f"{name}: {total} steps")


if __name__ == "__main__":
    main()
