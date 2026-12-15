#!/usr/bin/env python3
"""input.params of one assembly run on a lattice taken from NERDSS (nerdss_to_lattice.py).

    python make_run.py <out dir> <lattice dir, as the run will see it (absolute)> --name NAME
                       [--info lattice_info.json] [--K 1000] [--add-us 37] [--add-steps N]
                       [--total-us T | --after-us 5000] [--frame-us 200] [--rebind 0]
                       [--propagate 1] [--bond normal|z|plain] [--seed-monomer N]
                       [--Ktheta K] [--periodic TILE] [--box-tension 0] [--flips] [--flip-rate 0.05]
                       [--dt 0.06] [--max-step NM] [--checkpoint-steps N]

The run is the lFace 20 run of the lattice sweep (analysis/lattice_sweep/make_runs.py: 300 nm
clamped sheet, kc 83.4, in-plane dynamics with the prescribed mesh terms, no flips, dt 0.06 us,
2 wall substeps, bonded lattice with the implicit step capped at 0.1 nm, bond on the limit
surface) with three things changed for a lattice that closes on itself:

  scaffoldingBondSignedBy = normal   (--bond) the one-sided bond that tests the membrane's own normal.
                                     The lab-z rule (z) would fire on every subunit below the lattice's
                                     equator, whose membrane is below it; the plain bond (plain,
                                     scaffoldingBondSigned = false) has a minimum on either side of the
                                     membrane and the lattice passed through it at 110 ms (job 33385637)
  proteinAssemblyRebindInterval = 0  (--rebind) the foot points are re-found at every addition and
                                     held as material points in between, instead of at every step
  idealizedProteinLatticeFileName    the bonds are NERDSS's own (lattice_ref.json), not a distance
                                     cutoff

Options for the sheet (the defaults are the clamped, fixed-connectivity sheet above):

  --periodic TILE   periodic along x and y instead of clamped, with the elastic box as the area
                    reservoir (docs/elastic_box.md): a tile of TILE nm along x and the nearest even
                    number of rows along y (400 -> 400 x 415.7 nm), the tile's mean height pinned, the
                    box at --box-tension (pN/nm, default 0) with the code's default mobility
  --flips           edgeFlipEnabled = true, valences 4 to 8 (as the earlier assembly runs with flips,
                    analysis/protein_assembly_inplane_runs.py), at --flip-rate attempts per edge per us.
                    Those runs used 0.5 over 150 us; here the default is 0.05, because the flip sweep is
                    serial and at 0.5 it is 80 % of the step on the 400 nm tile (35 attempts a step at
                    1.25 ms each on an M5 core), which would stop a 36 h job near 1000 subunits. At 0.05
                    and the measured 25 % acceptance an edge still flips about once every 80 us, a
                    thousand times and more over the growth of the lattice
  --Ktheta K        gagKtheta alone; the other three lattice constants stay at --K

  --dt DT           timeStep in us (default 0.06). The wall substeps follow it (ceil(dt / 0.04 us)) and so
                    does the cap of the implicit lattice step (0.1 nm at 0.06 us, in proportion, at most
                    0.4; --max-step overrides). The intervals given in steps do not: for the same run at
                    another step give --add-steps, --frame-steps and --rebind for the same microseconds
                    (docs/integrator_options.md 4.2; at 0.12 us: 617, 3333 and 50 for 1233, 6667 and 100)

  --checkpoint-steps N
                    checkpointOutputFile = run.ckpt and checkpointOutputInterval = N: the run writes a
                    checkpoint every N steps, when it is stopped by SIGTERM (job.sh's `timeout -s TERM`)
                    and at its end, and job.sh continues it from there in the next job
                    (docs/protein_assembly.md, "Checkpoint and restart"). Omitted, neither key is
                    written and the run is as before. A checkpoint of the 400 nm tile with the 3761-mer
                    is 4.4 MB and written in well under a second; the interval only matters for a job
                    that dies without the signal, so an hour's worth of steps is plenty

<lattice dir> holds lattice.csv and lattice_ref.json. --info (default <local lattice dir>/
lattice_info.json, here the --local-lattice directory) gives the subunit count and the seed.
"""

import argparse
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "implicit_assembly"))
import make_runs as campaign  # noqa: E402

LFACE = 20.0
DT = campaign.PRODUCTION[LFACE]["dt"]
MAX_STEP = 0.1
BOND_LABEL = {"normal": "one-sided (membrane normal)", "z": "one-sided (lab z)", "plain": "plain (unsigned)"}
SEED = 20261202


def periodic_sheet(tile):
    """sideX, sideY of the generated sheet (the tile plus three image cells a side) and the tile itself."""
    n_x = round(tile / LFACE)
    d_y = math.sqrt(3.0) / 2.0 * LFACE
    rows = 2 * round(tile / d_y / 2)  # the tile's row count must be even
    return (n_x + 6) * LFACE, (rows + 6) * d_y, n_x * LFACE, rows * d_y


def params(name, lattice_dir, info, K, add_steps, total_steps, frame_steps, rebind, propagate, bond, seed_monomer,
           k_theta=None, periodic=None, box_tension=0.0, flips=False, flip_rate=0.05, dt=DT, max_step=MAX_STEP,
           solver=None, checkpoint_steps=None):
    n = info["subunits"]
    DT = dt  # the rest of this function reads the run's own step
    spec = dict(lface=LFACE, dt=DT, K=K, total=total_steps * DT, frame=frame_steps * DT, add=add_steps * DT,
                substeps=campaign.wall_substeps(LFACE, DT), seed=SEED, local=False)
    text = campaign.params(name, spec, os.path.join(lattice_dir, "lattice.csv"))
    if periodic:
        side_x, side_y, tile_x, tile_y = periodic_sheet(periodic)
        sheet = (f"periodic tile {tile_x:g} x {tile_y:.1f} nm with the elastic box at {box_tension:g} pN/nm "
                 f"(generated sheet {side_x:g} x {side_y:.1f} nm), mean height pinned")
    else:
        sheet = "300 nm clamped sheet"
    stiffness = f"gagK* = {K:g}" if k_theta is None else f"gagKtheta = {k_theta:g}, the other gagK* = {K:g}"
    header = [
        f"# {name}: NERDSS lattice run, analysis/nerdss_lattice/make_run.py",
        f"# {sheet}, lFace {LFACE:g}, dt {DT:g} us, {total_steps * DT:g} us, {spec['substeps']} wall substeps, "
        f"frames every {frame_steps * DT:g} us, edge flips {f'on ({flip_rate:g} per edge per us, valences 4-8)' if flips else 'off'}",
        f"# bonded {n}-mer (NERDSS, sphere radius {info['sphere_radius']:.1f} nm, {100 * info['coverage']:.1f} % covered), "
        f"implicit step, {stiffness}; one monomer every {add_steps * DT:g} us, lattice complete at {n * add_steps * DT:g} us",
        f"# {BOND_LABEL[bond]} bond on the limit surface, re-bound every "
        f"{'addition' if rebind == 0 else str(rebind) + ' steps'}; lattice step every {propagate} iteration(s), "
        f"capped at {max_step:g} nm",
    ]
    out = []
    for line in text.split("\n"):
        if line.startswith("#"):
            continue
        key = line.split("=")[0].strip()
        if periodic and key in ("boundaryTypeX", "boundaryTypeY"):
            line = f"{key} = Periodic"
        elif periodic and key == "fixedBoundaryRings":
            line = "meanHeightPinned = true"
        elif periodic and key == "sideX":
            line = f"sideX = {side_x:g}"
        elif periodic and key == "sideY":
            line = f"sideY = {side_y:.6f}"
        elif k_theta is not None and key == "gagKtheta":
            line = f"gagKtheta = {k_theta:g}"
        elif flips and key == "edgeFlipEnabled":
            line = "edgeFlipEnabled = true"
        if key == "proteinAssemblyFirstMonomer":
            line = f"proteinAssemblyFirstMonomer = {seed_monomer}"
        elif key == "proteinAssemblyInterfaceDistance":
            line = f"proteinAssemblyInterfaceDistance = {info['interface_distance']:g}"
        elif key == "proteinAssemblyPropagateInterval":
            line = f"proteinAssemblyPropagateInterval = {propagate}"
        elif key in ("maxIterations",):
            line = f"maxIterations = {total_steps}"
        elif key == "meshpointOutputInterval":
            line = f"meshpointOutputInterval = {frame_steps}"
        elif key in ("proteinAssemblyAddInterval", "proteinAssemblyStartIteration"):
            line = f"{key} = {add_steps}"
        out.append(line)
        if key == "proteinAssemblyImplicitNewtonIterations":
            out.append(f"proteinAssemblyImplicitMaxStep = {max_step:g}")
            if solver:
                out.append(f"proteinAssemblyImplicitPreconditioner = {'factor' if solver == 'new' else 'none'}")
                out.append(f"proteinAssemblyLatticeEnergy = {'kernel' if solver == 'new' else 'mesh'}")
        if key == "proteinAssemblyPropagateSubsteps":
            out.append(f"proteinAssemblyRebindInterval = {rebind}")
        if key == "scaffoldingSpringConstant":
            out.append("scaffoldingBindingSite = surface")
            out.append("scaffoldingBindingResolution = 0")
            out.append(f"scaffoldingBondSigned = {'false' if bond == 'plain' else 'true'}")
            if bond != "plain":
                out.append(f"scaffoldingBondSignedBy = {bond}")
            out.append("isIdealizedProteinLatticeEnergyIncluded = true")
            out.append(f"idealizedProteinLatticeFileName = {os.path.join(lattice_dir, 'lattice_ref.json')}")
        if flips and key == "edgeFlipEnabled":
            out += [f"edgeFlipAttemptRate = {flip_rate:g}", "edgeFlipInterval = 1", "edgeFlipMinValence = 4",
                    "edgeFlipMaxValence = 8"]
    if periodic:
        out += ["", "# The area reservoir: the periodic box relaxes to the target frame tension.",
                "elasticBoxEnabled = true", f"elasticBoxTension = {box_tension:g}", "elasticBoxThermal = true",
                "elasticBoxCoupling = isotropic", "elasticBoxVertexGasTerm = true"]
    if checkpoint_steps:
        out += ["", "# Checkpoint: every this many steps, on SIGTERM and at the end; job.sh restarts from it.",
                "checkpointOutputFile = run.ckpt", f"checkpointOutputInterval = {checkpoint_steps}"]
    return "\n".join(header + out)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("out")
    ap.add_argument("lattice_dir")
    ap.add_argument("--name", required=True)
    ap.add_argument("--info", required=True, help="lattice_info.json written by nerdss_to_lattice.py")
    ap.add_argument("--K", type=float, default=1000.0)
    ap.add_argument("--add-us", type=float, default=37.0)
    ap.add_argument("--add-steps", type=int, default=None, help="iterations between additions (overrides --add-us)")
    ap.add_argument("--total-us", type=float, default=None)
    ap.add_argument("--after-us", type=float, default=5000.0, help="time after the last monomer, if --total-us is not given")
    ap.add_argument("--after-steps", type=int, default=None)
    ap.add_argument("--frame-us", type=float, default=200.0)
    ap.add_argument("--frame-steps", type=int, default=None)
    ap.add_argument("--rebind", type=int, default=0)
    ap.add_argument("--propagate", type=int, default=1)
    ap.add_argument("--bond", choices=["normal", "z", "plain"], default="normal")
    ap.add_argument("--seed-monomer", type=int, default=None)
    ap.add_argument("--Ktheta", type=float, default=None, help="gagKtheta alone (default: --K)")
    ap.add_argument("--periodic", type=float, default=None, metavar="TILE",
                    help="periodic tile of this size (nm) with the elastic box, instead of the clamped sheet")
    ap.add_argument("--box-tension", type=float, default=0.0, help="elasticBoxTension, pN/nm")
    ap.add_argument("--flips", action="store_true", help="edge flips on")
    ap.add_argument("--flip-rate", type=float, default=0.05, help="edgeFlipAttemptRate, per edge per us")
    ap.add_argument("--dt", type=float, default=DT, help=f"timeStep, us (default {DT:g})")
    ap.add_argument("--solver", choices=["new", "old"], default=None,
                    help="write the lattice-solve keys of the 2026-12-04 binary: new = factor preconditioner and "
                         "kernel lattice energy (its defaults), old = none and mesh (the arithmetic of the earlier "
                         "binary); omitted, no key is written and an earlier binary still reads the file")
    ap.add_argument("--max-step", type=float, default=None,
                    help="proteinAssemblyImplicitMaxStep, nm (default 0.1 at 0.06 us, in proportion to --dt, at most 0.4)")
    ap.add_argument("--checkpoint-steps", type=int, default=None,
                    help="write run.ckpt every this many steps, on SIGTERM and at the end (default: no checkpoint)")
    args = ap.parse_args()
    if args.checkpoint_steps is not None and args.checkpoint_steps <= 0:
        ap.error("--checkpoint-steps must be positive (leave it out for a run without checkpoints)")
    dt = args.dt
    max_step = args.max_step if args.max_step is not None else min(0.4, MAX_STEP * dt / DT)
    with open(args.info) as handle:
        info = json.load(handle)
    n = info["subunits"]
    add = args.add_steps if args.add_steps else max(1, int(round(args.add_us / dt)))
    if args.total_us is not None:
        total = int(round(args.total_us / dt))
    else:
        after = args.after_steps if args.after_steps is not None else int(round(args.after_us / dt))
        total = n * add + after
    frame = args.frame_steps if args.frame_steps else max(1, int(round(args.frame_us / dt)))
    total = (total // frame) * frame if total >= frame else total
    seed = info["seed"] if args.seed_monomer is None else args.seed_monomer
    text = params(args.name, args.lattice_dir, info, args.K, add, total, frame, args.rebind, args.propagate,
                  args.bond, seed, k_theta=args.Ktheta, periodic=args.periodic, box_tension=args.box_tension,
                  flips=args.flips, flip_rate=args.flip_rate, dt=dt, max_step=max_step, solver=args.solver,
                  checkpoint_steps=args.checkpoint_steps)
    os.makedirs(os.path.join(args.out, args.name), exist_ok=True)
    with open(os.path.join(args.out, args.name, "input.params"), "w") as handle:
        handle.write(text)
    print(f"{args.name}: {n} monomers, K {args.K:g}, add every {add} steps ({add * dt:g} us), complete at "
          f"{n * add * dt / 1000:g} ms, {total} steps ({total * dt / 1000:g} ms), frames every {frame} steps")


if __name__ == "__main__":
    main()
