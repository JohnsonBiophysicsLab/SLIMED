#!/usr/bin/env python3
"""Parameter files of the lattice sweep (2026-12-01): three lattices x three stiffnesses on the
300 nm sheet at lFace 20, with the surface bond (the default since today).

    python make_runs.py <out dir> <lattice dir, as the run will see it (absolute)>
                        [--set sweep|smoke] [--only a,b] [--total-us 200000] [--frame-us 100]

Every run is the lFace 20 production run of the implicit-assembly campaign
(analysis/implicit_assembly/make_runs.py: 300 nm clamped sheet, kc 83.4, K_A 250 to the flat area,
in-plane dynamics with the prescribed mesh terms, no flips, dt 0.06 us, 2 wall substeps, bonded
lattice with the implicit step, one monomer per 37 us from the apex outward) with the lattice
changed and gagK* = K on all four terms:

  crack156   the cracked cap of ~/Downloads/mc_mesh_a30_b30_cracked_to_boundary.json (156 monomers
             on a 50 nm sphere, rim radius 30 nm, depth 10 nm, 413 bonds, 16 broken along the
             crack), bonds from the reference JSON so the crack stays open
             (analysis/cracked_lattice/prepare_lattice.py); complete at 5.8 ms
  gag392     data/csv/GagR50_392.csv (50 nm sphere, 2.6 nm spacing, 595 bonds, polar angle 50.5 deg,
             rim radius 38.6 nm, depth 18.2 nm); complete at 14.5 ms
  gag796     data/csv/GagR50_796.csv (1212 bonds, polar angle 71 deg, rim radius 47.3 nm, depth
             33.7 nm); complete at 29.5 ms

<lattice dir> holds GagR50_392.csv, GagR50_796.csv and cracked/{lattice.csv,lattice_ref.json}.

--set smoke: the same nine runs with one monomer every 5 steps and 3000 steps after the last, to
see that each lattice loads, completes and stays finite before a long job is spent on it.
"""

import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "implicit_assembly"))
import make_runs as campaign  # noqa: E402

LFACE = 20.0
DT = campaign.PRODUCTION[LFACE]["dt"]
ADD = campaign.PRODUCTION_ADD      # us between additions
STIFFNESSES = (100.0, 1000.0, 10000.0)
SEED = 20261201

# name: (monomers, csv, reference json or None, apex monomer the growth starts from,
#        proteinAssemblyInterfaceDistance). The interface distance must stay below half the shortest
# bond (the code refuses it otherwise): the GagR50_* lattices have 2.3 to 2.8 nm between monomers,
# where the default 1.5 nm crosses the interfaces and the lattice blows up within a few hundred
# steps. 0.9 nm is the same 0.36 of the mean spacing as 1.5 nm was of the 109-mer's 4.2 nm. The
# cracked cap carries its own interfaces in the reference JSON (1.5 of 4.75 nm).
LATTICES = {
    "crack156": (156, "cracked/lattice.csv", "cracked/lattice_ref.json", 48, 1.5),
    "gag392": (392, "GagR50_392.csv", None, 1, 0.9),
    "gag796": (796, "GagR50_796.csv", None, 1, 0.9),
}
# Cap on one implicit lattice step, nm (proteinAssemblyImplicitMaxStep). A monomer that closes a
# ring of these three-coordinated lattices is placed up to 0.6 nm off what its second neighbour
# expects; uncapped, the linearized solve at K = 1000 then moves a neighbour 0.9 nm in one step and
# both GagR50 lattices diverge near the 290th monomer. With the cap all nine smoke runs finish;
# it is reached on under 2 % of steps and 0.05 / 0.1 / 0.2 nm give the same lattice energy.
MAX_STEP = 0.1


def params(name, lattice, K, lattice_dir, total, frame, add):
    n, csv, ref, apex, interface = LATTICES[lattice]
    spec = dict(lface=LFACE, dt=DT, K=K, total=total, frame=frame, add=add,
                substeps=campaign.wall_substeps(LFACE, DT), seed=SEED, local=False)
    text = campaign.params(name, spec, os.path.join(lattice_dir, csv))
    lines = text.split("\n")
    header = [
        f"# {name}: lattice sweep, analysis/lattice_sweep/make_runs.py",
        f"# 300 nm clamped sheet, lFace {LFACE:g}, dt {DT:g} us, {total:g} us, {spec['substeps']} wall substeps, "
        f"frames every {frame:g} us",
        f"# bonded {n}-mer ({lattice}), implicit step, gagK* = {K:g}; one monomer every {add:g} us, "
        f"lattice complete at {n * add:g} us; bond on the limit surface",
    ]
    body = [line for line in lines if not line.startswith("#")]
    out = []
    for line in body:
        if line.startswith("proteinAssemblyFirstMonomer"):
            line = f"proteinAssemblyFirstMonomer = {apex}"
        if line.startswith("proteinAssemblyInterfaceDistance"):
            line = f"proteinAssemblyInterfaceDistance = {interface:g}"
        out.append(line)
        if line.startswith("proteinAssemblyImplicitNewtonIterations"):
            out.append(f"proteinAssemblyImplicitMaxStep = {MAX_STEP:g}")
        if line.startswith("scaffoldingSpringConstant"):
            out.append("scaffoldingBindingSite = surface")
            out.append("scaffoldingBindingResolution = 0")
            if ref:
                # Explicit bonds: a distance cutoff would re-close the crack.
                out.append("isIdealizedProteinLatticeEnergyIncluded = true")
                out.append(f"idealizedProteinLatticeFileName = {os.path.join(lattice_dir, ref)}")
    return "\n".join(header + out)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("out")
    parser.add_argument("lattice_dir")
    parser.add_argument("--set", default="sweep", choices=("sweep", "smoke"))
    parser.add_argument("--only", default=None)
    parser.add_argument("--total-us", type=float, default=200000.0)
    parser.add_argument("--frame-us", type=float, default=100.0)
    args = parser.parse_args()
    only = args.only.split(",") if args.only else None
    for lattice, (n, *_rest) in LATTICES.items():
        for K in STIFFNESSES:
            name = f"{lattice}_K{K:g}"
            if only and name not in only:
                continue
            if args.set == "smoke":
                add = 5 * DT
                total = (n * 5 + 3000) * DT
                frame = 250 * DT
            else:
                add, total, frame = ADD, args.total_us, args.frame_us
            text = params(name, lattice, K, args.lattice_dir, total, frame, add)
            os.makedirs(os.path.join(args.out, name), exist_ok=True)
            with open(os.path.join(args.out, name, "input.params"), "w") as handle:
                handle.write(text)
            print(f"{name}: {n} monomers, steps={int(round(total / DT))}, complete at {n * add:g} us")


if __name__ == "__main__":
    main()
