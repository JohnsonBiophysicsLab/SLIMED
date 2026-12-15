#!/usr/bin/env python3
"""input.params for a cracked Gag-like cap on a 300 nm clamped sheet.

    python make_run.py <lattice dir (prepare_lattice.py output)> <run dir>
                       [--lface 15] [--dt 0.04] [--total-us 5000] [--frame-us 25]
                       [--K 1e4] [--seed-monomer 48] [--add-every 1]

The sheet, mesh terms and resolution rules are those of
analysis/implicit_assembly/make_runs.py (300 nm Mixed/Fixed sheet, two fixed
rings, kc 83.4, K_A 250 to the flat area, kT 4.17, in-plane dynamics with the
prescribed tether / altitude / crease terms, no flips, diffConst = 25 / lFace^2,
wall substeps ceil(dt / 0.0025 (lFace/5)^2)).  The lattice is the whole cracked
cap: bonded mode with the implicit lattice step, the reference topology read
from lattice_ref.json so the crack's broken bonds stay broken, one monomer
added per iteration from the apex until all are in (the membrane barely moves
in those few microseconds), gagK* = K on sigma (pN/nm) and the angles (pN nm).
"""

import argparse
import math
import os


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("lattice_dir")
    p.add_argument("run_dir")
    p.add_argument("--lface", type=float, default=15.0)
    p.add_argument("--dt", type=float, default=0.04)
    p.add_argument("--total-us", type=float, default=5000.0)
    p.add_argument("--frame-us", type=float, default=25.0)
    p.add_argument("--K", type=float, default=1.0e4)
    p.add_argument("--seed-monomer", type=int, default=48)
    p.add_argument("--add-every", type=int, default=1)
    p.add_argument("--seed", type=int, default=20261130)
    p.add_argument("--side", type=float, default=300.0)
    a = p.parse_args()

    lattice_dir = os.path.abspath(a.lattice_dir)
    csv = os.path.join(lattice_dir, "lattice.csv")
    ref = os.path.join(lattice_dir, "lattice_ref.json")
    n_monomers = sum(1 for line in open(csv) if line.strip()) - 1
    steps = int(round(a.total_us / a.dt))
    frame = max(1, int(round(a.frame_us / a.dt)))
    diff = 25.0 / a.lface ** 2
    substeps = max(1, int(math.ceil(a.dt / (0.0025 * (a.lface / 5.0) ** 2) - 1e-9)))
    lines = [
        f"# cracked cap on a {a.side:g} nm clamped sheet: analysis/cracked_lattice/make_run.py",
        f"# lFace {a.lface:g}, diffConst {diff:.6g} (D lFace^2 = 25), dt {a.dt:g} us, {a.total_us:g} us, "
        f"{substeps} wall substeps, frames every {a.frame_us:g} us",
        f"# bonded {n_monomers}-mer from {ref}, implicit step, gagK* = {a.K:g}, one monomer every {a.add_every} iterations",
        "boundaryType = Mixed",
        "boundaryTypeX = Fixed",
        "boundaryTypeY = Fixed",
        "fixedBoundaryRings = 2",
        "surfaceSolver = iterative",
        f"lFace = {a.lface:g}",
        "isFlat = true",
        f"sideX = {a.side:g}",
        f"sideY = {a.side:g}",
        "c0Insertion = 0.0",
        "c0Membrane = 0.0",
        "kcMembraneBending = 83.4",
        "usMembraneStretching = 250",
        "uvVolumeConstraint = 0.0",
        "isGlobalConstraint = true",
        "setRelaxAreaToDefault = true",
        "forceBackend = cpu",
        "KBT = 4.17",
        f"maxIterations = {steps}",
        f"timeStep = {a.dt:g}",
        f"diffConst = {diff:.10g}",
        "fdtConsistentSurfaceUpdate = true",
        "meshpointOutput = true",
        f"meshpointOutputInterval = {frame}",
        "localOutput = false",
        f"randomSeed = {a.seed}",
        "VERBOSE_MODE = false",
        "",
        f"scaffoldingFileName = {csv}",
        "scaffoldingBondLength = 9.0",
        "scaffoldingSpringConstant = 4.5",
        "isIdealizedProteinLatticeEnergyIncluded = true",
        f"idealizedProteinLatticeFileName = {ref}",
        "",
        "proteinAssemblyEnabled = true",
        "proteinAssemblyMode = bonded",
        f"proteinAssemblyFirstMonomer = {a.seed_monomer}",
        f"proteinAssemblyAddInterval = {a.add_every}",
        f"proteinAssemblyStartIteration = {a.add_every}",
        "proteinAssemblySelection = nearest",
        "proteinAssemblyAcceptance = always",
        "proteinAssemblyCenterX = 0.0",
        "proteinAssemblyCenterY = 0.0",
        "proteinAssemblyMobility = 0.1",
        "proteinAssemblyRotationalMobility = 0.01",
        "proteinAssemblyPropagateInterval = 1",
        "proteinAssemblyPropagateSubsteps = 1",
        "proteinAssemblyInterfaceDistance = 1.5",
        "proteinAssemblyLatticeForces = analytic",
        "proteinAssemblyLatticeIntegrator = implicit",
        "proteinAssemblyImplicitTolerance = 1e-4",
        "proteinAssemblyImplicitNewtonIterations = 1",
        f"gagKsigma = {a.K:g}",
        f"gagKtheta = {a.K:g}",
        f"gagKphi = {a.K:g}",
        f"gagKomega = {a.K:g}",
        "gagFiniteDifferenceStep = 1e-4",
        "",
        "inPlaneDynamicsEnabled = true",
        "edgeSpringEnabled = true",
        "edgeTetherShape = flat",
        "edgeTetherMinRatio = 0.7",
        "edgeTetherMaxRatio = 1.75",
        "edgeSpringConstant = 83.4",
        "triangleShapeEnabled = true",
        "triangleShapeMinAltitudeRatio = 0.4",
        "triangleShapeConstant = 83.4",
        "creaseWallEnabled = true",
        "creaseWallAngle = 60.0",
        "creaseWallConstant = 500.0",
        "edgeFlipEnabled = false",
        f"meshForceSubsteps = {substeps}",
        "meshForceSubstepNoise = split",
    ]
    os.makedirs(a.run_dir, exist_ok=True)
    with open(os.path.join(a.run_dir, "input.params"), "w") as handle:
        handle.write("\n".join(lines) + "\n")
    print(f"{a.run_dir}: {steps} steps, frame every {frame}, substeps {substeps}, {n_monomers} monomers")


if __name__ == "__main__":
    main()
