#!/usr/bin/env python3
"""Write the parameters of a protein-assembly run from the resolution rules.

    python analysis/protein_assembly_plan.py <lattice csv> <output params>
        [--side 300] [--mode rigid|bonded] [--stiff] [--total-time 150]
        [--add-time 0.3] [--seed-monomer apex] [--mobility 0.1]

The choices, from docs/resolution_limits.md and docs/mesh_force_substeps.md
(section 2 of docs/protein_assembly.md says why):

  lFace      the lattice's nearest-neighbour spacing, clamped to [3, 5] nm, so
             that each monomer pulls on its own control point; well inside the
             mesh bound lFace <= lambda/3 for a bud tens of nanometres across.
  diffConst  1 nm^2/us at lFace 5, scaled by (5 / lFace)^2: D * lFace^2 fixed
             keeps the membrane's clock (Gamma(q) = D kc q^4 a / kT) the same
             on every mesh.
  timeStep   the accuracy bound of the explicit bending step on a solid,
             height-only sheet, Gamma dt / 2 = 5 % over q lFace <= 2:
             0.01 us at D lFace^2 = 25, independent of lFace once D is scaled.
             (A fluid or in-plane run is stability-bound at 0.0025 (lFace/5)
             instead; pass --in-plane.)
  substeps   the membrane's mesh-force substeps do not apply to a solid sheet
             (they need the edge spring); the proteins' relaxation substeps are
             derived by the code from the lattice stiffness and the step, and
             their count is estimated here for the cost.
  intervals  one addition per --add-time us, frames every 1 us.
  tension    with --tension <pN/nm>, the global lipid reservoir holds the
             sheet at that tension (lipidFlowMode = global), so the dome's
             lift decays over sqrt(kc / sigma) rather than the clamp distance.

Prints the derived numbers and a cost estimate per step from the face count.
"""

import argparse
import math
import os
import sys

import numpy as np


def load_points(path):
    rows = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line or line[0] in "#x":
                continue
            rows.append([float(v) for v in line.split(",")[:3]])
    return np.array(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("lattice")
    parser.add_argument("output")
    parser.add_argument("--side", type=float, default=300.0, help="sheet side, nm")
    parser.add_argument("--mode", default="rigid", choices=["rigid", "bonded"])
    parser.add_argument("--stiff", action="store_true", help="bonded: gagKtheta = gagKomega = 1e4, gagKsigma = 1e3")
    parser.add_argument("--total-time", type=float, default=150.0, help="us")
    parser.add_argument("--add-time", type=float, default=0.3, help="us between additions")
    parser.add_argument("--mobility", type=float, default=0.1)
    parser.add_argument("--rotational-mobility", type=float, default=0.01)
    parser.add_argument("--in-plane", action="store_true", help="inPlaneDynamicsEnabled: stability-bound dt")
    parser.add_argument("--seed-monomer", default="apex", help="'apex', 'random' or an index")
    parser.add_argument("--random-seed", type=int, default=20261103)
    parser.add_argument("--lface", type=float, default=None, help="override the mesh size, nm")
    parser.add_argument("--dt", type=float, default=None, help="override the time step, us")
    parser.add_argument("--frame-time", type=float, default=1.0, help="us between trajectory frames")
    parser.add_argument("--keep-diffconst", action="store_true",
                        help="keep diffConst = 1 nm^2/us (the physical clock) instead of scaling it by (5/lFace)^2")
    parser.add_argument("--tension", type=float, default=None,
                        help="pN/nm: hold the membrane at this tension through the global lipid "
                             "reservoir (lipidFlowMode = global) instead of the fixed relaxed area")
    parser.add_argument("--reservoir-rate", type=float, default=20.0, help="1/us, with --tension")
    parser.add_argument("--integrator", default="euler", choices=["euler", "implicit"],
                        help="bonded: explicit Euler in the substeps the stiffness needs, or one "
                             "linearly implicit step per time step, stable at any mobility")
    parser.add_argument("--implicit-tolerance", type=float, default=1.0e-4,
                        help="relative residual of the implicit step's conjugate-gradient solve")
    parser.add_argument("--lattice-forces", default="analytic", choices=["analytic", "finite-difference"],
                        help="bonded: closed-form lattice forces, or the central differences they replaced")
    args = parser.parse_args()

    points = load_points(args.lattice)
    n = len(points)
    d = np.linalg.norm(points[:, None, :] - points[None, :, :], axis=2)
    np.fill_diagonal(d, np.inf)
    spacing = float(np.median(d.min(axis=1)))
    lface = args.lface if args.lface else min(5.0, max(3.0, spacing))
    diff_const = 1.0 if args.keep_diffconst else (5.0 / lface) ** 2
    if args.dt:
        dt = args.dt
    elif args.in_plane:
        dt = 0.5 * 0.0025 * (lface / 5.0)
    else:
        # Gamma dt / 2 = 5 % at D lFace^2 = 25; scales with 1 / (D lFace^2).
        dt = 0.01 * 25.0 / (diff_const * lface * lface)
    add_interval = max(1, int(round(args.add_time / dt)))
    frame_interval = max(1, int(round(args.frame_time / dt)))
    max_iterations = int(round(args.total_time / dt))
    seed = {"apex": int(np.argmax(points[:, 2])), "random": -1}.get(args.seed_monomer)
    if seed is None:
        seed = int(args.seed_monomer)

    if args.stiff:
        k_sigma, k_theta, k_omega = 1000.0, 10000.0, 10000.0
    else:
        k_sigma, k_theta, k_omega = 100.0, 100.0, 100.0
    # ProteinAssembly::relaxation_substeps(), for the cost estimate.
    cutoff = 1.5 * float(d.min())
    degree = int((d <= cutoff).sum(axis=1).max())
    d_if = 1.5
    k_t = degree * (k_sigma + 2.0 * k_theta / d_if**2)
    k_r = degree * (2.0 * k_theta + k_omega + k_sigma * d_if**2)
    substeps = 1 if args.mode == "rigid" or args.integrator == "implicit" else max(1, math.ceil(2.0 * max(args.mobility * k_t * dt,
                                                                         args.rotational_mobility * k_r * dt)))
    n_face_x = round(args.side / lface)
    n_face_y = round(args.side / (lface * math.sqrt(3) / 2))
    faces = 2 * n_face_x * n_face_y

    lines = [
        f"# Protein assembly on a {args.side:.0f} nm clamped sheet, {args.mode} mode"
        + (" (stiff lattice)" if args.stiff else "") + ".",
        f"# Written by analysis/protein_assembly_plan.py: lFace {lface:g} nm from the lattice spacing",
        f"# {spacing:.2f} nm, diffConst {diff_const:g} so D lFace^2 = 25, timeStep {dt:g} us from the",
        f"# bending step's 5 % accuracy bound, {add_interval} iterations per addition ({args.add_time:g} us),",
        f"# frames every {frame_interval} iterations (1 us), {max_iterations} iterations ({args.total_time:g} us).",
        "boundaryType = Mixed",
        "boundaryTypeX = Fixed",
        "boundaryTypeY = Fixed",
        "fixedBoundaryRings = 2",
        "surfaceSolver = iterative",
        f"lFace = {lface:g}",
        "isFlat = true",
        f"sideX = {args.side:g}",
        f"sideY = {args.side:g}",
        "c0Insertion = 0.0",
        "c0Membrane = 0.0",
        "kcMembraneBending = 83.4",
        "usMembraneStretching = 250.0",
        "uvVolumeConstraint = 0.0",
        "isGlobalConstraint = true",
        "setRelaxAreaToDefault = true",
        "forceBackend = cpu",
        "KBT = 4.17",
        f"maxIterations = {max_iterations}",
        f"timeStep = {dt:g}",
        f"diffConst = {diff_const:g}",
        f"inPlaneDynamicsEnabled = {'true' if args.in_plane else 'false'}",
        "meshpointOutput = true",
        f"meshpointOutputInterval = {frame_interval}",
        f"randomSeed = {args.random_seed}",
        "VERBOSE_MODE = false",
        "",
        f"scaffoldingFileName = {os.path.abspath(args.lattice)}",
        "scaffoldingBondLength = 9.0",
        "scaffoldingSpringConstant = 4.5",
        "",
        "proteinAssemblyEnabled = true",
        f"proteinAssemblyMode = {args.mode}",
        f"proteinAssemblyFirstMonomer = {seed}",
        f"proteinAssemblyAddInterval = {add_interval}",
        f"proteinAssemblyStartIteration = {add_interval}",
        "proteinAssemblySelection = nearest",
        "proteinAssemblyAcceptance = always",
        "proteinAssemblyCenterX = 0.0",
        "proteinAssemblyCenterY = 0.0",
        f"proteinAssemblyMobility = {args.mobility:g}",
        f"proteinAssemblyRotationalMobility = {args.rotational_mobility:g}",
        "proteinAssemblyPropagateInterval = 1",
        "proteinAssemblyPropagateSubsteps = 1",
        f"proteinAssemblyLatticeForces = {args.lattice_forces}",
        f"proteinAssemblyLatticeIntegrator = {args.integrator}",
        f"proteinAssemblyImplicitTolerance = {args.implicit_tolerance:g}",
        "proteinAssemblyInterfaceDistance = 1.5",
        "proteinAssemblyRebindInterval = 1       # each monomer bonds to its nearest vertex, every step",
        "scaffoldingBondSigned = false           # plain harmonic bond: no runaway if the membrane crosses",
        f"gagKsigma = {k_sigma:g}",
        f"gagKtheta = {k_theta:g}",
        f"gagKphi = {k_theta:g}",
        f"gagKomega = {k_omega:g}",
        "gagFiniteDifferenceStep = 1e-4",
        "",
    ]
    if args.tension is not None:
        # The tension-controlled form of the area constraint: one relaxed
        # area for the sheet, driven toward the reservoir tension, so that
        # the dome's lift decays over sqrt(kc / sigma) instead of over the
        # clamp distance (docs/lipid_flow_plan.md section 7).
        lines[1:1] = [f"# Membrane tension {args.tension:g} pN/nm through the global lipid reservoir: decay length "
                      f"sqrt(kc / sigma) = {math.sqrt(83.4 / args.tension):.0f} nm."]
        lines += [
            "lipidFlowMode = global",
            "lipidReservoirRegion = bulk",
            f"lipidReservoirTension = {args.tension:g}",
            f"lipidReservoirRate = {args.reservoir_rate:g}",
            "lipidFlowThermal = true",
            "lipidFlowLinearStretching = true",
            "",
        ]
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    with open(args.output, "w") as handle:
        handle.write("\n".join(lines))
    print(f"{n} monomers, spacing {spacing:.2f} nm, max degree {degree}")
    print(f"lFace {lface:g} nm, diffConst {diff_const:g} nm^2/us, timeStep {dt:g} us, "
          f"{max_iterations} iterations = {args.total_time:g} us, add every {add_interval} iterations, "
          f"complete at {n * args.add_time:.1f} us")
    print(f"sheet {n_face_x} x {n_face_y} cells, about {faces} faces; "
          f"protein relaxation substeps the code will take: {substeps}")
    print(f"wrote {args.output}")


if __name__ == "__main__":
    sys.exit(main())
