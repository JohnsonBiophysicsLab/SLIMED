#!/usr/bin/env python3
"""Parameter files for the implicit-integrator assembly campaign (2026-11-18).

    python make_runs.py <runs root as the run sees it> <lattice csv as the run sees it>
                        [--out <where to write>] [--set tests|production|checks] [--only a,b]

The question: with the bonded lattice advanced by the linearly implicit step
(proteinAssemblyLatticeIntegrator = implicit, docs/protein_assembly.md section 9),
the lattice stiffness no longer sets the time step. What do mesh size and time
step then cost in accuracy and buy in throughput, and how does the bud depend
on the lattice stiffness?

Every run: 300 nm clamped sheet (Mixed / Fixed, two fixed rings, z = 10), kc 83.4,
K_A 250 referenced to the flat area (the prescribed setting; it holds ~1.7 pN/nm
of frame tension at T = 1), kT 4.17, global area constraint, in-plane dynamics
with the prescribed mesh terms and no edge flips, the 109-mer Gag cap
(GagR50S_109.csv) grown by `nearest` selection from the apex monomer 54, bond
9.0 nm / 4.5 pN/nm, bonded mode, mobility 0.1 nm/(pN us), rotational 0.01,
implicit step at tolerance 1e-4 with one Newton iteration.

Resolution rules (docs/resolution_limits.md, docs/mesh_force_substeps.md):
  diffConst = 25 / lFace^2 so D lFace^2 (the membrane clock) is that of lFace 5 at D = 1;
  meshForceSubsteps = ceil(dt / delta_W), delta_W = 0.0025 (lFace / 5)^2 us: the wall
  relaxation rate is mobility x k_wall, and the mobility scales as D.

Sets:
  tests0       the same ladder as a T -> 0 steepest descent (KBT and diffConst x 1e-6, mobility
               unchanged): the discretisation error without thermal noise ("z_" runs)
  tests        the dt ladder per lFace at K = 1000: 50 us of physical time each, one
               monomer every 0.05 us (lattice complete at 5.5 us), frames every 1 us. A
               step is "accurate" when its bud height and E_bend agree within ~5 % with
               the run at dt / 4 (same seed; the thermal roughness bounds what 5 % means).
  checks       the chosen production dt at K = 100 and 10000 (stability at the other
               stiffnesses), 50 us each.
  production   3 lFace x 3 K, the dt chosen from the tests, one seed; frames every 10 us,
               per-face energies beside every frame (localOutput) so E_bend survives a job
               killed at its limit (EnergyForce.csv is written only at the end).
  production_long  lFace 10 and 20 x 3 K plus a second seed at K = 1000, 40 ms each (the 10 ms
               runs were unconverged), frames every 20 us; lFace 5 dropped (no cluster access).
"""

import argparse
import math
import os

SIDE = 300.0
SEED = 20261118
LATTICE_T_FAST = 0.05   # us between additions in the short tests


def diff_const(lface):
    return 25.0 / lface ** 2


def wall_substeps(lface, dt):
    delta = 0.0025 * (lface / 5.0) ** 2
    return max(1, int(math.ceil(dt / delta - 1e-9)))


# ---- the dt ladder (tests) -------------------------------------------------------------
LADDER = {
    5.0: [0.0025, 0.005, 0.01, 0.02, 0.04, 0.08],
    10.0: [0.005, 0.01, 0.02, 0.04, 0.08, 0.16, 0.32],
    20.0: [0.01, 0.02, 0.04, 0.08, 0.16, 0.32, 0.64],
}
TEST_TIME = 50.0  # us


def _name(prefix, lface, dt, K, extra=""):
    return f"{prefix}_L{lface:g}_dt{dt:g}_K{K:g}{extra}"


T0_SCALE = 1.0e-6   # the T -> 0 trick: KBT and diffConst both scaled, mobility (every rate) unchanged


def tests(cold=False):
    """The ladder at T = 1 ("t_" runs) or, with cold, as a steepest descent on the same energy
    ("z_" runs: KBT and diffConst x 1e-6, so bud height, E_bend and E_bond carry no thermal noise
    and their dt dependence is the discretisation error alone; the stability bound is the same)."""
    runs = {}
    prefix = "z" if cold else "t"
    for lface, dts in LADDER.items():
        for dt in dts:
            runs[_name(prefix, lface, dt, 1000)] = dict(
                lface=lface, dt=dt, K=1000.0, total=TEST_TIME, frame=1.0, add=LATTICE_T_FAST,
                substeps=wall_substeps(lface, dt), seed=SEED, local=False, cold=cold)
    if cold:
        return runs
    # Substep sensitivity at the reference mesh: the earlier in-plane 300 nm run used 8 at dt 0.01.
    runs[_name("t", 5.0, 0.01, 1000, "_n8")] = dict(
        lface=5.0, dt=0.01, K=1000.0, total=TEST_TIME, frame=1.0, add=LATTICE_T_FAST,
        substeps=8, seed=SEED, local=False)
    return runs


# ---- production: dt per lFace, filled from the tests ---------------------------------
# dt: the production step; total: physical time, us; add: us between additions.
# The lattice (109 monomers, 108 additions) is complete at 109 * add; with total 10000 us and
# add 37 us it completes at 4.0 ms, 40 % of the run: 1 / 37 = 0.027 monomers per us (27 per ms).
# 10 ms is what the lFace 5 run affords at dt 0.005 in a 36 h shared job (~50 ms/step, 2e6 steps).
PRODUCTION = {
    5.0: dict(dt=0.005),   # ladder: bending step Gamma_max dt = 0.67 here; E_bend (T = 1, all modes) +19 % at 0.01 vs 0.005, x2.5 at 0.02, finite but x25 at 0.04, diverged at 0.08
    10.0: dict(dt=0.03),   # ladder: accurate to 0.02-0.04 (T -> 0: bud -7 % at 0.04, E_bend +3.7 % at T = 1), bond coupling breaks between 0.08 and 0.16
    20.0: dict(dt=0.06),   # ladder: 0.04 and 0.08 both at the 5 % edge, E_bend +20-27 % at 0.16; finite to 0.32
}
PRODUCTION_TOTAL = 10000.0   # us
PRODUCTION_ADD = 37.0        # us between additions
PRODUCTION_FRAME = 10.0      # us
STIFFNESSES = [100.0, 1000.0, 10000.0]


def production():
    runs = {}
    for lface, spec in PRODUCTION.items():
        for K in STIFFNESSES:
            runs[f"p_L{lface:g}_K{K:g}"] = dict(
                lface=lface, dt=spec["dt"], K=K, total=PRODUCTION_TOTAL, frame=PRODUCTION_FRAME,
                add=PRODUCTION_ADD, substeps=wall_substeps(lface, spec["dt"]), seed=SEED, local=True)
    # A second seed at the reference mesh, middle stiffness, if the cluster has room.
    runs["p_L5_K1000_s2"] = dict(lface=5.0, dt=PRODUCTION[5.0]["dt"], K=1000.0, total=PRODUCTION_TOTAL,
                                 frame=PRODUCTION_FRAME, add=PRODUCTION_ADD,
                                 substeps=wall_substeps(5.0, PRODUCTION[5.0]["dt"]), seed=SEED + 1, local=True)
    return runs


# ---- production_long: the lFace 10 and 20 sets continued to convergence (2026-11-19) -----------
# The 10 ms runs were still rising in bud height (lFace 10 K 1000: +0.17 nm over the last 2 ms,
# lFace 20: the bud only emerged from the undulations in the last 4 ms). Same seeds, same dt,
# same attachment rate, so the first 10 ms of each long run reproduce the 10 ms run; 40 ms in all,
# frames every 20 us. lFace 5 was dropped from the campaign (no cluster access); the second seed
# moves to K = 1000 at lFace 10 and 20.
LONG_TOTAL = 40000.0
LONG_FRAME = 20.0
LONG_LFACES = (20.0, 10.0)


def production_long():
    runs = {}
    for lface in LONG_LFACES:
        dt = PRODUCTION[lface]["dt"]
        for K in STIFFNESSES:
            runs[f"p_L{lface:g}_K{K:g}"] = dict(
                lface=lface, dt=dt, K=K, total=LONG_TOTAL, frame=LONG_FRAME, add=PRODUCTION_ADD,
                substeps=wall_substeps(lface, dt), seed=SEED, local=True)
        runs[f"p_L{lface:g}_K1000_s2"] = dict(
            lface=lface, dt=dt, K=1000.0, total=LONG_TOTAL, frame=LONG_FRAME, add=PRODUCTION_ADD,
            substeps=wall_substeps(lface, dt), seed=SEED + 1, local=True)
    return runs


def checks():
    runs = {}
    for lface, spec in PRODUCTION.items():
        for K in (100.0, 10000.0):
            dt = spec["dt"]
            runs[_name("c", lface, dt, K)] = dict(
                lface=lface, dt=dt, K=K, total=TEST_TIME, frame=1.0, add=LATTICE_T_FAST,
                substeps=wall_substeps(lface, dt), seed=SEED, local=False)
    return runs


def params(name, spec, lattice_csv):
    lface, dt, K = spec["lface"], spec["dt"], spec["K"]
    steps = int(round(spec["total"] / dt))
    frame = max(1, int(round(spec["frame"] / dt)))
    add = max(1, int(round(spec["add"] / dt)))
    lines = [
        f"# {name}: implicit-integrator assembly campaign, analysis/implicit_assembly/make_runs.py",
        f"# 300 nm clamped sheet, lFace {lface:g}, diffConst {diff_const(lface):.6g} (D lFace^2 = 25), "
        f"dt {dt:g} us, {spec['total']:g} us, {spec['substeps']} wall substeps",
        f"# bonded 109-mer, implicit step, gagK* = {K:g}; one monomer every {spec['add']:g} us "
        f"({add} iterations), lattice complete at {109 * spec['add']:g} us",
        "boundaryType = Mixed",
        "boundaryTypeX = Fixed",
        "boundaryTypeY = Fixed",
        "fixedBoundaryRings = 2",
        "surfaceSolver = iterative",
        f"lFace = {lface:g}",
        "isFlat = true",
        f"sideX = {SIDE:g}",
        f"sideY = {SIDE:g}",
        "c0Insertion = 0.0",
        "c0Membrane = 0.0",
        "kcMembraneBending = 83.4",
        "usMembraneStretching = 250",
        "uvVolumeConstraint = 0.0",
        "isGlobalConstraint = true",
        "setRelaxAreaToDefault = true",
        "forceBackend = cpu",
        f"KBT = {4.17 * (T0_SCALE if spec.get('cold') else 1.0):.10g}",
        f"maxIterations = {steps}",
        f"timeStep = {dt:g}",
        f"diffConst = {diff_const(lface) * (T0_SCALE if spec.get('cold') else 1.0):.10g}",
        "fdtConsistentSurfaceUpdate = true",
        "meshpointOutput = true",
        f"meshpointOutputInterval = {frame}",
        f"localOutput = {'true' if spec.get('local') else 'false'}",
        f"randomSeed = {spec['seed']}",
        "VERBOSE_MODE = false",
        "",
        f"scaffoldingFileName = {lattice_csv}",
        "scaffoldingBondLength = 9.0",
        "scaffoldingSpringConstant = 4.5",
        "",
        "proteinAssemblyEnabled = true",
        "proteinAssemblyMode = bonded",
        "proteinAssemblyFirstMonomer = 54",
        f"proteinAssemblyAddInterval = {add}",
        f"proteinAssemblyStartIteration = {add}",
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
        f"gagKsigma = {K:g}",
        f"gagKtheta = {K:g}",
        f"gagKphi = {K:g}",
        f"gagKomega = {K:g}",
        "gagFiniteDifferenceStep = 1e-4",
        "",
        "# In-plane motion and the prescribed mesh-quality terms; no edge flips.",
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
        f"meshForceSubsteps = {spec['substeps']}",
        "meshForceSubstepNoise = split",
    ]
    return "\n".join(lines) + "\n"


SETS = {"tests": tests, "tests0": lambda: tests(cold=True), "production": production,
        "production_long": production_long, "checks": checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root", help="runs root as the run will see it (unused in the files, kept for symmetry)")
    parser.add_argument("lattice", help="lattice csv as the run will see it (absolute)")
    parser.add_argument("--out", default=None, help="where to write (default: root)")
    parser.add_argument("--set", default="tests", choices=sorted(SETS))
    parser.add_argument("--only", default=None)
    args = parser.parse_args()
    out = args.out or args.root
    runs = SETS[args.set]()
    names = args.only.split(",") if args.only else list(runs)
    for name in names:
        spec = runs[name]
        os.makedirs(os.path.join(out, name), exist_ok=True)
        with open(os.path.join(out, name, "input.params"), "w") as handle:
            handle.write(params(name, spec, args.lattice))
        print(f"{name} steps={int(round(spec['total'] / spec['dt']))} substeps={spec['substeps']} "
              f"add_every={max(1, int(round(spec['add'] / spec['dt'])))}")


if __name__ == "__main__":
    main()
