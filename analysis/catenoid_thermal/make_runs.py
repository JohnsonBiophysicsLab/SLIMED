#!/usr/bin/env python3
"""Parameter files for the catenoid-vs-thermal-mean-shape run set (2026-11-04).

    python make_runs.py <runs root> <lattice csv> [--only name,name]

The question: a rigid spherical-cap lattice (GagR50S_109, a cap of a 50 nm
sphere) bound to a clamped sheet. Without tension the bending minimum outside
the lattice is a catenoid, cut off only by the clamp. Does the thermal mean
shape differ?

Every run uses the same binary (membrane_dynamics), the same sheet, mesh terms,
bond and lattice placement; the lattice is complete after 109 iterations
(proteinAssemblyAddInterval = 1 from iteration 0). The arms differ in two
numbers only:

  temperature   T1: KBT = 4.17, D as the resolution rule gives it.
                T0: KBT and diffConst both scaled by 1e-6. The mobility
                    D/KBT, and with it every relaxation rate, is unchanged;
                    the noise sqrt(2 D dt) is a thousandth. The Brownian step
                    is then steepest descent on the same energy: the energy
                    minimization, with nothing else changed.
  area modulus  K250: usMembraneStretching = 250, area0 = the flat sheet
                      (the prescribed setting).
                K0:   usMembraneStretching = 0, the tensionless reference.

Time step. 0.001 us for every in-plane run (the in-plane stability bound). The
T0 K0 run on the 300 nm sheet cannot afford it: its slowest mode (the clamped
plate fundamental) relaxes in ~1.2e4 us. It is run height-only at 0.01 us (the
fixed point of an explicit descent does not depend on the step), and the 100 nm
sheet carries the same minimum both ways (L100_T0_K0 and _z) as the check.
"""

import argparse
import os

SHEETS = {
    # name: side, lFace, diffConst (D lFace^2 = 25)
    "L300": dict(side=300.0, lface=4.20273, diff=1.41539),
    "L100": dict(side=100.0, lface=5.0, diff=1.0),
}

T0_SCALE = 1.0e-6

# name: sheet, thermal, K, dt, total time (us), frame time (us); inplane (default True: the
# prescribed setting), lattice (default True), seed, mesh (start from files), hours (wall limit).
# Measured cost (one job per run; threads do not help this code): 300 nm 50 ms/step in-plane,
# ~30 ms/step height-only; 100 nm 3 ms/step. EnergyForce.csv is written only when a run ends,
# so every run is sized to finish inside its limit.
def _thermal(sheet, seed, **kw):
    spec = dict(sheet=sheet, thermal=True, K=250.0, dt=0.001, frame=1.0, seed=seed)
    spec.update(kw)
    return spec


RUNS = {
    # ---- 300 nm, the prescribed in-plane setting (dt 0.001) ----
    "L300_T1_K250_s1":   _thermal("L300", 20261104, total=1500.0, hours=34),
    "L300_T1_K250_s2":   _thermal("L300", 20261105, total=1500.0, hours=34),
    "L300_T1_K250_s3":   _thermal("L300", 20261106, total=1500.0, hours=34),
    "L300_T1_K250_s4":   _thermal("L300", 20261107, total=1500.0, hours=34),
    "L300_T1_K250_flat": _thermal("L300", 20261108, total=1000.0, hours=24, lattice=False),
    "L300_T0_K250":      dict(sheet="L300", thermal=False, K=250.0, dt=0.001, total=1500.0, frame=2.0, hours=34),
    # Started from the tensionless small-gradient solution (make_guess.py --scale 1.0) instead of
    # the flat sheet: with the from-flat runs these bracket the thermal mean from above. Legitimate
    # in-plane only: there the frame strip supplies area (E_Area relaxes to zero at T = 0), so the
    # starting area that area0 is taken from does not fix the ensemble.
    "L300_T1_K250_above_s1": _thermal("L300", 20261109, total=1500.0, hours=34, mesh="guess_min"),
    "L300_T1_K250_above_s2": _thermal("L300", 20261110, total=1500.0, hours=34, mesh="guess_min"),
    "L300_T0_K250_above":    dict(sheet="L300", thermal=False, K=250.0, dt=0.001, total=1500.0, frame=2.0, hours=34,
                                  mesh="guess_min"),
    # ---- 300 nm, height-only (dt 0.01): the long times ----
    # The tensionless minimum cannot be reached in-plane: its slowest mode (the clamped plate
    # fundamental) relaxes in ~1.2e4 us, and the in-plane step diverged at dt 0.01 with no area
    # modulus. From the flat sheet and from an overshooting analytic guess, to bracket the limit.
    "L300_T0_K0_z":       dict(sheet="L300", thermal=False, K=0.0,   dt=0.01, total=25000.0, frame=100.0,
                               inplane=False, hours=35),
    "L300_T0_K0_z_above": dict(sheet="L300", thermal=False, K=0.0,   dt=0.01, total=25000.0, frame=100.0,
                               inplane=False, mesh="guess_above", hours=35),
    "L300_T0_K250_z":     dict(sheet="L300", thermal=False, K=250.0, dt=0.01, total=5000.0, frame=5.0,
                               inplane=False, hours=10),
    "L300_T1_K250_z_s1":  _thermal("L300", 20261104, dt=0.01, total=15000.0, frame=10.0, inplane=False, hours=36),
    "L300_T1_K250_z_s2":  _thermal("L300", 20261105, dt=0.01, total=15000.0, frame=10.0, inplane=False, hours=36),
    "L300_T1_K250_z_flat": _thermal("L300", 20261108, dt=0.01, total=5000.0, frame=10.0, inplane=False,
                                    lattice=False, hours=10),
    # ---- 100 nm twins: the box-size dependence, and in-plane against height-only ----
    "L100_T1_K250_s1":   _thermal("L100", 20261104, total=2000.0, hours=6),
    "L100_T1_K250_s2":   _thermal("L100", 20261105, total=2000.0, hours=6),
    "L100_T1_K250_flat": _thermal("L100", 20261108, total=1000.0, hours=4, lattice=False),
    "L100_T0_K250":      dict(sheet="L100", thermal=False, K=250.0, dt=0.001, total=1000.0, frame=1.0, hours=4),
    "L100_T0_K0":        dict(sheet="L100", thermal=False, K=0.0,   dt=0.001, total=2000.0, frame=2.0, hours=6),
    "L100_T0_K0_z":      dict(sheet="L100", thermal=False, K=0.0,   dt=0.01,  total=2000.0, frame=2.0,
                              inplane=False, hours=2),
    "L100_T0_K250_z":    dict(sheet="L100", thermal=False, K=250.0, dt=0.01,  total=1000.0, frame=1.0,
                              inplane=False, hours=2),
    "L100_T1_K250_z_s1": _thermal("L100", 20261104, dt=0.01, total=20000.0, frame=10.0, inplane=False, hours=6),
    # ---- second wave (2026-11-05), after the 100 nm set showed a thermal tension of ~1 pN/nm ----
    # (a) No area term at all, height-only, thermal: the bending energy alone. If the thermal mean
    #     shape leaves the catenoid here, fluctuations do it without any tension in the energy.
    "L100_T1_K0_z_s1":   _thermal("L100", 20261104, K=0.0, dt=0.01, total=20000.0, frame=10.0, inplane=False, hours=6),
    "L100_T1_K0_z_s2":   _thermal("L100", 20261105, K=0.0, dt=0.01, total=20000.0, frame=10.0, inplane=False, hours=6),
    "L100_T1_K0_z_s3":   _thermal("L100", 20261106, K=0.0, dt=0.01, total=20000.0, frame=10.0, inplane=False, hours=6),
    "L100_T1_K0_z_flat": _thermal("L100", 20261108, K=0.0, dt=0.01, total=5000.0, frame=10.0, inplane=False,
                                  lattice=False, hours=3),
    "L300_T1_K0_z_s1":   _thermal("L300", 20261104, K=0.0, dt=0.01, total=15000.0, frame=10.0, inplane=False, hours=36),
    "L300_T1_K0_z_s2":   _thermal("L300", 20261105, K=0.0, dt=0.01, total=15000.0, frame=10.0, inplane=False, hours=36),
    "L300_T1_K0_z_above_s1": _thermal("L300", 20261106, K=0.0, dt=0.01, total=15000.0, frame=10.0, inplane=False,
                                      mesh="guess_above", hours=36),
    # (b) The minimized shape as a function of tension: height-only at T = 0 the bump's own area
    #     sets the tension through K, so a K scan is a tension scan. Thermal points (measured
    #     tension, rim height) are then laid on this curve.
    "L100_T0_K25_z":     dict(sheet="L100", thermal=False, K=25.0,   dt=0.01, total=3000.0, frame=3.0, inplane=False, hours=2),
    "L100_T0_K50_z":     dict(sheet="L100", thermal=False, K=50.0,   dt=0.01, total=3000.0, frame=3.0, inplane=False, hours=2),
    "L100_T0_K100_z":    dict(sheet="L100", thermal=False, K=100.0,  dt=0.01, total=2000.0, frame=2.0, inplane=False, hours=2),
    "L100_T0_K500_z":    dict(sheet="L100", thermal=False, K=500.0,  dt=0.01, total=1000.0, frame=1.0, inplane=False, hours=2),
    "L100_T0_K1000_z":   dict(sheet="L100", thermal=False, K=1000.0, dt=0.01, total=1000.0, frame=1.0, inplane=False, hours=2),
    "L100_T1_K50_z_s1":  _thermal("L100", 20261104, K=50.0,   dt=0.01, total=20000.0, frame=10.0, inplane=False, hours=6),
    "L100_T1_K1000_z_s1": _thermal("L100", 20261104, K=1000.0, dt=0.01, total=20000.0, frame=10.0, inplane=False, hours=6),
    # (d) The thermal lattice wanders (10-30 nm on the 100 nm sheet, towards the clamp). The same
    #     minimizations with the lattice seeded off centre give the minimized shape at that offset.
    "L100_T0_K0_z_x10":   dict(sheet="L100", thermal=False, K=0.0,   dt=0.01, total=2000.0, frame=2.0, inplane=False,
                               centre_x=10.0, hours=2),
    "L100_T0_K0_z_x20":   dict(sheet="L100", thermal=False, K=0.0,   dt=0.01, total=2000.0, frame=2.0, inplane=False,
                               centre_x=20.0, hours=2),
    "L100_T0_K250_z_x10": dict(sheet="L100", thermal=False, K=250.0, dt=0.01, total=1000.0, frame=1.0, inplane=False,
                               centre_x=10.0, hours=2),
    "L100_T0_K250_z_x20": dict(sheet="L100", thermal=False, K=250.0, dt=0.01, total=1000.0, frame=1.0, inplane=False,
                               centre_x=20.0, hours=2),
    # (c) Baselines and more seeds for the prescribed 100 nm setting.
    "L100_T1_K250_z_flat": _thermal("L100", 20261108, dt=0.01, total=5000.0, frame=10.0, inplane=False,
                                    lattice=False, hours=3),
    "L100_T1_K250_z_s2": _thermal("L100", 20261105, dt=0.01, total=20000.0, frame=10.0, inplane=False, hours=6),
    "L100_T1_K250_s3":   _thermal("L100", 20261106, total=2000.0, hours=6),
    "L100_T1_K250_s4":   _thermal("L100", 20261107, total=2000.0, hours=6),
    # ---- third wave (2026-11-05): the adaptive box ----
    # The prescribed in-plane setting on a sheet periodic along both axes whose box strain follows
    # the frame tension (elasticBoxEnabled, docs/elastic_box.md), target 0: the tensionless frame.
    # The periodic tile has the clamped sheet's side; there is no clamp, so the mean height is
    # pinned instead and heights are read against the far field. T0 twins for the comparison.
    # Local quick pair (2026-11-05, Yue): thermal, in-plane, no area modulus at all, on the clamped
    # sheet and in the adaptive box. Short, for the animations.
    "L100_T1_K0_local":      _thermal("L100", 20261104, K=0.0, total=400.0, hours=1),
    "L100_T1_K0_box_local":  _thermal("L100", 20261104, K=0.0, total=400.0, hours=1, box=True),
    "L100_T1_K250_box_s1":   _thermal("L100", 20261104, total=2000.0, hours=8, box=True),
    "L100_T1_K250_box_s2":   _thermal("L100", 20261105, total=2000.0, hours=8, box=True),
    "L100_T1_K250_box_flat": _thermal("L100", 20261108, total=1000.0, hours=5, box=True, lattice=False),
    "L100_T0_K250_box":      dict(sheet="L100", thermal=False, K=250.0, dt=0.001, total=2000.0, frame=2.0, hours=8,
                                  box=True),
    "L300_T1_K250_box_s1":   _thermal("L300", 20261104, total=1500.0, hours=36, box=True),
    "L300_T1_K250_box_s2":   _thermal("L300", 20261105, total=1500.0, hours=36, box=True),
    "L300_T1_K250_box_flat": _thermal("L300", 20261108, total=1000.0, hours=30, box=True, lattice=False),
    "L300_T0_K250_box":      dict(sheet="L300", thermal=False, K=250.0, dt=0.001, total=1500.0, frame=2.0, hours=36,
                                  box=True),
}


def params(name, spec, lattice_csv, root):
    sheet = SHEETS[spec["sheet"]]
    scale = 1.0 if spec["thermal"] else T0_SCALE
    kbt = 4.17 * scale
    diff = sheet["diff"] * scale
    dt = spec["dt"]
    steps = int(round(spec["total"] / dt))
    frame = max(1, int(round(spec["frame"] / dt)))
    seed = spec.get("seed", 20261104)
    box = spec.get("box", False)
    # A periodic axis carries an image band of three cells on each side of the tile.
    side = sheet["side"] + (6.0 * sheet["lface"] if box else 0.0)
    boundary = (["boundaryTypeX = Periodic", "boundaryTypeY = Periodic", "meanHeightPinned = true"] if box else
                ["boundaryTypeX = Fixed", "boundaryTypeY = Fixed", "fixedBoundaryRings = 2"])
    lines = [
        f"# {name}: catenoid-vs-thermal run set, analysis/catenoid_thermal/make_runs.py",
        f"# sheet {sheet['side']:g} nm, lFace {sheet['lface']:g}, "
        + ("thermal (KBT 4.17)" if spec["thermal"] else f"T -> 0 (KBT and D x {T0_SCALE:g}, mobility unchanged)")
        + f", K = {spec['K']:g}, dt {dt:g} us, {spec['total']:g} us",
        "boundaryType = Mixed",
        *boundary,
        "surfaceSolver = iterative",
        f"lFace = {sheet['lface']:g}",
        "isFlat = true",
        f"sideX = {side:.8g}",
        f"sideY = {side:.8g}",
        "c0Insertion = 0.0",
        "c0Membrane = 0.0",
        "kcMembraneBending = 83.4",
        f"usMembraneStretching = {spec['K']:g}",
        "uvVolumeConstraint = 0.0",
        "isGlobalConstraint = true",
        "setRelaxAreaToDefault = true",
        "forceBackend = cpu",
        f"KBT = {kbt:.10g}",
        f"maxIterations = {steps}",
        f"timeStep = {dt:g}",
        f"diffConst = {diff:.10g}",
        "meshpointOutput = true",
        f"meshpointOutputInterval = {frame}",
        f"randomSeed = {seed}",
        "VERBOSE_MODE = false",
        "",
    ]
    if spec.get("mesh"):
        lines += [
            f"meshVerticesFile = {root}/{name}/{spec['mesh']}_vertices.csv",
            f"meshFacesFile = {root}/{name}/{spec['mesh']}_faces.csv",
            "",
        ]
    if spec.get("lattice", True):
        lines += [
            f"scaffoldingFileName = {lattice_csv}",
            "scaffoldingBondLength = 9.0",
            "scaffoldingSpringConstant = 4.5",
            "",
            "proteinAssemblyEnabled = true",
            "proteinAssemblyMode = rigid",
            "proteinAssemblyFirstMonomer = 54",
            "proteinAssemblyAddInterval = 1",
            "proteinAssemblyStartIteration = 0",
            "proteinAssemblySelection = nearest",
            "proteinAssemblyAcceptance = always",
            f"proteinAssemblyCenterX = {spec.get('centre_x', 0.0):g}",
            "proteinAssemblyCenterY = 0.0",
            "proteinAssemblyMobility = 0.1",
            "proteinAssemblyRotationalMobility = 0.01",
            "proteinAssemblyPropagateInterval = 1",
            "proteinAssemblyPropagateSubsteps = 1",
            "proteinAssemblyInterfaceDistance = 1.5",
            "gagKsigma = 100.0",
            "gagKtheta = 100.0",
            "gagKphi = 100.0",
            "gagKomega = 100.0",
            "gagFiniteDifferenceStep = 1e-4",
            "",
        ]
    if spec.get("inplane", True):
      lines += [
        "# In-plane motion and the mesh-quality terms it needs.",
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
        "edgeFlipAttemptRate = 0.5",
        "edgeFlipInterval = 1",
        "edgeFlipMinValence = 4",
        "edgeFlipMaxValence = 8",
      ]
    else:
      lines += ["# Height-only descent: vertices move along z, no mesh-quality terms.",
                "inPlaneDynamicsEnabled = false"]
    if box:
      lines += [
        "",
        "# The adaptive box: uniform in-plane strain driven to a frame tension of 0 (docs/elastic_box.md).",
        "elasticBoxEnabled = true",
        f"elasticBoxTension = {spec.get('box_tension', 0.0):g}",
        "elasticBoxMobility = 0.02",
        "elasticBoxThermal = true",
        "elasticBoxCoupling = isotropic",
        "elasticBoxMaxStrainPerStep = 0.001",
        "elasticBoxVertexGasTerm = true",
      ]
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root", help="runs root as the run will see it (absolute)")
    parser.add_argument("lattice", help="lattice csv as the run will see it (absolute)")
    parser.add_argument("--out", default=None, help="where to write (default: root)")
    parser.add_argument("--only", default=None)
    parser.add_argument("--steps", type=int, default=None, help="override maxIterations (smoke tests)")
    parser.add_argument("--frame", type=int, default=None, help="override the frame interval (smoke tests)")
    args = parser.parse_args()
    out = args.out or args.root
    names = args.only.split(",") if args.only else list(RUNS)
    for name in names:
        text = params(name, RUNS[name], args.lattice, args.root)
        if args.steps:
            text = "\n".join(
                (f"maxIterations = {args.steps}" if l.startswith("maxIterations") else
                 f"meshpointOutputInterval = {args.frame or args.steps}" if l.startswith("meshpointOutputInterval") else l)
                for l in text.splitlines()) + "\n"
        os.makedirs(os.path.join(out, name), exist_ok=True)
        with open(os.path.join(out, name, "input.params"), "w") as handle:
            handle.write(text)
        print(name, RUNS[name].get("hours", 12))


if __name__ == "__main__":
    main()
