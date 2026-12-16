"""Write the input.params of the thermal-vesicle runs behind the spherical-harmonic spectrum test.

    python vesicle_runs.py [root]        # default root: ~/slimed_runs/vesicle_spectrum

Two conditions, the closed-surface counterparts of the flat sheet's elastic box and fixed box:

    free_volume    uvVolumeConstraint = 0     zero pressure: the vesicle deflates to feed its
                                              undulations, so the area is not stretched
    fixed_volume   uvVolumeConstraint = 100   the volume is held at the sphere's, so every
                                              undulation has to stretch the area: a tension

each as a fluid membrane (edge flips at 0.5 per edge per us) and with the connectivity
frozen, two seeds of each, at a radius of 30 nm. The free-volume runs are repeated at 20 nm
(*_r20_*): the l = 2 mode relaxes as R^4, in 14 us there against 72 us, so the same record
holds five times as many of its relaxation times. Everything else is the flat-sheet protocol of
~/slimed_runs/flat_tension/matrix (kappa 83.4 pN nm = 20 kT, K_A 250 pN/nm, D 1 nm^2/us,
lFace 5 nm) with the substepped step of docs/resolution_limits.md section 5
(timeStep 0.004 us, 2 wall substeps).

Launch each run from its own directory (SLIMED reads ./input.params):

    (cd <run> && OMP_NUM_THREADS=1 nohup caffeinate -i <build>/bin/membrane_dynamics > run.log 2>&1 &)
"""
import os
import sys

COMMON = """\
# Thermal vesicle: closed sphere, Brownian dynamics. Written by analysis/vesicle_spectrum/vesicle_runs.py
boundaryType = Mixed
surfaceSolver = iterative
isSphere = true
rSphere = {radius}
lFace = 5.0
c0Insertion = 0.0
c0Membrane = 0.0
kcMembraneBending = 83.4         # 20 kT
usMembraneStretching = 250.0
setRelaxAreaToDefault = true
uvVolumeConstraint = {uvol}
isGlobalConstraint = true
forceBackend = cpu
KBT = 4.17
maxIterations = {steps}
timeStep = {dt}                 # us
diffConst = 1.0                  # nm^2/us
randomSeed = {seed}
meshpointOutput = true
meshpointOutputInterval = {interval}
xyzOutput = false
fdtConsistentSurfaceUpdate = true
localOutput = false
inPlaneDynamicsEnabled = true
meshForceSubsteps = {substeps}
meshForceSubstepNoise = split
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
edgeFlipEnabled = {flips}
edgeFlipAttemptRate = 0.5        # attempts per edge per us
edgeFlipInterval = 1
edgeFlipMinValence = 4
edgeFlipMaxValence = 8
irregularPatchDepthScale = 1.0
elasticBoxEnabled = false
lipidFlowMode = off
isInsertionIncluded = false
isEnergyHarmonicBondIncluded = false
thermalFluctuationEnabled = false
externalForceEnabled = false
VERBOSE_MODE = false
"""

RADIUS = 30.0
DT = 0.004
SUBSTEPS = 2
FRAME_EVERY = 25            # 0.1 us
STEPS = 300000              # 1200 us

RUNS = {
    # name: (uvVolumeConstraint, edge flips, seed[, radius])
    "free_volume_s1": (0.0, True, 20261214),
    "free_volume_s2": (0.0, True, 20261215),
    "fixed_volume_s1": (100.0, True, 20261214),
    "fixed_volume_s2": (100.0, True, 20261215),
    "free_volume_frozen": (0.0, False, 20261214),
    "fixed_volume_frozen": (100.0, False, 20261214),
    "free_volume_frozen_s2": (0.0, False, 20261215),
    "fixed_volume_frozen_s2": (100.0, False, 20261215),
    "free_volume_r20_s1": (0.0, True, 20261216, 20.0),
    "free_volume_r20_s2": (0.0, True, 20261217, 20.0),
    "free_volume_r20_frozen": (0.0, False, 20261216, 20.0),
    "free_volume_r20_frozen_s2": (0.0, False, 20261217, 20.0),
}


def main():
    root = os.path.expanduser(sys.argv[1] if len(sys.argv) > 1 else "~/slimed_runs/vesicle_spectrum")
    for name, (uvol, flips, seed, *radius) in RUNS.items():
        run = os.path.join(root, name)
        os.makedirs(run, exist_ok=True)
        if os.path.exists(os.path.join(run, "input.params")):
            continue                     # never rewrite the input of a run that exists
        with open(os.path.join(run, "input.params"), "w") as out:
            out.write(COMMON.format(radius=radius[0] if radius else RADIUS, uvol=uvol, steps=STEPS, dt=DT, seed=seed,
                                    interval=FRAME_EVERY, substeps=SUBSTEPS,
                                    flips="true" if flips else "false"))
        print(run)


if __name__ == "__main__":
    main()
