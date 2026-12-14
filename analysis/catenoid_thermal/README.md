# Thermal mean shape vs the tensionless minimized shape around a 109-mer cap

Run set of 2026-11-04 to 2026-11-10 (simulation side). Hypothesis under test: at zero tension the
bending minimum around a spherical-cap lattice is a slowly decaying catenoid-like shape, but with
thermal fluctuations the mean quasi-equilibrium shape should be flatter, because fluctuations
create an effective areal penalty even when the tension is set to zero.

## What was run

Rigid 109-mer (`data/sample_csv/GagR50S_109.csv`, 23 nm radius) assembled from iteration 0 (one
monomer per iteration: complete after 109 iterations) on a flat sheet, the prescribed in-plane
setting (`make_runs.py`): lFace 5 (100 nm) / 4.20273 (300 nm), kc 83.4, KBT 4.17, bond 9 nm at
4.5 pN/nm, in-plane dynamics with the tether, altitude-floor and crease walls, dt 0.001 us.

| family | how |
| --- | --- |
| minimized (T -> 0) | the dynamics binary with KBT and diffConst scaled by 1e-6: steepest descent on the same energy, mesh terms and bond rule |
| thermal, clamped frame | boundaryTypeX/Y Fixed, two fixed rings, area constraint referenced to the flat sheet (A0 = flat) |
| thermal, adaptive box | boundaryTypeX/Y Periodic, `elasticBoxEnabled` with a target frame tension of 0 (box strain driven by the virial), mean height pinned, heights read against the far field |
| height-only, K scan | inPlaneDynamicsEnabled = false, usMembraneStretching 0..1000: the minimized shape as a function of tension |

Runs live on Rockfish under `/scratch4/mjohn218/yying7/slimed_catenoid/runs/`; the two short K = 0
runs under `~/slimed_runs/protein_assembly_inplane/L100_T1_K0_{,box_}local`; reduced data in
`~/slimed_runs/catenoid_thermal/reduced/*.npz`. `summary.md` in `figures/` is the full table
(`compare.py --teq 300`, thermal means over t >= 300 us and frames with lateral lattice drift
below 12 nm (100 nm clamped), 20 nm (100 nm box), 40 / 100 nm (300 nm)).

## Result, 100 nm sheet (rim = membrane height 3 nm outside the lattice edge, apex = at its centre)

| row | rim (nm) | apex (nm) | area-term tension K dA/A0 (pN/nm) | frame tension (pN/nm) |
| --- | --- | --- | --- | --- |
| minimized, K = 250, clamped | 2.67 | 8.09 | 0.003 | not measured |
| minimized, K = 250, adaptive box | 2.70 | 8.01 | 0.005 | 0.000 |
| minimized, K = 0, height-only | 2.84 | 8.55 | 0 | not measured |
| thermal, K = 250, clamped (prescribed, 4 seeds) | 0.73-0.84 | 5.42-5.53 | 1.75-1.84 | not measured |
| thermal, K = 250, adaptive box (2 seeds) | 3.31 +- 0.22, 2.78 +- 0.17 | 9.10, 8.46 | 0.48 | -0.008, -0.019 |
| thermal, K = 250, height-only (2 seeds) | 0.48, 0.55 | 4.79, 4.84 | 2.62, 2.64 | not measured |
| thermal, K = 0, height-only (3 seeds) | 5.37-5.56 | 11.6-11.9 | 0 | not measured |
| thermal, K = 0, clamped (local, 400 us) | 3.84 +- 0.13 | 10.0 +- 0.2 | 0 | not measured |
| thermal, K = 0, adaptive box (local, 400 us) | 5.22 +- 0.31 | 11.0 +- 0.4 | 0 | 0 (box inflated 21 % per side) |

- In the prescribed setting the thermal bud is about a third of the minimized height at the rim.
  The flat thermal sheet with no lattice already carries 1.08 pN/nm (in-plane) / 1.57 pN/nm
  (height-only): undulations need area that a fixed frame with A0 = flat does not supply.
- With the frame free to relax to zero tension (adaptive box) the thermal mean shape is the
  minimized shape within the seed scatter. In the box the area term still reads +0.46 pN/nm; it is
  cancelled by the bending (-0.10), mesh (-0.165) and vertex-gas (-0.197) contributions, so the
  shape follows the frame tension, not K dA/A0.
- Thermal points lie on the minimized height-vs-tension curve (`L100_shape_vs_tension.png`) once
  plotted at the frame tension where it is known.
- With no area term at a fixed frame the thermal bud is taller than the minimized one (negative
  frame tension from the fluctuations; not measured directly). With no area term in the adaptive
  box the box inflates until the mesh tether stops it: not a usable reference.

## Result, 300 nm sheet

| row | rim (nm) | apex (nm) | note |
| --- | --- | --- | --- |
| minimized, K = 0, height-only, from flat / from above | 9.2 / 11.7 at 24,000 us | 15.1 / 17.6 | bracket; common asymptote 10.4 / 16.3 nm (tau 14,000 us) |
| minimized, K = 250, clamped, from flat / from above | 3.4 / 14.5 at 1,500 us | 8.8 / 20.2 | bracket; common asymptote 9.8 / 15.1 nm (tau 5,000 us) |
| minimized, K = 250, adaptive box | 3.0 at 1,174 us | 8.4 | unconverged (36 h limit) |
| thermal, K = 250, clamped (prescribed, 4 seeds) | 0.67-1.35 | 5.55-6.24 | tension 1.745 pN/nm (flat sheet: 1.66) |
| thermal, K = 250, adaptive box (2 seeds) | 5.3 +- 0.6, 2.5 +- 0.5 | 11.0, 8.2 | at 1,500 us, unconverged like the minimized box run; far-field reference wanders +-2 nm |
| thermal, K = 250, height-only (2 seeds) | 0.75, 0.71 | 5.46, 5.40 | tension 2.26 pN/nm |
| thermal, K = 0, height-only (2 seeds + from above) | 32-157 | 40-164 | the sheet buckles: no mean shape |

- The difference Yue expected on the 300 nm sheet is there and large: tensionless minimized rim
  ~10 nm and apex ~16 nm against the thermal 1 nm and 6 nm in the prescribed setting.
- The controls attribute it to the frame tension: the thermal sheet holds 1.75 pN/nm whether or
  not the lattice is there, and the tension-dominated length sqrt(kc/sigma) = 7 nm sets the bud.
- The like-for-like zero-frame-tension comparison on 300 nm (box, thermal vs minimized) is not
  converged: the slowest mode relaxes in 5,000-14,000 us and both runs reached ~1,500 us. Up to
  there the two track each other (3.0 vs 2.5-5.3 nm at the rim).

## Caveats

- Minimization is a T -> 0 descent with the dynamics binary, not the legacy minimizer.
- The in-plane clamped sheet is not fixed-area: the strip between the fixed rings and the first
  free ring supplies area, so at T = 0 the K = 250 in-plane run is tensionless (E_Area -> 0).
  Height-only (z-only) runs are the true fixed-area case.
- Thermal means are conditioned on lateral lattice drift (the rigid lattice wanders 10-40 nm).
- Heights in box runs are read against the far field of a periodic tile with pinned mean height;
  the flat box baseline wanders +-1-2 nm on that reference over 1,000 us.
- The lattice is complete after 109 iterations (one monomer per iteration), not at iteration 0;
  a literal all-at-once start needs a code change.
- The box virial omits the lattice bond forces (measured < 0.01 pN/nm; including it needs a code change).
- Three 300 nm minimized runs hit the 36 h limit and have no EnergyForce.csv (trajectories intact).
- At T = 0 the in-plane mesh piles onto the tether walls (247 of 996 free edges at 0.7 lFace on
  the 100 nm sheet); the shape still agrees with the K = 0 height-only minimum within 6 %.

## Figures (`figures/`)

- `L100_key_profiles.png`, `L300_key_profiles.png`: mean height vs r for the rows above.
- `L100_shape_vs_tension.png`, `L300_shape_vs_tension.png`: minimized height-vs-tension curve with the thermal means.
- `L100_profiles.png`, `L300_profiles.png`, `tension.png`: every run.
- `L100_T1_K250_s1_{topdown,sideview}.gif`, `L100_T0_K250_{topdown,sideview}.gif`: styled animations of the prescribed thermal run and its minimized twin.
- `L100_T1_K0_local.gif`, `L100_T1_K0_box_local.gif`: thermal, in-plane, K = 0 on the clamped sheet and in the adaptive box.
- `L100_mesh_health.md` (+ png): sagitta, in-plane displacement, mesh health of the prescribed pair.
- `summary.md`: the full table.

## Reproduce

```
python make_runs.py <runs root> <lattice csv>        # input.params per run (+ job.sh on the cluster)
python reduce.py <run dir>                            # reduced.npz (works on a run in progress)
zsh pull.sh                                           # reduced files from Rockfish
python compare.py <reduced dir> --out <figures> --teq 300
```
