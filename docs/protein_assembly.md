# Protein assembly in the dynamics (`proteinAssemblyEnabled`)

**Status:** implemented, tested (`tests/test_protein_assembly.cpp`), proof-of-concept runs on the
sample lattices (section 6)
**Base:** `main @ 4f762b0`
**Scope:** a protein lattice that grows one monomer at a time while the membrane runs its Brownian
dynamics (`membrane_dynamics`), so that the assembly pathway carries a time rather than only the
bound state the minimizer finds. Two modes for the lattice: `rigid` (one body, as the minimizer's
scaffold) and `bonded` (every monomer a rigid subunit, held by the NERDSS-style bond energy).
Off by default; a run with it off is byte-identical to one without the key (section 7).
Worked examples: `data/example/protein_assembly_rigid.params` and `_bonded.params`, summarised by
`analysis/protein_assembly_analysis.py`.

## 1. What it is

The minimizer's scaffolding mode (`isEnergyHarmonicBondIncluded`, `Scaffolding_points.cpp`) ties a
point cloud of protein centres of mass to the membrane: every point is bonded to its nearest control
point by the harmonic bond

```text
    E_bond = (k/2) (d - l)^2,   k = springConst (scaffoldingSpringConstant), l = lbond (scaffoldingBondLength),
```

with `d` the distance from the point to its vertex, counted negative when the vertex is below the
point so that the membrane is always pushed to the outer side of the lattice. The minimizer wants
the equilibrium of the whole lattice bound at once, which says nothing about the pathway. The
assembly adds the time:

1. **One monomer starts the run.** The lattice is read from `scaffoldingFileName` (one `x,y,z` per
   line; the sample lattices in `data/sample_csv/` are caps of a 50 nm sphere with 4 nm between
   neighbours). A sphere is fitted through the points for the outward normal of every monomer, the
   lattice bonds are every pair closer than `proteinAssemblyBondCutoff` (default 1.5 times the
   shortest pair distance; the sample lattices have a clean gap between 5.5 and 7.3 nm, so the
   default picks their nearest neighbours and nothing else), and a lattice that is not connected is
   refused. The seed is `proteinAssemblyFirstMonomer`, or a random one at -1. The whole lattice is
   rotated so that the seed's outward normal is +z and translated so that the seed sits `lbond`
   below the membrane at `(proteinAssemblyCenterX, Y)`: a single monomer binds a flat membrane
   tangentially, and the lattice's curvature only enters as its neighbours arrive.
2. **The membrane runs its dynamics**, unchanged: bending, area constraint, mesh terms, noise. The
   harmonic bond of every assembled monomer is part of the Brownian step's drive (section 4).
3. **Every `proteinAssemblyAddInterval` iterations, from `proteinAssemblyStartIteration`, one
   monomer is tried.** The candidates are the unassembled monomers bonded to the cluster (the
   frontier); `proteinAssemblySelection` picks one of them at random, the one nearest the cluster's
   centroid (`nearest`, compact growth), or the lowest file index (`ordered`). Where it goes is
   where the cluster puts it (section 3). Under `proteinAssemblyAcceptance = always` it is added;
   under `metropolis` it is added with probability `min(1, exp(-(dE + dG)/kT))`, `dE` the
   membrane-bond and lattice-bond energy it would carry where it is placed and
   `dG = proteinAssemblyBindingEnergy` (negative favours assembly), and a refused trial is tried
   again, on a fresh candidate, at the next interval.
4. **Between additions the proteins relax**, every `proteinAssemblyPropagateInterval` iterations in
   `proteinAssemblyPropagateSubsteps` Euler substeps, down the force on them (section 3). They have
   no Brownian motion of their own: the "implicit" protein dynamics of the request. Thermal motion
   reaches them only through the membrane's fluctuating force on their bonds.
5. Steps 2 to 4 repeat until every monomer of the file is in; the run then continues to
   `maxIterations` with the complete lattice.

## 2. Parameters

```text
proteinAssemblyEnabled = true
proteinAssemblyMode = rigid               # rigid | bonded
proteinAssemblyFirstMonomer = -1          # file index of the seed; -1 = random (randomSeed)
proteinAssemblyAddInterval = 1000         # iterations between addition trials
proteinAssemblyStartIteration = 0         # first trial after the seed
proteinAssemblySelection = random         # random | nearest | ordered
proteinAssemblyBondCutoff = -1            # nm; <= 0: 1.5 x the shortest pair distance
proteinAssemblyAcceptance = always        # always | metropolis
proteinAssemblyBindingEnergy = 0.0        # dG per monomer, pN.nm (metropolis only)
proteinAssemblyCenterX = 0.0              # where the seed goes, nm (the sheet is centred on 0)
proteinAssemblyCenterY = 0.0
proteinAssemblyMobility = 0.1             # nm/(pN us): a monomer (bonded) or the lattice (rigid)
proteinAssemblyRotationalMobility = 0.01  # 1/(pN nm us), bonded mode
proteinAssemblyPropagateInterval = 1      # iterations between relaxation steps
proteinAssemblyPropagateSubsteps = 1      # Euler substeps per relaxation step
proteinAssemblyLatticeForces = analytic   # or finite-difference (section 9)
proteinAssemblyLatticeIntegrator = euler  # or implicit: one linearly implicit step, any stiffness (section 9)
proteinAssemblyImplicitTolerance = 1e-4   # relative residual of the implicit step's CG solve
proteinAssemblyImplicitNewtonIterations = 1
proteinAssemblyImplicitMaxStep = 0        # nm one implicit step may move a subunit; 0 = no cap (section 11.2)
proteinAssemblyImplicitPreconditioner = factor   # or none: the plain CG solve of before 2026-12-04 (section 13)
proteinAssemblyImplicitRefreshIterations = 60    # CG iterations a stale factor may cost before it is rebuilt
proteinAssemblyImplicitMaxIterations = 200       # ceiling of one CG solve; solves that reach it are counted and reported
proteinAssemblyLatticeEnergy = kernel            # or mesh: where the reported lattice energy comes from (section 14)
proteinAssemblyInterfaceDistance = 1.5    # nm from a COM to its interface along a bond (bonded)
scaffoldingFileName = data/sample_csv/GagR50S_45.csv
scaffoldingBondLength = 9.0               # lbond, nm (new key; the default is what Parameters.hpp held)
scaffoldingSpringConstant = 4.5           # springConst, pN/nm (new key)
scaffoldingBindingSite = surface          # surface (default since 2026-12-01) | vertex: what the bond ends on (section 10)
scaffoldingBindingResolution = 0          # surface only: 0 = the closest point, n = lattice of n intervals per edge
proteinAssemblyRebindInterval = 1         # iterations between re-bindings (vertex or surface point); 0 = bind once
gagKsigma = 100.0                         # bonded mode: pN/nm on sigma
gagKtheta = 100.0                         #              pN.nm/rad^2 on theta1, theta2
gagKphi = 100.0                           #              pN.nm/rad^2 on phi1, phi2 (Gag reference only)
gagKomega = 100.0                         #              pN.nm/rad^2 on omega
gagFiniteDifferenceStep = 1e-4            # the central-difference step of the lattice forces
```

`lbond` and `springConst` had no key before: a run could only change them by editing
`Parameters.hpp`. `Param` prints every key with the rest, `import_kv_string()` reads them, and
`ProteinAssembly.TheParameterKeysParse` pins the spelling. `isEnergyHarmonicBondIncluded` is set by
the assembly itself.

## 3. The two modes

**`rigid`.** The lattice is one body, as in the minimizer's `propagate_scaffolding()`: every monomer
keeps its position in the lattice, assembled or not, and the whole lattice translates by

```text
    dx = mobility * F_total * dt,   F_total = sum over assembled monomers of the membrane's force on them,
```

with `dt` the relaxation interval. There is no lattice energy; an added monomer is simply switched
on where the lattice has it. The lattice does not rotate (the minimizer's scaffold does not
either); with the seed's normal along +z and the membrane initially flat that is the natural
orientation, and the membrane bends to the lattice rather than the other way round.

**`bonded`.** Every assembled monomer is a rigid subunit with a position and a rotation, and the
lattice is held together by the interaction energy of `Scaffolding_points.cpp`'s idealized-lattice
mode, per lattice bond,

```text
    E = (k_sigma/2) (sigma - sigma0)^2 + (k_theta/2) [(theta1 - theta1_0)^2 + (theta2 - theta2_0)^2]
      + (k_omega/2) (omega - omega0)^2   [ + (k_phi/2) ((phi1 - phi1_0)^2 + (phi2 - phi2_0)^2) with a Gag reference ],
```

the NERDSS geometry of a bond: `sigma` the separation of the two interfaces, `theta1`, `theta2`
the angle at each interface between the COM and the partner interface, `omega` the dihedral of the
two subunits' reference vectors about the COM-COM axis, and `phi1`, `phi2` the torsions about each
COM-interface axis. The reference values are those of the lattice as read, so the file's geometry is
the zero of the energy.

Without reference files the subunits are built in memory from the point cloud, as
`analysis/cap_mesh_to_binding_json.py` builds them: one interface per lattice bond,
`proteinAssemblyInterfaceDistance` from the COM along the bond, and the fitted sphere's outward
normal as the reference vector. With the interfaces on the COM-COM line both `theta` are `pi` and
the two `phi` torsions are undefined, exactly as NERDSS leaves them undefined at `theta = pi`; the
bond's bending and twisting are then carried by `theta1`, `theta2` (which measure the partner's
position against each subunit's frame, where the lattice's curvature lives) and `omega`. With
`isGagScaffoldingEnergyIncluded` or `isIdealizedProteinLatticeEnergyIncluded` and their files the
reference topology is read from them instead (`initialize_gag_scaffolding_topology()`, mapped to the
points before the lattice is moved) and the lattice bonds are its bound states, so a NERDSS
reference with real interfaces, and with it the `phi` terms, can be used.

Each assembled subunit relaxes by

```text
    dx = mobility * (F_membrane + F_lattice) * dt,   dR = exp([rotationalMobility * T_lattice * dt]_x) R,
```

`F_lattice` and `T_lattice` in closed form from the interactions touching the subunit
(`include/dynamics/Lattice_kernel.hpp`, one pass over the active interactions; section 9), or, with
`proteinAssemblyLatticeForces = finite-difference`, from central differences of
`Mesh::gag_interaction_energy()`, the original scheme. With `proteinAssemblyLatticeIntegrator =
implicit` the step above is taken backward instead (section 9), with no substeps. A new
monomer is placed where its assembled neighbours' frames put it (the average over them of
`x_j + R_j R_j0^-1 (x_i0 - x_j0)`, with the frame of the nearest) so that it arrives unstrained; a
lattice whose frames have bent since setup places its new monomers on the bent lattice, which is
what "bound to the lattice" should mean.

Stability of the explicit relaxation. A subunit with `n` bonds feels about
`n (k_sigma + 2 k_theta / d^2)` per unit displacement (`d` the interface distance: shifting the COM
turns both `theta` of every bond by `shift / d`) and `n (2 k_theta + k_omega + k_sigma d^2)` per unit
rotation, and the Euler step `mobility * k * dt / substeps` has to stay below 1/2 for each.
`ProteinAssembly::relaxation_substeps()` works that count out at setup from the lattice's largest
degree and takes the larger of it and `proteinAssemblyPropagateSubsteps`, saying so in the log. It
is not a formality: at `gagKtheta = gagKomega = 10^4`, `gagKsigma = 10^3`, mobility 0.1 and four
substeps, a 109-mer grown with no membrane at all relaxed *uphill* into a crumpled state of
3000 kT (section 6, `r109_bonded_stiff_v1`), each addition locking in more strain, because its
six-bond subunits sit at `mobility * k * dt / 4 = 1.5`; at the twelve substeps the estimate asks for
the same lattice stays at zero energy through its growth
(`ProteinAssembly.AStiffLatticeRelaxesStablyWithTheSubstepsItNeeds`). At the example values
(`gagK* = 100`) the estimate gives one substep.

The assembly's lattice is the mesh's scaffold with an activity mask (`Mesh::scaffoldingPointActive`):
an unassembled monomer has no vertex (correspondence index -1), carries no bond and no lattice
interaction, and contributes nothing to the energies. Everything that reads the scaffold -- the
energy columns `E_HarmonicBond` and `E_IdealizedProteinLattice`, the restart checkpoint, the per-point
forces -- sees only the assembled monomers.

## 4. The bond force reaches the Brownian step now

`DynamicModel::next_step()` assembled its drive from the bending, area, mesh-quality and bead forces
and never read `forceHarmonicBond`: a scaffold in the dynamics was evaluated, logged in
`E_HarmonicBond`, and inert. It is added to the drive now whenever `isEnergyHarmonicBondIncluded` is
true, on both the FDT-consistent and the legacy path, and `ProteinAssembly.TheHarmonicBondReachesTheBrownianStep`
checks it. This is the one change to a run that does not enable the assembly: a dynamics run with
the static scaffold on now feels it. The shipped `input.params` was never a sensible dynamics
configuration for that (its 392-point lattice sits at z = 41-43 nm while the driver's sheet starts
at z = 10, so every bond is stretched by 30 nm and the sheet is torn upward within 300 steps once
the force acts, where before it was simply ignored); a static scaffold for the dynamics has to be
placed where the membrane is, which is what the assembly's setup does.

After the proteins have moved, and after an addition, `Mesh::refresh_scaffolding_bond_forces()`
re-evaluates the bond on the vertices without a full force evaluation, so the next step pulls from
where the proteins are rather than from where they were at the last evaluation; the lattice energy
in `E_Total` is that of the full evaluation. A monomer's nearest vertex is re-found at every
relaxation step, which matters on a fluid membrane whose vertices flow from under it.

The bond is a function of the control points alone, so an edge-flip trial at fixed coordinates does
not change it and the flip sweep stays exact with the assembly on, as it does with the bead. The
Monte Carlo vertex moves refuse the scaffold as before (their trial does not difference it).

## 5. Outputs

Beside the trajectory, two files per run:

- `<prefix>assembly.csv`, one row per trajectory frame: `iteration, active, attempts, accepted,
  rejected, E_bond, E_lattice, centroid_x/y/z` (of the assembled monomers), `translation_x/y/z`
  (rigid mode), `max_bond_stretch` (the largest `|d - l|`), and the last trial's monomer, strain
  energy, acceptance probability and outcome.
- `<prefix>proteins.csv`, one row per assembled monomer per frame: `iteration, monomer, x, y, z,
  nx, ny, nz` (the outward normal), `vertex` (the bonded control point), `added_at`. Under
  `scaffoldingBindingSite = surface` seven more columns say where on the membrane the bond ends:
  `face, v0, v1, v2` (the face and its corner vertices), `b0, b1, b2` (the barycentric coordinates
  on them) and `bound_x, bound_y, bound_z` (the surface point); `vertex` is then the corner the
  point is nearest to.

The frame at iteration `n` records the proteins that drove step `n`, that is, the additions and
relaxations up to iteration `n - 1`, and the membrane after step `n`. The startup log reports the
lattice (monomers, bonds, cutoff, fitted radius, seed and its placement) and every addition is logged
with its position and, under `metropolis`, its strain and probability; the end of the run reports
the totals.

`analysis/protein_assembly_analysis.py <run dir>` prints the growth, the energies and the bud
height and draws (a) monomers and energies against time, (b) the membrane height at the cluster's
centre minus the far field against time, with the lattice's sagitta, (c) the final height map with
the monomers, (d) the final radial profile of membrane and lattice.

`analysis/protein_assembly_plan.py <lattice csv> <output params>` writes a parameter file for a
sheet of a given size with the mesh size, diffusion constant, time step and intervals chosen from
the resolution rules (section 6b), and prints the face count and the relaxation substeps the code
will take, for a cost estimate before the run.

`analysis/protein_assembly_animation.py <run dir>` animates the run as a GIF: a side view of the
membrane's control points in the mesh row through the cluster, joined as its cross-section, with
every assembled monomer projected onto it and coloured by the order it was added (the bond length
drawn as a bar above the monomers in that row), beside a top-down height map of the membrane with
the monomers on it; the count, the time and the bud height are written on every frame.
`--stride` picks every n-th trajectory frame. `docs/figures/protein_assembly_r109_rigid.gif` and
`_r109_bonded.gif` and `_r109_bonded_stiff.gif` are the 109-mer runs of section 6 (101 frames each, every fifth of the
501 trajectory frames); the other runs' animations sit in their run directories.

## 6. Proof-of-concept runs (2026-11-02)

Six runs, in `~/slimed_runs/protein_assembly/r{25,45,109}_{rigid,bonded}/` (`input.params` in each;
the 45-mer ones are the shipped examples). A clamped 100 nm sheet (`Mixed`, `Fixed` on all sides,
two rings, `lFace = 5`, 525 vertices, iterative solver), `kc = 83.4`, `muS = 250`, `dt = 0.001 us`,
`D = 1 nm^2/us`, seed 20261102; the lattice's apex monomer as the seed at the sheet's centre,
`nearest` selection, `always` acceptance, one addition per 500 iterations (300 for the 109-mer),
`lbond = 9`, `springConst = 4.5 pN/nm`, mobility 0.1 nm/(pN us), rotational 0.01, lattice
stiffnesses `gagK* = 100` (pN/nm and pN.nm/rad^2). OpenMP Release build, two threads per run, 300-400
steps/s rigid, 250-300 bonded (the local finite differences cost about a fifth on the 109-mer).
Figures `docs/figures/protein_assembly_<run>.png`, from `analysis/protein_assembly_analysis.py`;
animations of the 109-mer runs in `docs/figures/protein_assembly_r109_{rigid,bonded,bonded_stiff}.gif`, from
`analysis/protein_assembly_animation.py` (section 5).

| run | monomers | complete at | bud height, last 20 % (nm) | lattice sagitta at the end (nm) | E_bond (kT) | E_lattice (kT) | rigid translation (nm) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| r25_rigid | 25 | 12.1 us | 0.67 +- 0.41 | 1.02 | 4.0 | -- | (-0.24, 0.01, 0.99) |
| r25_bonded | 25 | 12.1 us | 0.26 +- 0.39 | 0.78 | 3.3 | 0.3 | -- |
| r45_rigid | 45 | 22.1 us | 1.41 +- 0.47 | 2.09 | 6.2 | -- | (1.13, -1.45, 2.04) |
| r45_bonded | 45 | 22.1 us | 0.30 +- 0.40 | 1.14 | 5.2 | 2.4 | -- |
| r109_rigid | 109 | 32.5 us | 4.39 +- 0.37 | 5.77 | 61.9 | -- | (2.38, -3.31, 4.97) |
| r109_bonded | 109 | 32.5 us | -0.06 +- 0.37 | 1.49 | 14.6 | 20.3 | -- |
| r109_bonded_stiff (gagKtheta = gagKomega = 10^4, gagKsigma = 10^3, 12 substeps) | 109 | 32.5 us | 2.70 +- 0.35 | 6.18 | 55.2 | 4.4 | -- |

"Bud height" is the membrane's mean height within 4 nm of the cluster's centre minus the mean
beyond 35 nm; the thermal roughness of this sheet is about 0.4 nm in that measure. "Sagitta" is the
assembled lattice's highest monomer above its lowest. Every run assembled its whole lattice, each
monomer bonded to the cluster, with no refusal (the acceptance was `always`); the sequence of
additions is the same in both modes of a lattice.

What the runs show:

- **The mechanics works end to end.** The seed binds the flat membrane with no strain, every
  addition arrives bonded and (bonded mode) unstrained, the bond forces act on the step, and the
  membrane follows the lattice as it grows: in `r109_rigid` the bud height tracks the growth curve
  (figure b) and ends at 4.4 nm against a 5.8 nm sagitta, with the 109 bonds carrying 62 kT, about
  0.6 kT each, which is what 4.5 pN/nm springs at 1 nm r.m.s. stretch cost. The 25-mer and 45-mer
  caps (sagitta 1 and 2 nm) deform the membrane by less than or about the thermal roughness: a cap
  of a 50 nm sphere needs about a hundred monomers at 4 nm spacing before its bud stands clear of
  the fluctuations on a 20 kT membrane.
- **The rigid lattice is lifted and drifts.** The membrane pulls the rigid body up by 1 to 5 nm
  (translation z, growing with the lattice) rather than wrapping it fully: the bonds' 4.5 pN/nm is
  soft next to the bending of the sheet, so the compromise sits between the flat sheet and the cap.
  The lattice also drifts laterally, 1 to 4 nm over the run, driven by the membrane's fluctuating
  force through the bonds; with no noise of its own it has nothing else to move it.
- **At `gagK* = 100` the bonded lattice is softer than the membrane and flattens.** Its sagitta
  drops from 5.8 to 1.5 nm on the 109-mer (2.1 to 1.1 on the 45-mer) at a lattice energy of 20 kT,
  a fifth of a kT per bond, and the membrane stays flat. 100 pN.nm/rad^2 on `theta` is 24 kT/rad^2:
  flattening a bond between neighbours 4 nm apart on a 50 nm sphere changes each `theta` by 0.04
  rad, 0.02 kT per angle, so the whole cap's curvature costs less than a kT to undo while the
  membrane would have to bend. A lattice that is to impose its curvature needs `gagKtheta` (and
  `gagKomega`) a hundred times larger, 10^4 pN.nm/rad^2 and more, at which `mobility * k * dt` on
  the rotations asks for `proteinAssemblyPropagateSubsteps` of 10 or so, or a smaller rotational
  mobility. This is the knob a Gag run has to set from the real lattice's bending stiffness; the
  rigid mode is its infinite-stiffness limit.
- **A stiff bonded lattice holds its curvature, and then differs from the rigid body only by its
  mobility.** `r109_bonded_stiff` (same file as `r109_bonded` with `gagKtheta = gagKomega = 10^4`,
  `gagKsigma = 10^3`; the setup raised the substeps to twelve) keeps a 6.2 nm sagitta at 4.4 kT of
  lattice energy and raises a 2.7 nm bud with 55 kT in its membrane bonds, against the rigid body's
  4.4 nm and 62 kT. The rest of the gap is the collective mobility: the rigid body moves at
  `mobility * F_total`, whatever its size, while a lattice of N subunits each with `mobility`
  moves as a whole at `mobility / N` times the same force, a hundred times slower here, so at
  50 us the stiff lattice is still rising toward the membrane (centroid z 0.6 nm against the rigid
  body's 2.6, `docs/figures/protein_assembly_r109_stiffness.png`). A rigid run that is to stand
  for a lattice of N monomers should set `proteinAssemblyMobility` to the monomer's value over
  N. The first attempt at this run, `r109_bonded_stiff_v1` with four substeps, is the unstable
  relaxation described in section 3: 3000 kT of locked-in lattice strain and a 6.3 nm sagitta
  that was a crumpled lattice, not a curved one.
- **Costs.** On this sheet the assembly adds little to a rigid run; the bonded mode's forces are
  six local energy differences per subunit per step and scale with the assembled count, about 20 %
  at 109 monomers. The whole-lattice energy (for `E_IdealizedProteinLattice`) is evaluated once per
  refresh.

## 6b. The 300 nm sheet, and how its resolution was chosen (2026-11-03)

The 100 nm runs above are clamped 50 nm from the cluster's centre, which is where a bending-only
sheet's response to a dome is cut off. `analysis/protein_assembly_plan.py` writes the parameters of
a larger run from the recorded resolution rules (docs/resolution_limits.md,
docs/mesh_force_substeps.md): `lFace` = the lattice's nearest-neighbour spacing clamped to [3, 5] nm
(4.2 nm for the 109-mer, so each monomer has its own control point; the mesh bound
`lFace <= lambda/3` is far away for a 50 nm bud); `diffConst = (5 / lFace)^2` so that `D lFace^2` and
with it the membrane's clock `Gamma(q) = D kc q^4 a / kT` are those of the 100 nm runs; `timeStep =
0.01 us`, the 5 % accuracy bound of the explicit bending step on a solid height-only sheet at that
`D lFace^2` (the stability bound of an in-plane or fluid run, `0.0025 (lFace/5)`, is a tenth of it);
no mesh-force substeps, which need the edge spring a solid sheet does not carry; and the proteins'
relaxation substeps left to the code (1 rigid, 119 for the stiff bonded lattice at this step). One
addition per 0.3 us, a frame per microsecond, 150 us.

`L300_109_rigid` (300 x 300 nm, 11 644 faces, six minutes on the Mac with eight threads):

| run | sheet | bud height, last 20 % (nm) | lattice sagitta (nm) | E_bond (kT) | rigid translation (nm) |
| --- | --- | --- | --- | --- | --- |
| r109_rigid | 100 nm, lFace 5, dt 0.001, 50 us | 4.39 +- 0.37 | 5.77 | 61.9 | (2.4, -3.3, 5.0) |
| L300_109_rigid | 300 nm, lFace 4.2, dt 0.01, 150 us | 11.94 +- 0.44 | 5.77 | 25.2 | (-10.1, -5.2, 13.1) |
| L300_109_bonded (stiff, 119 substeps) | 300 nm, lFace 4.2, dt 0.01, 150 us | 9.03 +- 0.45 | 6.18 | 41.1 | centroid z 7.8 (lattice energy 1.5 kT) |

The boundary matters as much as suspected. On the 300 nm sheet the whole lattice is lifted 13 nm
and the membrane over it rises with it, 12 nm above the far field (`--far 100` here) in a tent
100 nm across, with the bonds carrying less than half the strain of the 100 nm run; and it is still
rising at 150 us (6.9 nm at 30 us, 10.2 at 75, 12.9 at 150), where the 100 nm run had settled by
40 us. The 100 nm clamp was holding the dome down. What sets the tent's width on the larger sheet
is the sheet's own size: with the area constraint referenced to the starting area the sheet carries
no imposed tension, and a bending-only membrane has no length of its own to decay a dome's lift
over, so the clamp distance is the only scale. A run meant to stand for a membrane in a large,
tense bilayer needs a tension set explicitly (`relaxArea` below the free area for
`sigma = muS (A - A0) / A0`, or the elastic box's `elasticBoxTension` on a periodic sheet); its
decay length `sqrt(kc / sigma)` then replaces the clamp distance, and the result stops depending on
the box. That is the next run to make, not this one.

`L300_109_bonded` is the stiff bonded lattice on the same sheet, run on Rockfish (one exclusive
node, 48 threads, 67 minutes; the lattice forces are now evaluated in parallel over the subunits,
which is what makes 119 substeps per step affordable). It tells the same story as the rigid body,
delayed by its collective mobility: the lattice keeps its curvature (sagitta 6.2 nm, 1.5 kT of
lattice energy throughout) and rises with the membrane, 7.8 nm up at 150 us against the rigid
body's 13, with a 9 nm bud still growing (`docs/figures/protein_assembly_sheet_size.png` has the
four bud-height and lattice-height curves). Both 300 nm runs are far from steady state; a run that
is to report an equilibrium bud on a tense membrane needs the tension above and several hundred
microseconds, which is cluster work, and the planner writes its parameters.

## 6c. The 1 s run: one monomer per millisecond (submitted 2026-11-03)

The growth so far was fast next to the membrane: one monomer per 0.3-0.5 us against a bud-scale
relaxation of tens of microseconds. At one monomer per millisecond the membrane is at equilibrium
between additions and the pathway is a sequence of equilibria, which is the regime the minimizer
was built for and the dynamics can now be compared against. A second of simulated time on the
300 nm sheet is 10^8 steps at the 0.01 us step of section 6b, which rules that resolution out; the
choice is made by two bounds that pull the mesh size in opposite directions:

- the explicit bending step, stable to `0.03 (lFace / 5)^2` us and accurate to a few percent at a
  third of that (docs/resolution_limits.md), which wants a coarse mesh, and
- the explicit step on a bonded vertex, `16 D k_total dt / kT < 2` with the 16 the zone-corner
  mobility a control-point force sees, where `k_total` is the bond stiffness times the monomers
  sharing the vertex, about `0.28 lFace^2` pN/nm at 4 nm spacing and 4.5 pN/nm per bond, which
  wants a fine one: `dt < 1.9 / lFace^2` us.

They cross near `lFace` 8-9 nm, `dt` 0.03 us. A local scan (fast-assembled 109-mer, tension 0.1
pN/nm, `D = 1` since the clock is physical here, 400 us) at `lFace` 8 and 10 and `dt` 0.02, 0.03,
0.05 and 0.08 diverged nowhere by the guard's measure but went wrong past the estimate: at `lFace`
8, `dt` 0.05 lifted the lattice 22 nm where 0.02 and 0.03 gave 0-3; at `lFace` 10, `dt` 0.08 put
5300 pN.nm into the bonds where 0.02-0.05 held 330-420. So `lFace = 10` (2160 faces, five control
points across the lattice, inside the `lFace <= lambda/3` bound for the 29 nm tension length),
`dt = 0.03 us`, 3.3 x 10^7 steps, one addition per 33 333 steps, a frame per millisecond, the global
reservoir at 0.1 pN/nm (`analysis/protein_assembly_plan.py ... --lface 10 --dt 0.03
--keep-diffconst --tension 0.1 --add-time 1000 --total-time 1e6 --frame-time 1000`). For the
bonded run the relaxation substeps scale with `dt` (119 at 0.01 us would be 360 here), so its
mobilities are reduced a thousandfold, `1e-4` nm/(pN us) and `1e-5` 1/(pN nm us), which brings
them to one substep: the lattice's internal relaxation is then 1 us, still a thousandth of the
addition interval, and its collective drift `mobility / N` still covers 100 nm in the run.

Cost. The first timing of this configuration gave 9 ms per step on the Mac with threads barely
helping; a `sample` profile put 57 % of the step in `ProteinAssembly::relax()`, which re-finds every
monomer's nearest vertex each step through `Mesh::get_squared_distance_sp_and_v()`, and that
allocated a temporary `Matrix` for each of its 141 000 pairs. Without the temporary (same
arithmetic) the step is 3.8 ms with eight threads and 5.3 ms with one: 35 hours on the Mac for the
rigid run, expected 1.5-2 days on a Rockfish node, inside the partition's 3-day limit. Both runs
(`S1_109_rigid`, `S1_109_bonded`, in `/scratch4/mjohn218/yying7/slimed_assembly/runs/`) were
submitted on exclusive 48-core nodes with a 2000-step pre-flight that reports its own time, the
per-step banner filtered out of the log (it would be a gigabyte), and a 3-day limit; their
results are not in yet.

## 6d. Correction (2026-11-04): two defects in the bond coupling, and what they invalidate

The long runs of sections 6b and 6c exposed a steady vertical drift of the lattice and the
membrane over it: +0.1 nm/us on the 300 nm sheets (50 nm in 500 us with the tension on, still
linear), -0.1 nm/ms in the 1 s bonded run, and in the 1 s rigid run a sink that ended, at 60-96 ms,
in the signed bond's crossing branch running away (lattice 2.9 um below the sheet, run stopped by
the divergence guard). A lattice bound to a tense, clamped membrane has no force to do that with.
Two defects did it, both in how the bond acts on the membrane in the dynamics; the minimizer is
not affected by either.

1. **A vertex shared by several monomers felt only one of them.**
   `calculate_scaffolding_energy_force()` assigned the bond force into the vertex's
   `forceHarmonicBond` slot, so the last monomer bonded to a vertex overwrote the others, while
   every monomer kept its own reaction. The minimizer moves vertices by `forceTotal`, which was
   always summed; the Brownian step is driven from the slot. With 4 nm between monomers the
   membrane felt about two thirds of the lattice's force at `lFace` 5 and a sixth at `lFace` 10.
   The slot is summed now (`ProteinAssembly.MonomersSharingAVertexPullOnItTogether`).
2. **The membrane and the proteins were not stepped from the same forces.** The Brownian step was
   driven by the bond force evaluated before it, with every monomer freshly re-bound to its
   nearest vertex; the proteins were then moved by the force of the evaluation after it. The
   vertex just chosen as nearest is the one that had fluctuated closest, so its bond is compressed
   and pushes the membrane up; a step later the same vertex has regressed and pushes the lattice
   down with less. The difference is a net upward force on the pair at every step, proportional
   to the noise. Four 3 ms variants at `lFace` 10, `dt` 0.03 isolate it (lattice centroid, seed at
   1 nm): re-binding every step with thermal noise, 72 nm at 1.5 ms and linear, with either bond
   rule; membrane noise nearly off, 7 nm and settled; bound once, 9.5 nm and settled. The proteins
   now move by the reactions of exactly the forces the membrane was driven with
   (`ProteinAssembly::refresh_bond_forces()`, one simultaneous Euler step, the bond held fixed
   over the lattice's substeps), and the same variant sits at 2-5 nm at 1 ms.

Also new: `scaffoldingBondSigned = false` selects a plain harmonic bond on the distance, which
restores from either side where the minimizer's signed rule pushes a crossed lattice away with a
force that grows with the separation; the planner writes it. `proteinAssemblyRebindInterval`
(default 1, every step; 0 binds once) makes the re-binding rate a parameter.

**What this invalidates.** Every number in sections 6, 6b and 6c was produced with both defects.
The 100 nm results are the least affected, because the clamp 50 nm away bounded the drive (the
rigid 109-mer with the first fix alone reads 4.8 nm against 4.4), but they are not to be quoted
until re-run. The 300 nm results are wrong in substance: the 12 nm tent "still rising at 150 us",
and with it the conclusion of section 6b that a tensionless sheet lets the dome's lift grow with
the box, was the rectified drive, not the membrane; the tension runs rose the same way. The 1 s
runs are void. The re-runs with the corrected coupling are in section 6e, which also qualifies
the tensionless statement above.

## 6e. Corrected re-runs (2026-11-05)

Re-run on Rockfish with both fixes of section 6d, the plain bond and re-binding every step. All
109 monomers assemble in every run and nothing diverges. "Bud" is the membrane height at the
lattice's centre minus the far field, averaged over the second half of the time after the last
addition; the rigid lattice's own sagitta is 5.8 nm (rim radius 23.3 nm on the 50 nm sphere).

| run | sheet, `lFace`, `dt` | length | bud (nm) | `E_bond` (pN nm) |
|---|---|---|---|---|
| rigid | 100 nm, 5, 0.001 | 50 us | 5.1 +- 0.3 | 118 |
| bonded, stiff | 100 nm, 5, 0.001 | 50 us | 3.1, still rising | 167 |
| rigid | 300 nm, 4.2, 0.01 | 150 us | 5.5 +- 0.5 | 165 |
| rigid, tension 0.1 | 300 nm, 4.2, 0.01 | 500 us | 11.3 +- 0.6, flat from 350 us | 102 |
| bonded, tension 0.1 | 300 nm, 4.2, 0.01 | 500 us | 4.7 +- 0.5 | 107 |
| rigid, tension 0.1 | 300 nm, 10, 0.02 | 20 ms | 14.0 +- 2.9 | 116 |
| rigid, tension 0.1 | 300 nm, 10, 0.03 | 20 ms | 14.2 +- 2.3 | 153 |
| rigid, tension 0.1 | 300 nm, 10, 0.05 | 20 ms | 11.4 +- 3.0 | 396 |

**The drift is gone.** The short runs sit at the lattice's sagitta, where sections 6 and 6b had
12 nm and rising. The lattice now wanders instead of climbing: in the 20 ms runs the bud moves
between 9 and 18 nm with no trend after assembly, and the lattice slides about 30 nm sideways
across the frozen mesh.

**The 14 nm bud under tension is the membrane, not a drive.** A rigid cap leaves its rim with
slope 0.53, and a tense sheet returns that slope to flat over sqrt(kc/sigma) = 28.9 nm. With no
net force on the cap the outer membrane is h(r) = A K0(r/xi), A = slope xi / K1(a/xi) = 17.9 nm,
which puts the rim 10.0 nm above the far field and the centre at 15.8 nm. The time-averaged
profile about the lattice centre (`dt` 0.02, 61 frames after 14 ms) reads 13.4 nm at the centre,
5.9 nm at r = 35 nm against 5.6, and 3.3 nm at 55 nm against 2.3. The 500 us run on the fine mesh
is on its way there (11.3 nm); the long-wavelength part of the profile needs milliseconds.

**Tensionless sheet: section 6d overstated the retraction.** The 12 nm tent of section 6b was the
rectified drive, and the corrected 150 us run shows 5.5 nm. But the same small-slope argument
with no tension gives a logarithmic outer profile that the clamp ends, a rim lift of about
slope a (ln(R_box/a) - 1/2) = 16 nm on this sheet, growing with the box. That is a prediction;
no corrected run is long enough to test it.

**Time step at `lFace` 10.** The bond energy is the sensitive quantity: 116 at `dt` 0.02, level
with the fine-mesh runs (102 to 118), 153 at 0.03 and 396 at 0.05, with the largest bond stretch
1.8, 2.7 and 3.5 nm. The bud height does not separate the three within its noise. `dt` 0.02 is
the largest step that leaves the bonds at their fine-mesh energy, which is the bonded-vertex
bound 1.9 / lFace^2 of section 6b.

**Cost.** 3000 steps at `lFace` 10 took 22.2, 16.1, 14.2, 13.6 and 23.1 s on 1, 4, 8, 16 and 48
threads, and the 20 ms runs averaged 5.4 to 6.4 ms a step on 8 threads. A profile of the full
lattice put a quarter of a serial step in the per-step nearest-vertex search, which read every
coordinate through an out-of-line accessor and ran on one thread. It now packs the coordinates
once and runs over the monomers in parallel; the trajectory is bit-identical and the search
leaves the profile. In bonded mode 70 % of a serial step is `lattice_forces()`, most of it
allocation of temporaries inside the interaction energy; that is not addressed.

**The 1 s runs** are staged with `dt` 0.02 (5e7 steps, one addition per 50 000, a frame per
1000 us, tension 0.1, 16 threads). The rigid run is expected to need 50 to 60 h. The bonded run
at its measured 10.6 ms a step would reach about 0.5 s inside the partition's 3-day limit.

## 9. Faster lattice forces, and a step that does not care about the stiffness (2026-11-10)

The bonded mode's cost was the lattice force, and its time step was the lattice's stiffness: the
1 s run of section 6e took its bonded mobility 1000 times below the rigid run's so that one Euler
substep would hold. Two changes, both behind keys, address the two limits separately.

**Closed-form forces (`proteinAssemblyLatticeForces = analytic`, the default now).** The central
differences cost twelve energy evaluations per subunit, each a scan of every interaction with
string-keyed map lookups and `Matrix` temporaries: 70 % of a serial bonded step was allocation. The
kernel in `include/dynamics/Lattice_kernel.hpp` evaluates each active interaction once, in doubles,
from terms cached at setup (local interface and reference vectors, rest values), and returns the
energy with the gradient at the six points (two COMs, two interfaces, two reference points): the
bond's unit vector for sigma, `-(b_hat - cos a_hat) / (|a| sin)` for the angles, formed as
`(theta - theta0) / sin` times the vector so that it stays finite at the lattice's rest angle pi,
and Blondel and Karplus' dihedral gradients for omega (and phi), with the sign of `safe_dihedral()`.
Since every point rides rigidly on its subunit, the force on a subunit is minus the sum of its
points' gradients and the torque about its COM is minus the sum of lever arm cross gradient. It
agrees with the differences it replaces to 1e-5 of the largest force on a strained lattice in both
torsion conventions (`ProteinAssembly.AnalyticLatticeForcesMatchCentralDifferences`), and with its
own differences at h = 1e-6 to 1e-9. Nothing else changes: same energy, same step.

**One linearly implicit step (`proteinAssemblyLatticeIntegrator = implicit`).** Backward Euler for
the active subunits, `x1 = x0 + dt M G(x1)`, with `M = diag(mobility, rotationalMobility)` per
subunit and `G` the lattice force and torque plus the membrane's force on the COMs, held over the
step as in the explicit scheme. One Newton iteration from `x0` (`proteinAssemblyImplicitNewtonIterations`;
a second changes the lattice energy after 3000 steps by 2e-5 of itself) solves `(I + dt S H S) y = dt S G`,
`S = sqrt(M)`, `H = -dG/dx`, by conjugate gradients with `H v` from one directional difference of
`G`, so nothing is assembled and each CG iteration costs one lattice force evaluation (35 us for
262 interactions). Rotations are rotation vectors composed onto the start frame. The step is
stable at any `mobility * k * dt`: a stiff 109-mer (`gagK* = 10^3 / 10^4`) at the physical
mobility 0.1 and dt 0.02 us, where `mobility * k * dt = 120` and the explicit step needs 238
substeps, grows at zero energy in one step per time step and recovers a stretched bond in five
(`ProteinAssembly.TheImplicitStepHoldsAStiffLatticeAtAnyMobility`); at `mobility * k * dt = 0.03`
it agrees with the explicit step in 50 substeps to 5e-4 nm, the first-order difference between the
two (`ProteinAssembly.TheImplicitStepAgreesWithAConvergedExplicitOne`).

**Cost, 300 nm sheet at `lFace` 10, dt 0.02, tension 0.1, 109-mer complete, 3000 steps on 8 threads
of the Mac** (the 1 s run's resolution; start-up 0.2 s included in every row):

| scheme | mobility | substeps | wall (s) | lattice cost per step |
|---|---|---|---|---|
| rigid (no lattice) | 0.1 | 1 | 10.0 | 0 |
| finite differences, explicit | 1e-4 | 1 | 19.1 | 3.0 ms |
| analytic, explicit | 1e-4 | 1 | 11.1 | 0.4 ms |
| analytic, implicit (tolerance 1e-4) | 1e-4 | 1 | 11.5 | 0.5 ms (5 CG iterations) |
| analytic, explicit | 0.1 | 238 | 108.7 | 33 ms |
| analytic, implicit (tolerance 1e-4) | 0.1 | 1 | 17.4 | 2.5 ms (70 CG iterations) |
| analytic, implicit (tolerance 1e-6) | 0.1 | 1 | 20.2 | 3.4 ms (102 CG iterations) |
| analytic, implicit (tolerance 1e-4) | 1.0 | 1 | 29.3 | 6.4 ms (198 CG iterations) |

So the closed-form kernel alone makes the bonded step 1.7 times faster at the 1 s run's settings
(6.0 to 3.4 ms, against 3.0 for the rigid run), and the implicit step makes the physical mobility
affordable: 1.8 times the rigid step instead of 12. The CG count grows as the square root of
`mobility * k * dt` (70 at 120, 198 at 1200), because the lattice's rigid-body modes
have zero stiffness: the system's condition number is `1 + mobility * k_max * dt` whatever the
preconditioner, and a block-Jacobi one does not change it. Parallelising the force over
interactions made it slower (54.9 s against 31.5 s at tolerance 1e-6 with two Newton iterations:
262 interactions are too few for a parallel region a hundred times a step). The tolerance hardly matters to the result (lattice energy after
3000 steps 1.92506 at 1e-6, 1.92507 at 1e-4, 1.92511 at 1e-3).

**What the physical mobility changes.** With the mobility 1000 times too low the lattice relaxes
1000 times too slowly: over the 60 us runs above its strain energy averages 0.11 pN nm, against
2.5 to 2.9 at mobility 0.1 and 1.0 (bond energy 143 against 129 to 153). The stiff lattice of
the 1 s bonded run is in effect a rigid body that happens to be solved with bonds; a bonded run
that means to let the lattice deform under the membrane needs the physical mobility, and so the
implicit step.

**Accuracy against the explicit scheme on the coupled problem.** The stiff 109-mer on the 100 nm
sheet (`lFace` 4.2, dt 0.01 us, mobility 0.1, so `mobility * k * dt = 59`, no tension), grown in
0.5 us and run to 30 us with the same membrane noise, once with the explicit step in the 119
substeps it needs and once with the implicit step (50 CG iterations a step): the monomers'
positions differ by at most 0.002 nm during the growth and 0.0004 nm afterwards, the lattice
energy by 0.1 % (14.73 against 14.73 pN nm averaged after assembly, bond energy 237.3 against
237.5), and the trajectories of the bud are indistinguishable. The explicit run took 57 s, the
implicit 14 s.

**Where to go for more.** The remaining cost at high mobility is the CG count, set by the rigid
modes. Splitting the lattice's motion into its rigid-body part (six degrees of freedom, explicit
at the collective mobility, driven by the total membrane force and torque, as the rigid mode does)
and an internal deformation solved implicitly with the rigid modes projected out would bound the
condition number by `k_max / k_min_internal` and make the count independent of the mobility; in
the stiff limit the internal part is small and the lattice becomes the rigid mode with elastic
corrections. The speed-ups measured on the 1 s run itself are in
`docs/protein_assembly_lattice_speedup.md`. The lattice force itself, 35 us, is now about the cost of 262 interactions' worth of
trigonometry and could halve with the rotations cached per subunit, but it no longer leads.

## 10. The bond on the surface instead of on a vertex (2026-11-30)

### 10.1 Why

The membrane-monomer bond of sections 1 to 9 ends on the monomer's nearest **control point**. That
ties the coupling to the mesh. With 4 nm between monomers and 20 nm between control points, the 109
monomers of the cap hang from 14 vertices, up to 11 on one (section 10.5, figure, left). Springs
of rest length `lbond` = 9 nm that meet in one point want their other ends on a sphere of radius
9 nm about it: a curvature that is neither the lattice's 50 nm nor the membrane's, and a bond
energy that a monomer cannot relax by moving, because its neighbours on the same vertex pull the
vertex the other way. The implicit-assembly campaign measured the result as a bond energy of 63 kT
at lFace 20 against 30 kT at lFace 10 and a cap whose height no longer depended on the lattice
stiffness (analysis/implicit_assembly/production_table.md). Even at lFace 10 the 109 monomers
share 34 vertices.

### 10.2 What the bond ends on now

**The surface bond is the default since 2026-12-01** (`Param::scaffoldingBindingSite = "surface"`),
for every driver that has a scaffolding bond: the dynamics, the assembly and the minimizer. A
parameter file written before that date ran the vertex bond without saying so and needs
`scaffoldingBindingSite = vertex` to reproduce its run. In the minimizer the foot points are
re-found where the nearest vertex was: at setup, on restart, and every
`propagateScaffoldingInterv` (7) iterations from iteration 1000 on. On the wrapped 392-mer start
of `RunDriversFlatTest` the total rises after the first step (5313 to 5946 pN nm) and falls from
the second row on (4873 after twelve iterations, mean force 24 to 10 pN). That rise is the
minimizer's spring-constant ramp, which takes `k` from 4.5 to 5.92 pN/nm after the first step
(bond energy 3355 to 4288 pN nm), not a re-binding: there is none in the first 1000 iterations.
(Corrected 2026-12-01; an earlier version of this paragraph blamed a per-iteration re-binding
that does not exist. Details in `docs/surface_binding.md`, section 5.2.)
Tests that are about the vertex bond (`ScafCovHarmonicBond`, two of `ProteinAssembly`, the legacy
driver test) now ask for it by name.

`scaffoldingBindingSite = surface` bonds every monomer to the closest point of the **Loop limit
surface**, the surface the bending energy is integrated over, stored as a face and barycentric
coordinates `(b0, b1, b2)` on its three corners:

    x(f, b) = sum_k w_k(b) X_k                        X = the control points of face f
    E_i     = (k / 2) (|x(f_i, b_i) - p_i| - l)^2
    F_k     = w_k F                                   the nodal force of a force F acting at x

The weights `w_k(b)` are the shape functions of the face's patch at `b`, a function of the
valences of its corners and of `b` alone (`include/mesh/Limit_surface_point.hpp`):

- a regular face (6, 6, 6): the quartic box spline over its 12 control points;
- one extraordinary corner: Stam's recursion. The point lies at level `d = floor(-log2(1 - b_EV))`
  in one of that level's three regular children, and its weights are that child's box spline
  composed with the chain `P_c Abar (P4 Abar)^d` (20 levels are tabulated; closer than `2^-20` of
  the face to the extraordinary corner the point is the corner, on the limit mask
  `x/2 + sum(neighbours) / (2N)`);
- several extraordinary corners, which is every face an edge flip makes: one subdivision of the
  face's own control net (`MultiPatchTable`) splits it into three corner children and a regular
  centre, and the point lies in one of them.

So the bond acts on up to 18 control points with weights that sum to one: force and torque on the
membrane are exactly minus those on the monomer. The **closest point** is found by a
Levenberg-Marquardt projection confined to the triangle (`Mesh::closest_point_on_face()`: plain
Gauss-Newton drops the curvature term and oscillates on a creased patch), started on the flat
triangle nearest the monomer among the faces around its nearest control point, and walked across
an edge or a corner whenever the projection is pinned there and the face beyond is closer
(`Mesh::walk_to_closest_surface_point()`). Because the foot point minimises the distance, the
gradient of `E_i` at fixed `(f, b)` is its whole gradient (the envelope theorem): the nodal force
is conservative as long as the foot point is re-found every step, exactly as the nearest-vertex
rule was.

**Re-binding** is on the schedule the vertex bond had: `proteinAssemblyRebindInterval` iterations
(1, the default: every step; 0: once, when the monomer is added). Between two searches the bond is
to a material point of the membrane and has a tangential component.

**Resolution.** `scaffoldingBindingResolution = n >= 1` moves the foot point to the nearest node
(in space) of the barycentric lattice `(i, j, k) / n` of its face; `0` (the default) is the
continuous closest point. `n = 1` allows only the corners, that is, one site per vertex as before
but on the limit surface rather than on the control point, which separates the two differences
between the old and the new bond in the benchmark below.

### 10.3 Edge flips

Under the vertex bond a flip moved no vertex and the bond did not care. A surface point does care:
its face may be one of the two the flip retriangulates, and the limit surface of every face around
the four vertices of the flip changes with their valences.

- **The carry** (`Mesh::scaffolding_carry_after_flip()`). A point bound to one of the two
  retriangulated faces is put at the point of the two new triangles closest to where it was on the
  surface (and, with the foot point re-found every step, walked from there to the point closest to
  its monomer, which is what the bond energy is a function of). A point bound to another face of
  the flip's patch keeps its face and `(b0, b1, b2)`; only its weights are rebuilt, because that
  face's control net is no longer the one they were computed for.
- **The trial** (`Mesh::evaluate_edge_flip()`). The bond energy of the points bound to the patch is
  part of the Metropolis difference (`EdgeFlipDelta::scaffolding`): the trial flips, carries,
  prices, flips back and puts the bindings back as they were. An accepted flip repeats the carry.
- **Corner order.** A face can come back from a flip that was tried and undone as the same triangle
  listed from a different corner. The barycentric coordinates are therefore keyed by vertex
  (`ScaffoldSurfaceBinding::corner`), not by position in the face's corner list.

### 10.4 Tests

`tests/test_surface_binding.cpp` (13 tests): valence 6 pushed through Stam's recursion is the box
spline to 1e-12, which pins the child layout; weights sum to one and the tangents match finite
differences for valences 4 to 8 and on a flipped mesh; on an icosphere scrambled by flips, the
surface evaluated from either side of every edge agrees to 1e-9 along all of it and every corner
lands on the limit mask from every face around it; the closest point is closer than every sampled
neighbour and stationary; the nodal force is minus the finite-difference gradient at held bindings
(1e-6) and with the foot points re-found (1e-4), and balances the reaction in force and torque; the
resolution snaps to the lattice; a trial flip prices the bond and restores every binding to the
bit; after a sweep every binding carries the weights of the control net its face has now; on a
20 nm sheet the 25-mer's monomers each get their own foot point, directly above them, where the
vertex bond gives them four vertices to share; and the driver runs a fluid sheet with surface-bound
monomers end to end. The vertex bond is untouched: the benchmark's vertex run reproduces the
campaign's trajectory byte for byte (below).

### 10.5 Benchmark: lFace 20 nm on the 300 nm sheet

The lFace 20 production run of the implicit-assembly campaign (300 nm clamped sheet, dt 0.06 us,
2 wall substeps, in-plane dynamics, bonded 109-mer with the implicit lattice step, one monomer per
37 us so the lattice is complete at 4 ms) with only the binding changed, 20 ms each (10 ms for the
two fluid runs, whose flip sweep makes a step four times dearer), statistics over the second half.
Scripts in `analysis/surface_binding/` (`make_runs.py`, `run_local.sh`, `report.py`), runs in
`~/slimed_runs/surface_binding/benchmark/`, full table in
`analysis/surface_binding/figures/benchmark_table.md`. One seed per row unless stated; the two
seeds of the campaign differ by 0.02 nm in cap height at lFace 10 and 0.4 nm at lFace 20 over this window.

| run (K = 1000 unless stated) | cap above its rim (nm) | E_bond (kT) | E_lattice (kT) | binding sites of 109 | most monomers on one site | bond length (nm) | bond tilt (deg) | lattice radius (nm) |
|---|---|---|---|---|---|---|---|---|
| **lFace 20, vertex bond** | 2.80 ± 0.30 | 65.2 ± 4.2 | 0.8 | 14 | 10.8 | 9.11 ± 1.04 | 36.8 | 50.4 |
| **lFace 20, surface bond** | 4.76 ± 0.34 | 9.7 ± 2.4 | 2.0 | 109 | 1 | 9.00 ± 0.40 | 5.9 | 52.1 |
| lFace 20, surface bond, K = 100 | 2.74 ± 0.49 | 4.8 ± 1.5 | 9.5 | 109 | 1 | 9.00 ± 0.27 | 3.8 | 87.4 |
| lFace 20, surface bond, K = 10000 | 4.94 ± 0.32 | 11.1 ± 2.9 | 0.4 | 109 | 1 | 9.00 ± 0.42 | 6.2 | 50.2 |
| lFace 20, surface bond, 1 interval per edge | 4.65 ± 0.40 | 65.7 ± 4.5 | 1.3 | 14 | 10.7 | 9.12 ± 1.05 | 37.2 | 50.9 |
| lFace 20, surface bond, 4 intervals per edge | 4.76 ± 0.34 | 10.0 ± 2.4 | 1.9 | 101.5 | 2 | 9.00 ± 0.40 | 12.9 | 52.0 |
| lFace 20, surface bond, edge flips (5-10 ms) | 4.67 ± 0.34 | 10.3 ± 2.5 | 2.1 | 109 | 1 | 9.00 ± 0.41 | 6.1 | 52.3 |
| lFace 20, vertex bond, edge flips (5-10 ms) | 2.74 ± 0.29 | 64.7 ± 4.5 | 0.8 | 14 | 10.8 | 9.10 ± 1.04 | 36.8 | 50.5 |
| campaign, lFace 10, vertex bond (2 seeds) | 3.76, 3.78 ± 0.34 | 30.0, 29.6 ± 4.5 | 1.6 | 34.5 | 6.2 | 9.04 ± 0.71 | 24.8 | 52.0 |

(± is the standard deviation over the frames of the window, not an error of the mean. Bond tilt is
the mean angle between a bond and its monomer's own outward normal. The lattice radius is that of
the sphere fitted through the monomers, 50 nm as built.)

![cap height and bond energy](figures/surface_binding_benchmark_series.png)

![where the bonds end](figures/surface_binding_sites.png)

What the numbers say:

- **Every monomer has its own foot point, and the bond energy falls from 65 to 10 kT.** With the
  surface bond the bonds are 9.00 ± 0.40 nm long and within 6 degrees of the monomers' normals;
  with the vertex bond they are 37 degrees off, fanning out from 14 vertices. The lFace 10
  campaign runs, which were the reference until now, carry the same artefact at half strength
  (34 sites, 25 degrees, 30 kT).
- **The cap is 4.8 nm high, not 2.8.** A membrane one bond length outside the 50 nm lattice is a
  sphere of radius 59 nm, whose sagitta over the lattice's 23.3 nm radius is 4.8 nm; the surface
  bond gives 4.76 ± 0.34 (K = 1000) and 4.94 ± 0.32 nm (K = 10^4). That is a geometric estimate
  of the expected value, not a fit, and the measured "cap" is an average over a 5 nm disc and a
  10 nm annulus, so agreement to a few per cent is as much as it can claim. The vertex bond gives
  2.8 nm at lFace 20 and 3.8 nm at lFace 10: both were low.
- **The dependence on the lattice stiffness is back.** 2.74 / 4.76 / 4.94 nm at K = 100 / 1000 /
  10^4, the soft lattice flattened to a fitted radius of 87 nm. The campaign's vertex-bound lFace
  20 runs gave 2.9 to 3.1 nm for every K.
- **The two differences between the old and the new bond do different things.** The run with one
  interval per edge keeps one site per vertex (14 sites, 65.7 kT, 37 degrees, as the vertex bond)
  but puts the site on the limit surface instead of on the control point, and its cap is already
  4.65 nm. So the height deficit of the vertex bond comes with the control net being the thing
  bonded (on a dome the control points lie outside the surface they define), while the bond
  energy and the tilt come with the sharing of sites. This is one run per variant; the split is
  what the table shows, not a derivation.
- **A 5 nm lattice of sites is enough.** Four intervals per edge is indistinguishable from the
  continuous closest point in cap height and bond energy (10.0 against 9.7 kT), with twice the
  tilt (12.9 degrees).
- **Edge flips.** The fluid sheet with surface-bound monomers ran its 10 ms with 69 955 flips
  accepted of 198 106 attempts (35.3 %, against 36.4 % with the vertex bond, whose flips do not
  see the bond), a mean accepted dE of +0.006 kT, and the same cap height and bond energy as the
  frozen mesh. No binding was lost.
- **The far-field bud height still wanders** (9.1 ± 1.4 nm here against 2.2 ± 1.7 for the vertex
  bond in the same window, and 8.3 for the campaign's second vertex seed): that observable is set
  by the slow frame-scale undulation, as the campaign found, and one seed per variant says nothing
  about it.
- **Cost.** Alone on a core a step is 3.9 ms with the vertex bond and 5.7 ms with the surface bond
  (109 closest-point searches, each a scan of the control points and a few projections). In the
  benchmark, eight runs sharing ten cores, 163 against 115 steps/s. A search warm-started from the
  previous foot point would remove most of it; it is not done because the stateless search makes
  the bond a function of the configuration alone.
- **The vertex bond is unchanged.** The benchmark's vertex run reproduces the campaign's
  `p_L20_K1000` mesh trajectory byte for byte over all 1002 frames.

Not measured here: the rigid mode, and the Metropolis addition, which prices a trial monomer with
the surface bond but was not exercised. The second seed and lFace 10 are section 10.6.

### 10.6 The same on a 10 nm mesh, and a second seed (2026-11-30)

The lFace 10 production runs of the campaign (dt 0.03 us, 3 wall substeps, same seeds; the input
differs from the campaign's only in `maxIterations` and the binding site) with the surface bond:
K = 100, 1000, 10^4 and the second seed at K = 1000, 20 ms each, plus the second seed of the lFace
20 surface run. The vertex-bond partners are the campaign's own runs, over the same 10 to 20 ms
window (`analysis/surface_binding/mesh_report.py`, table `figures/mesh_table.md`). All runs
finished finite with 109 of 109 monomers.

| K | lFace | bond | cap above rim (nm) | E_bond (kT) | sites of 109 | bond length (nm) | tilt (deg) | lattice radius (nm) |
|---|---|---|---|---|---|---|---|---|
| 100 | 10 | vertex | 2.33 ± 0.39 | 26.7 | 34.4 | 9.05 ± 0.67 | 23.9 | 83.6 |
| 100 | 10 | surface | 2.04 ± 0.47 | 6.8 | 109 | 9.01 ± 0.33 | 5.0 | 110.6 |
| 100 | 20 | vertex | 2.71 ± 0.38 | 60.1 | 14.5 | 9.11 ± 1.00 | 35.8 | 55.5 |
| 100 | 20 | surface | 2.74 ± 0.49 | 4.8 | 109 | 9.00 ± 0.27 | 3.8 | 87.4 |
| 1000 | 10 | vertex | 3.76 ± 0.33, 3.78 ± 0.35 | 30.0, 29.6 | 34.5 | 9.04 ± 0.71 | 24.8 | 52.0 |
| 1000 | 10 | surface | 4.36 ± 0.34, 4.37 ± 0.34 | 13.8, 14.0 | 109 | 9.00 ± 0.48 | 7.4 | 53.1 |
| 1000 | 20 | vertex | 2.78 ± 0.32, 3.20 ± 0.29 | 65.5, 61.7 | 14.0 | 9.11 ± 1.04 | 36.8 | 50.4 |
| 1000 | 20 | surface | 4.76 ± 0.34, 4.75 ± 0.31 | 9.7, 9.3 | 109 | 9.00 ± 0.40 | 5.9 | 52.1 |
| 10^4 | 10 | vertex | 3.89 ± 0.32 | 30.9 | 34.5 | 9.04 ± 0.72 | 25.0 | 50.2 |
| 10^4 | 10 | surface | 4.60 ± 0.33 | 15.6 | 109 | 9.00 ± 0.51 | 7.8 | 50.3 |
| 10^4 | 20 | vertex | 2.89 ± 0.33 | 64.2 | 14.0 | 9.11 ± 1.04 | 36.8 | 50.0 |
| 10^4 | 20 | surface | 4.94 ± 0.32 | 11.1 | 109 | 9.00 ± 0.42 | 6.2 | 50.2 |

Two numbers in a cell are the two seeds; ± is the standard deviation over the frames of the window.

![Cap height and bond energy against stiffness, two meshes and two bindings](figures/surface_binding_mesh_cap_vs_stiffness.png)

![Cap height against time at K 1000, every seed](figures/surface_binding_mesh_series.png)

- **The meshes are closer, not equal.** At K = 1000 the two meshes differed by 0.98 nm with the
  vertex bond (3.76 against 2.78, the coarse mesh lower) and differ by 0.40 nm with the surface
  bond (4.36 against 4.76, the coarse mesh now *higher*); at K = 10^4, 1.00 nm against 0.34 nm.
  The soft lattice is the exception: at K = 100 the gap went from 0.38 to 0.70 nm, with the
  lattice flattened to a fitted radius of 111 nm on the fine mesh and 87 nm on the coarse one.
- **The remaining gap is not noise.** With the surface bond the two seeds agree to 0.01 nm on
  either mesh (the lFace 20 vertex seeds differed by 0.42 nm), so 0.40 nm is a mesh effect.
- **The 10 nm runs of the campaign were low too**, as 10.5 inferred: 3.76 to 4.36 nm at K = 1000,
  3.89 to 4.60 at K = 10^4, with the bond energy halved (30 to 14 kT).
- **Where the meshes differ.** The time-averaged profile of the limit surface about the lattice
  axis (below) lies on the 59 nm sphere, a membrane one bond length outside the as-built lattice,
  out to 17 nm on the 10 nm mesh, then peels off it inside the lattice's edge (the outermost bond
  ends 26.5 nm from the axis) and levels out 7.4 nm below the apex. On the 20 nm mesh it is
  steeper than that sphere between 8 and 22 nm and levels out 9.4 nm below. The foot points of
  the bonds, the same 109 points of the membrane on either mesh, say the same: the outer ones
  (beyond 19 nm) lie 4.40 / 4.66 nm below the inner ones (within 6 nm) at K = 1000 / 10^4 on the
  10 nm mesh and 5.00 / 5.19 nm on the 20 nm mesh, where a 59 nm sphere through the same points
  gives 4.9 / 5.0 nm. So the fine mesh is 5 to 10 % under that sphere and the coarse one 0 to 4 %
  over it. The sphere is an estimate, not the answer (the bond fixes a distance, not a direction,
  and the lattice at K = 1000 has itself opened to 52 to 53 nm), so this does not say which mesh
  is right; a 20 nm mesh has about seven control points under the lattice and cannot make the
  turn at its edge that the 10 nm mesh shows. That reading is mine and not tested.
- **The bond energy rises on the finer mesh** (9.7 to 13.8 kT at K = 1000), with a wider bond
  length distribution (0.40 to 0.48 nm): opposite to the vertex bond, where it fell with the
  number of shared sites.
- **Cost at lFace 10.** 10 ms a step with the vertex bond, 13 ms with the surface bond (2000-step
  runs, two at a time).

![The membrane under and around the lattice at K 1000](figures/surface_binding_mesh_profile.png)

Animations of every run of 10.5 and 10.6 (two-panel side cut and height map, 3D side view,
top-down map, the three the campaign made) are in `analysis/surface_binding/figures/gifs/`
(`analysis/surface_binding/make_gifs.sh --all`); with the surface bond the bond lines end on each
monomer's own point of the limit surface, read from the `bound_x/y/z` columns.

Not measured: lFace 5, which is what would say whether the 10 nm result is converged (the campaign
dropped it for cost: dt 0.005, about 50 ms a step); and whether the frame tension, which the
campaign found to depend on the mesh (0.6 against 0.14 pN/nm at lFace 10 and 20), accounts for part
of the 0.4 nm.

## 11. Other lattices: the cracked cap and the dense GagR50 lattices (2026-12-01)

Yue asked for the lFace 20, 300 nm dynamics with three lattices (the cracked 156-mer cap, and
`data/csv/GagR50_392.csv` and `GagR50_796.csv`) at gagK* = 100, 1000 and 10^4, 72 h each on
Rockfish, with the surface bond as the default. The two GagR50 lattices did not run as the
109-mer did, for two reasons that the code now handles.

### 11.1 The interface distance must fit the lattice

| lattice | monomers | spacing (nm) | bonds within 1.5 x shortest | degree 1/2/3/4/5 | polar angle | rim radius | depth |
|---|---|---|---|---|---|---|---|
| `GagR50S_109.csv` (sections 9, 10) | 109 | 3.8 to 5.1, mean 4.2 | 262 | | 27.8 deg | 23.3 nm | 5.8 nm |
| cracked cap (reference JSON) | 156 | 4.5 to 5.2, mean 4.75 | 413 (16 broken) | | 37.1 deg | 30.1 nm | 10.1 nm |
| `GagR50_392.csv` | 392 | 2.3 to 2.8, mean 2.56 | 595 | 9 / 63 / 243 / 59 / 18 | 50.5 deg | 38.6 nm | 18.2 nm |
| `GagR50_796.csv` | 796 | 2.3 to 2.8, mean 2.56 | 1212 | | 71.0 deg | 47.3 nm | 33.7 nm |

The lattice built from a point cloud puts the two interfaces of a bond
`proteinAssemblyInterfaceDistance` from either centre along it. The default, 1.5 nm, is more than
half of a 2.3 to 2.8 nm bond: the interfaces cross, sigma points backwards and the angles measured
against it are undefined. Every GagR50 run with it diverged within a few hundred steps, at any K,
any growth rate and at dt 0.01 as well as 0.06. `build_in_memory_lattice()` now refuses an
interface distance of half the shortest bond or more
(`ProteinAssembly.AnInterfaceDistancePastHalfTheShortestBondIsRefused`). The sweep uses 0.9 nm for
the GagR50 lattices: the same 0.36 of the mean spacing as 1.5 nm is of the 109-mer's 4.2 nm. That
proportion is my choice; 0.6 nm also ran. The cracked cap carries its own interfaces in its
reference JSON (1.5 of 4.75 nm).

### 11.2 A cap on the implicit step

With 0.9 nm the K = 100 and 10^4 runs finished and both K = 1000 runs still diverged, at the same
place: the 290th monomer, at one monomer per 5 steps and per 50 steps alike. A monomer that closes
a ring is placed at the mean of what its assembled neighbours predict (`placement_of()`), and on a
lattice that has deformed the predictions differ: by 0.1 to 0.17 nm for most closures, 0.31 nm for
one, and 0.64 nm for monomer 166, bonded to 157 (2.60 nm) and 384 (3.31 nm, one of the 46 pairs
between 3.0 and 3.45 nm that the 1.5 x shortest cutoff also takes as bonds). Its strain at
placement is 669 pN nm. The conjugate-gradient solve of the next step is well conditioned
(curvature 6 to 25 along every direction, no negative curvature) and moves monomer 157 by 0.94 nm:
correct for the linear model, but the interface bonds have rest lengths of 0.5 to 1.5 nm, so the
state it lands in is outside the model and the lattice energy goes from 148 to 4.6e4 pN nm in ten
steps. More Newton iterations (2, 4, 8) do not help. The explicit step is not an alternative: its
stability count is 21 / 209 / 2082 substeps at K = 100 / 1000 / 10^4.

`proteinAssemblyImplicitMaxStep` (nm, default 0 = off) caps what one implicit step may move a
subunit: that many nm along each axis, and that many nm of interface travel in rotation
(`cap / proteinAssemblyInterfaceDistance` rad per axis). The conjugate-gradient iteration stops
where the accumulated step first reaches the cap (Steihaug's truncation), which is a descent step
of the same quadratic model; the closure then relaxes over the next few steps. With the cap never
reached the step is bit-identical to the uncapped one. Tests:
`ProteinAssembly.TheImplicitStepCapParsesAndIsOffByDefault`,
`ACappedImplicitStepStaysInsideTheCapAndStillRelaxes`,
`ACapThatIsNotReachedLeavesTheImplicitStepBitIdentical`. The run prints how many steps stopped at
the cap.

Smoke runs (one monomer every 5 steps, 3000 steps after the last; `analysis/lattice_sweep`,
`--set smoke`; lFace 20, dt 0.06, cap 0.1 nm) all finish finite:

| run | steps at the cap | lattice fitted radius (nm) | lattice depth (nm) | bond (nm) | E_bond | E_lattice (pN nm) |
|---|---|---|---|---|---|---|
| crack156, K 100 | 2 of 3780 | 187 | 4.1 | 8.91 ± 0.29 | 41 | 107 |
| crack156, K 10^4 | 0 | 51.7 | 10.6 | 8.91 ± 0.70 | 188 | 16 |
| gag392, K 100 | 6 of 4960 | 160 | 2.3 | 8.99 ± 0.19 | 20 | 60 |
| gag392, K 1000 | 11 | 108 | 8.1 | 9.02 ± 0.28 | 48 | 220 |
| gag392, K 10^4 | 1 | 55.5 | 16.2 | 9.04 ± 0.45 | 144 | 66 |
| gag796, K 100 | 61 of 6980 | (flat) | 2.9 | 9.01 ± 0.17 | 56 | 216 |
| gag796, K 1000 | 137 | 96 | 15.5 | 9.03 ± 0.28 | 116 | 843 |
| gag796, K 10^4 | 7 | 57.5 | 29.4 | 9.05 ± 0.58 | 511 | 547 |

At K = 1000 on gag392 the cap at 0.05 / 0.1 / 0.2 nm is reached on 79 / 11 / 3 steps and the final
lattice energy is 233.0 / 232.4 / 232.2 pN nm. These runs grow the lattice 120 times faster than
the production runs and say nothing about the production shapes, only that the three-coordinated
lattices at K = 100 flatten almost completely within 0.3 ms while the K = 10^4 ones keep their
curvature and the membrane wraps them.

### 11.3 The sweep

`analysis/lattice_sweep/make_runs.py`: the lFace 20 production run of the campaign (section 9;
300 nm clamped sheet, dt 0.06 us, 2 wall substeps, in-plane dynamics, no flips, bonded lattice,
implicit step, one monomer per 37 us from the apex outward) with the surface bond, the interface
distance of 11.1, the cap of 11.2 at 0.1 nm, seed 20261201, 200 ms nominal, frames every 100 us.
The lattices are complete at 5.8 ms (crack156), 14.5 ms (gag392) and 29.5 ms (gag796). The cracked
cap's bonds come from its reference JSON so the crack stays open
(`analysis/cracked_lattice/prepare_lattice.py`). `job.sh` times a step of the complete lattice in
a pre-flight and cuts `maxIterations` to what fits 33 of the job's 36 hours; `cluster.sh` builds,
pushes, submits and reports through the SSH control socket.

The request was 72 h per run. On Rockfish (2026-12-01) `shared` is limited to 36 h, `emr` (7 days)
needs a QOS the `mjohn218` account does not have (`emr`, `emr_condo`, `emr_tzaki`; the first
submission sat pending on it), the `extended` QOS is not on the account either, and the `parallel`
partition no longer exists. The dynamics driver cannot restart an assembly run, so two chained 36 h
jobs are not an option. Yue chose `shared` at 36 h: jobs 33373789 to 33373797, 4 cpus each,
started 2026-12-01 16:17 EST. All nine pre-flights passed on the cluster build (GCC 12.3.0). Step
cost with the lattice complete, 4 threads on a Xeon 6248R node, and what each run was given:

| run | ms/step | simulated time |
|---|---|---|
| crack156, K 100 / 1000 / 10^4 | 6.9 / 9.4 / 16.4 | 200 ms each (6 to 15 h) |
| gag392, K 100 / 1000 | 13.7 / 20.3 | 200 ms each (13 and 19 h) |
| gag392, K 10^4 | 43.5 | cut to 163.6 ms |
| gag796, K 100 | 26.5 | 200 ms (24.5 h) |
| gag796, K 1000 | 43.7 | cut to 162.9 ms |
| gag796, K 10^4 | 98.2 | cut to 72.5 ms (the lattice is complete at 29.5 ms) |

## 12. Flattenability of a defected lattice: a physical model and its check (2026-12-01)

Yue asked whether the lower rigidity of a cracked lattice (the 156-mer of section 11, cracked from
near the apex to the rim) can be estimated from a physical model, and proposed one: take the
backbone of every leaflet the cracks cut out, measure its largest width, and treat a leaflet
without a closed loop as a spherical cap of that diameter; loops need something more. The answer
is yes. The width rule is the right reduced form of an exact continuum result, with two
corrections: one disc of the largest width underestimates the total, and a crack softens the
lattice only if it reaches the rim.

### 12.1 The model

A lattice with 2D Young modulus `Y`, bare bending rigidity `B`, natural curvature `c0 = 1/R0` and
area `A`, forced to the curvature `c`:

```text
    E(c)  = 2 B A (c - c0)^2 + (Y/2) (c0^2 - c^2)^2 Psi
    B_eff = B + Y c0^2 Psi / A                       (the rigidity it shows near c0)
```

The first term is local and does not notice a crack beyond the bonds it removes. The second is the
stretching that changing the Gaussian curvature of a sheet costs, and all of the crack's effect is
in `Psi` (nm^6), a number of the footprint's shape alone. For a sheet whose rest metric has
Gaussian curvature `K` and which is flattened, the Airy stress function obeys
`lap^2 chi = -Y K` with `chi = d_n chi = 0` on a free edge, the formulation the curved-crystal
literature uses (Li, Roy, Travesset and Zandi, PNAS 115, 10971 (2018); Mitchell, Koning, Vitelli and
Irvine, Nat. Mater. 16, 89 (2017) write it as a Poisson equation for the stress trace `lap chi`). That is the equation of a clamped plate under uniform load, so

```text
    Psi = integral of psi over the footprint,    lap^2 psi = 1,
    psi = d_n psi = 0     on the rim and on every crack that reaches the rim,
    psi = a + b x + c y   on a crack or hole that does not (a rigid plug, free to lift and tilt,
                          loaded like the sheet over its own area).
```

The plug condition is the single-valuedness of the displacement around a hole. Closed forms:

| footprint | Psi | flattening energy `Y Psi / 2 R0^4` |
|---|---|---|
| disc of radius `a` | `pi a^6 / 192` | `pi Y a^6 / 384 R0^4` (Grason, J. Chem. Phys. 145, 110901 (2016), eq. 4; Köhler, Backofen and Voigt, PRL 116, 135502 (2016), eq. 1) |
| strip of width `w`, per unit length | `w^5 / 720` | `Y w^5 / 1440 R0^4` (Grason 2016) |
| annulus `a < r < b`, closed | `pi (b^2 - a^2)^3 / 192` | derived here; the solver below reproduces it within 1 % |

Per unit area a disc of diameter `W` has `Psi / A = W^4 / 3072` and a long strip of width `W` has
`W^4 / 720`: the rigidity of a leaflet goes as the fourth power of its width, with a shape factor
between 1 (round) and 4.27 (long). The literature search found the disc and the strip, and no
treatment of a cap cut into leaflets; applying the plate analogue to cut caps, the annulus and the
plug condition for loops are worked out here. The coat models for clathrin (Frey and Schwarz,
arXiv:2405.02820, eq. 7) carry the Helfrich term of the coat only, the `B` above.

Without solving anything, with `d(x)` the distance from a point of the footprint to the nearest
free edge:

```text
    Psi ~ (1/11) integral of d^4 dA        (exact coefficient 9 for a strip, 12.8 for a disc)
```

### 12.2 The bond network of the cracked cap

`analysis/cracked_lattice/flattenability.py` computes `Psi` three ways for a lattice JSON and a
set of broken bonds:

- **network**: the bonds as central springs of constant `k` with the curved lattice's lengths as
  rest lengths, minimised with every node on a sphere of curvature `c` (`c = 0` is the plane).
  `Psi_net = 2 R0^4 E / Y`, with `Y = 1.19 k` and Poisson ratio 0.32 computed on the same network
  (dilation and shear of its interior; a regular triangular lattice has `1.155 k`, 1/3, which the
  same procedure returns to four digits).
- **plate**: the equation above on a 0.25 nm grid over the union of the triangles that kept all
  three bonds, in the geodesic polar chart of the cap. The embedded clamped edge has an O(h)
  error, removed by extrapolating from the 0.5 and 0.25 nm grids; the exact disc and annulus are
  then reproduced within 1 %. The footprint is drawn on a 0.125 nm grid and sampled, so that both
  grids see the same shape.
- **estimators**: the largest inscribed circle (Yue's rule), and the `d^4` integral.

The lattice: 156 monomers on a 50 nm sphere, rim at 32.35 nm of arc from the apex, cap area
3176 nm^2, 429 bonds when healed (4.5 to 8.2 nm, mean 5.2 nm), 16 of them broken by the crack, 3 of
those added when the crack was extended to the rim. Flattening energy of the network,
`E / k`: 2.437 nm^2 intact, 1.781 with the 3 rim bonds healed, 0.481 as attached. The quartic form
holds: `2 E / Y (c0^2 - c^2)^2` falls by 8 % from `c -> c0` to the plane, and by 4 % between a
50 nm and a 400 nm sphere at the same chart coordinates. The minimum does not depend on the start
(three starts agree to 12 digits).

**The lattice's mechanical edge is not on its outermost nodes.** With the plate's edge drawn
through the outermost bonded nodes the plate is too soft against the network, by 1.44 (intact) to
2.5 (the longest internal slit; 2.2 for six radial cuts). A boundary row of bonds stands for
material on both of its sides; moving the plate's edge 1.4 nm outward (0.27 of a bond,
`EDGE_OFFSET`) brings network / plate to between 0.87 and 1.14 on the 22 patterns the plate can
represent (geometric mean 1.04). It is the largest offset that works: at 1.5 nm the narrowest
crack gaps close in the footprint. The offset is calibrated on this lattice,
not derived, and everything below uses it. A
regular triangular lattice cut to a disc of the same size converges to the continuum value from
below as its spacing is refined (0.76, 0.91, 0.95 of `pi Y a^6 / 384 R0^4` at 5, 2.5, 1.25 nm).

**Corrected 2026-12-03.** The first version of this section had `Y = 1.29 k` and an offset of
1.0 nm. Two errors, both mine. The modulus counted the bonds on the edge of its measured region in
full, although half of each lies outside it; on a regular triangular lattice the same code gave
`1.256 k` where the exact value is `1.155 k`, and with each such bond counted by half it returns
`1.155 k`. And the footprint was grown by the offset on each of the solver's two grids separately,
which rounds the offset differently on the two, so that the extrapolated result jumped by 5 to
10 % between offsets 0.05 nm apart; it is now grown once on a finer grid. With the right `Y` the
network's `Psi` is 8.5 % larger than stated before, and with the old offset the network was 12 to
37 % above the plate. The network energies `E / k`, every ratio to the intact network, and the whole of 12.4
and 12.5 use neither `Y` nor the plate and are unchanged.

Twenty-three crack patterns on the same lattice (`flattenability_report.py`; network relative to
the intact network, plate and estimators relative to the intact plate, `net / plate` absolute):

| pattern | broken bonds | largest width (nm) | network | plate | net / plate | `d^4 / 11` | one disc |
|---|---|---|---|---|---|---|---|
| intact | 0 | 67 | 1.000 | 1.000 | 1.12 | 1.166 | 0.968 |
| **the attached crack, to the rim** | 16 | 41 | 0.198 | 0.208 | 1.06 | 0.186 | 0.049 |
| 1 radial cut from r = 6 nm to the rim | 11 | 41 | 0.263 | 0.305 | 0.96 | 0.257 | 0.055 |
| 2 such cuts | 24 | 34 | 0.096 | 0.108 | 0.99 | 0.097 | 0.018 |
| 3 | 33 | 30 | 0.050 | 0.055 | 1.02 | 0.051 | 0.009 |
| 4 | 47 | 27 | 0.024 | 0.028 | 0.96 | 0.026 | 0.004 |
| 6 | 68 | 21 | 0.007 | 0.009 | 0.87 | 0.009 | 0.001 |
| 1 radial cut from the centre to the rim | 14 | 35 | 0.168 | 0.185 | 1.01 | 0.158 | 0.019 |
| chord through the centre (two halves) | 29 | 33 | 0.093 | 0.096 | 1.08 | 0.086 | 0.015 |
| chord at x = 12 nm | 24 | 44 | 0.249 | 0.248 | 1.12 | 0.229 | 0.078 |

![Distance to the nearest free edge with the backbone, the flattened bond network, and the model against the network](figures/lattice_flattenability_model.png)

- The plate analogue follows the network over two decades: network / plate runs from 0.87 (six
  radial cuts) to 1.12 (intact, chord at x = 12 nm).
- The `d^4` integral is within 17 % of the plate on all ten patterns and needs no backbone.
- **Yue's rule** has the right variable: the rigidity per unit area follows the fourth power of
  the largest inscribed width (bottom right panel). As a total, one disc of that width is 4 times
  too low for the attached lattice (0.049 against 0.208), because the leaflet that wraps around the
  crack tip has several times the area of its inscribed disc; with the leaflet's area,
  `A W^4 / 3072`, it is 0.132, and the remaining factor 1.6 is the shape factor of 12.1.

### 12.3 Loops: a crack that stops short of the rim

| pattern | broken bonds | network | plate, hole floating | plate, hole cut through |
|---|---|---|---|---|
| the attached crack, to the rim | 16 | 0.198 | 0.208 | 0.208 |
| the same with 1 rim bond healed | 15 | 0.696 | (not seen) | 0.208 |
| 2 healed | 14 | 0.730 | 0.768 | 0.208 |
| 3 healed (the crack before it was extended) | 13 | 0.731 | 0.772 | 0.208 |
| 5 | 11 | 0.744 | 0.804 | 0.209 |
| 8 | 8 | 0.864 | 0.894 | 0.219 |
| 12 | 4 | 0.953 | 0.970 | 0.255 |
| internal slit through the centre, half-length 8 nm | 8 | 0.891 | 0.903 | 0.136 |
| half-length 16 nm | 15 | 0.636 | 0.691 | 0.099 |
| half-length 24 nm | 24 | 0.214 | 0.259 | 0.090 |
| ring crack at r = 17 nm, 1 ligament of 0.5 rad | 41 | 0.373 | 0.364 | 0.018 |
| 2 ligaments of 0.5 rad | 39 | 0.465 | 0.471 | 0.019 |
| 4 ligaments of 0.4 rad | 34 | 0.672 | 0.705 | 0.019 |
| 4 ligaments of 0.8 rad | 20 | 0.861 | 0.893 | 0.029 |

- **The last bond at the rim carries almost the whole effect.** One bond across the mouth of the
  crack takes the cap from 0.20 to 0.70 of intact. The leaflet picture therefore applies to cracks
  that reach the rim and to no others: treating a closed loop as cut through is wrong by a factor
  of 2.4 to 35 here.
- **Why so little holds it.** Flattened with the crack open, the two flanks part by 14.3 nm at the
  rim (`pi a^3 / 3 R0^2 = 14.2 nm`: the circumference a sphere lacks against a plane), 5.7 nm on
  average over the 16 broken bonds. Closing that gap costs `E / k = 1.2 nm^2`, a stiffness of
  0.012 `k` against the 14.3 nm: the body is two orders softer than one bond, so any ligament is
  rigid by comparison and the loop behaves as closed.
- **The ligament is not overloaded on a cap of this size.** The single healed bond carries
  0.18 `k` nm (3.2 % strain) at full flattening, half of what an intact rim bond carries (5.9 %;
  `a^2 / 8 R0^2 = 5.2 %`). Its force is set by the gap it holds shut, not by its own width, so the
  stress in a ligament goes as one over its width, and with the gap it grows as `a^3 / R0^2`. In-plane
  bending of narrow ligaments is the known soft mode of cut sheets (Isobe and Okumura, Sci. Rep.
  6, 24758 (2016)); here the ligaments are one to three bonds and act as ties.
- **An internal slit of half-length `l`** is milder than a hole of radius `l`:
  `(1 - l^2 / a^2)^3` gives 0.84 / 0.47 / 0.12 against 0.90 / 0.69 / 0.26 from the plate. The hole
  is a safe lower bound and a factor 2 off for the longest slit.
- The plate does not see a one-bond ligament (no triangle survives across the gap); the network
  does. A hub held by one ligament is the case where the network is furthest above the plate, by
  14 %.

### 12.4 Against SLIMED

The bonded lattice of section 3 is not a spring network: its `theta` terms give it a bare bending
rigidity, and its `sigma` terms the stretching. For the comparison the model takes

```text
    B = 0.433 K_theta      each bond stores K_theta (l dc)^2 / 4 when the surface it lies in
                           changes its normal curvature by dc (both theta turn by l dc / 2);
                           summed over a triangular lattice, 2 B A dc^2
    Y Psi c0^4 / 2 = K_sigma x (network E / k)         2.437 / 1.781 / 0.481 nm^2
    membrane: 2 kc A c^2                               kc = 83.4 pN nm, no tension term
```

and minimises `E(c) + 2 kc A c^2` over `c`. Nothing is fitted. `B = 0.433 K_theta` is my estimate
from the bond geometry of section 3 (derived in 12.7), not a measurement of the code's energy; the in-plane stiffness
the `theta` terms add to `Y`, the `omega` term and the frame tension are left out. With all four
stiffnesses equal to `K`, `B_eff` is 4.27 `K` intact, 3.24 `K` with the 3-bond ligament and 1.19 `K`
cracked (pN nm per pN/nm): the cracked cap needs 3.6 times the stiffness of the intact one to hold
the same curvature against the membrane.

Runs: `make_variants.py` writes the three lattices (intact, 429 bonds; partial, the 3 rim bonds
healed; cracked, as attached) and `make_run.py` the run of each on the 300 nm clamped sheet at
lFace 15, dt 0.04 us, 2 wall substeps, surface bond, gagK* = 100, all monomers added in the first
155 steps, 6 ms, one seed (`~/slimed_runs/cracked_flattenability/K1e2_*`; averages over 1.5 to
6 ms, 151 frames). The cracked lattice at K = 100, 1000 and 10^4 comes from the sweep of 11.3
(lFace 20, one monomer per 37 us; pulled from Rockfish while still running, at 39.5, 30.2 and
18.8 ms; averages after 10 ms). `flattenability_slimed.py` fits a sphere to the monomers of every
frame; the opening is the distance across the 16 broken bonds minus its value in the raw lattice.

**Corrected after the first version of this table.** The sphere was first fitted by the plain
algebraic least squares (`|x - centre|^2 - R^2` linear in its unknowns). On a shallow, rough cap
that fit is biased towards small spheres: 156 points on a cap of 32 nm arc radius and R = 145 nm
with 1 nm of noise read 1.9 times the true curvature. The fit is now Pratt's (the same residual
normalised by its gradient), which reads the same test within 1 % and a plane as zero, and the
curvature is signed and averaged, not the radius. The cracked K = 100 runs moved most (0.352 to
0.282 and 0.431 to 0.369); the intact run moved from 0.745 to 0.734.

| run | radius `R0 / <c/c0>` (nm) | model (nm) | c/c0 | model | sagitta (nm) | crack opening, mean / widest (nm) | expected from the measured curvature | E_lattice (pN nm) | model |
|---|---|---|---|---|---|---|---|---|---|
| intact, K 100, lFace 15 | 68.1 | 63.2 | 0.734 ± 0.030 | 0.791 | 8.28 | | | 87 ± 14 | 39 |
| partial, K 100, lFace 15 | 77.3 | 69.1 | 0.647 ± 0.039 | 0.723 | 7.42 | | | 97 ± 14 | 49 |
| cracked, K 100, lFace 15 | 177 | 111.4 | 0.282 ± 0.047 | 0.449 | 4.47 | 5.00 / 12.78 | 5.28 / 13.18 | 87 ± 10 | 64 |
| cracked, K 100, lFace 20 | 136 | 111.4 | 0.369 ± 0.057 | 0.449 | 5.44 | 4.69 / 12.06 | 4.96 / 12.37 | 71 ± 11 | 64 |
| cracked, K 1000, lFace 20 | 58.8 | 53.7 | 0.851 ± 0.020 | 0.930 | 9.67 | 1.41 / 4.03 | 1.59 / 3.96 | 34 ± 7 | 14 |
| cracked, K 10^4, lFace 20 | 51.0 | 50.4 | 0.980 ± 0.005 | 0.993 | 10.03 | 0.19 / 0.59 | 0.23 / 0.58 | 7.0 ± 2.5 | 1.5 |

![Measured against model: the curvature the lattice keeps, and the opening of the crack](figures/lattice_flattenability_slimed.png)

(`flattenability_slimed_figure.py`. ± is the standard deviation over frames, not an error of the
mean; `c/c0` is averaged frame by frame. The raw lattice has radius 50 nm and sagitta 10.06 nm.)

- **The order of the effect is the model's.** At K = 100 the intact cap keeps 0.73 of its
  curvature, the cap with a 3-bond ligament 0.65, the cracked cap 0.28 to 0.37; the model says
  0.79, 0.72, 0.45. Cutting the last three bonds at the rim more than doubles the radius (77 to
  177 nm); the crack that stops short of the rim costs 12 % of the curvature.
- **Every run is flatter than the model**, by 0.01 to 0.17 in `c/c0`. The membrane term here has
  no tension and the sheet's frame tension is not zero. Section 12.5 measures it in the lFace 15
  runs (0.23 to 0.35 pN/nm) and adds it: the intact and partial caps then sit within 0.05 of the
  model (slightly above it), and 60 % of the cracked cap's gap is gone.
- **The crack opens as the flattened network says.** The opening of the fully flattened network,
  scaled by `1 - (c/c0)^2` of the run's own measured curvature, gives the mean and the widest
  opening of all four cracked runs within 0.4 nm, from 0.2 to 12.8 nm. This checks the deformation
  along the defect on its own, without the membrane model.
- **The lattice energy is not reproduced.** Measured `E_lattice` is 1.1 to 4.7 times the model's.
  The model has no fluctuations and no in-plane `theta` stiffness; treat it as a predictor of the
  shape, not of the energy.
- The two cracked K = 100 runs differ: 0.282 at lFace 15 against 0.369 at lFace 20, with a block
  standard error of 0.010 on each. They differ in mesh, growth rate and length; one seed each. The
  frame tension depends on the mesh (section 10.6: 0.14 pN/nm at lFace 20; 12.5 measures 0.23 at
  lFace 15), which explains about a third of the difference: the model of 12.5 says 0.38 with a
  tension of 0.14 and 0.35 with 0.23. The sweep writes its area energy only when a
  run ends, so its own tension is not measured yet.

### 12.5 A larger sample: stiffness, crack state, cap size

`make_sample.py` adds 26 runs to the three K = 100 runs of 12.4, all with that protocol (300 nm
clamped sheet, lFace 15, 6 ms, one seed; averages over 1.5 to 6 ms, 151 frames; all 26 ran to the
end):

- **stiffness**: intact, partial and cracked at gagK* = 30, 300, 1000;
- **crack state**, at K = 100 on the full cap: the crack at half its length (8 bonds), the crack
  with one bond left across its mouth at the rim, the crack plus a second radial cut opposite, three
  radial cuts from r = 6 nm, an internal slit of half-length 16 nm;
- **cap size**: the same lattice trimmed to 20, 24 and 28 nm of arc (58, 85, 115 monomers), intact
  and with the crack, which still ends on the new rim, at K = 100 and 300. Larger caps need new
  points from the mesh generator and are not here.

**The frame tension of the sheet goes into the model.** `E_Area = us (A - A0)^2 / 2 A0` in
`EnergyForce.csv` gives the tension of each run, `sigma = sqrt(2 us E_Area / A0)`. It is 0.233
pN/nm under a lattice that lies flat (thermal undulations of a sheet held at its flat area) and
rises linearly with the area the cap takes out of the plane, `dA = A^2 c^2 / 4 pi`, to 0.346 under
the intact cap at K = 1000:

```text
    sigma = 0.233 + 3.67e-4 dA   (pN/nm, dA in nm^2; regression over the 29 runs)
    E(c) of 12.4  +  sigma0 dA + slope dA^2 / 2
```

The slope is 14 % of `us / A0`, the value for a sheet that had to stretch by all of `dA`: most of
the cap's area comes from elsewhere, and I have not looked where. The two numbers come from the
membrane's area energy and describe this sheet at this mesh (section 10.6 reports 0.14 and 0.6
pN/nm at lFace 20 and 10); no lattice quantity is fitted to the curvature. The tension adds
`sigma A / 8 pi kc` to the membrane's bending cost: 13 % under the 20 nm cap, 35 to 52 % under the
full one.

![The sample against the model: stiffness, crack state, cap size](figures/lattice_flattenability_sample.png)

(`flattenability_sample_figure.py`; error bars are the standard deviation over frames. The block
standard error of the mean is 0.001 to 0.023.)

| axis | lattice | monomers | arc radius (nm) | broken bonds | network E / k (nm^2) | K | c/c0 measured | model, no tension | model, with tension | sigma (pN/nm) | opening, mean / widest (nm) | expected |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stiffness | intact | 156 | 32.4 | 0 | 2.437 | 30 | 0.170 ± 0.079 | 0.296 | 0.184 | 0.236 |  |  |
| | | | | | | 100 | 0.734 ± 0.030 | 0.791 | 0.690 | 0.294 |  |  |
| | | | | | | 300 | 0.911 ± 0.013 | 0.933 | 0.899 | 0.330 |  |  |
| | | | | | | 1000 | 0.974 ± 0.005 | 0.980 | 0.970 | 0.346 |  |  |
| stiffness | crack stops 3 bonds short | 156 | 32.4 | 13 | 1.781 | 30 | 0.112 ± 0.067 | 0.230 | 0.152 | 0.234 | -0.97 / 0.09 | -1.08 / 0.21 |
| | | | | | | 100 | 0.647 ± 0.039 | 0.723 | 0.601 | 0.280 | -0.70 / -0.04 | -0.64 / 0.12 |
| | | | | | | 300 | 0.880 ± 0.016 | 0.912 | 0.867 | 0.323 | -0.34 / -0.07 | -0.25 / 0.05 |
| | | | | | | 1000 | 0.964 ± 0.006 | 0.974 | 0.960 | 0.343 | -0.13 / -0.03 | -0.08 / 0.01 |
| stiffness | crack to the rim | 156 | 32.4 | 16 | 0.481 | 30 | 0.059 ± 0.051 | 0.152 | 0.113 | 0.233 | 5.39 / 13.67 | 5.72 / 14.26 |
| | | | | | | 100 | 0.282 ± 0.047 | 0.449 | 0.347 | 0.245 | 5.00 / 12.78 | 5.28 / 13.18 |
| | | | | | | 300 | 0.587 ± 0.031 | 0.774 | 0.685 | 0.281 | 3.53 / 9.36 | 3.77 / 9.39 |
| | | | | | | 1000 | 0.817 ± 0.018 | 0.930 | 0.896 | 0.319 | 1.70 / 4.83 | 1.91 / 4.77 |
| crack | half-length crack | 156 | 32.4 | 8 | 2.106 | 100 | 0.698 ± 0.034 | 0.761 | 0.650 | 0.288 | -0.37 / -0.20 | -0.44 / -0.15 |
| crack | one bond left at the rim | 156 | 32.4 | 15 | 1.697 | 100 | 0.636 ± 0.040 | 0.712 | 0.587 | 0.279 | -0.68 / 0.26 | -0.58 / 0.62 |
| crack | internal slit, half-length 16 nm | 156 | 32.4 | 15 | 1.551 | 100 | 0.594 ± 0.045 | 0.690 | 0.561 | 0.274 | -0.86 / -0.25 | -0.90 / -0.18 |
| crack | two cracks to the rim | 156 | 32.4 | 29 | 0.180 | 100 | 0.198 ± 0.046 | 0.378 | 0.299 | 0.239 | 2.48 / 8.14 | 2.62 / 8.36 |
| crack | three radial cuts | 156 | 32.4 | 33 | 0.123 | 100 | 0.185 ± 0.046 | 0.366 | 0.291 | 0.238 | 1.50 / 4.19 | 1.51 / 4.17 |
| size | intact | 58 | 19.7 | 0 | 0.070 | 100 | 0.451 ± 0.085 | 0.380 | 0.347 | 0.238 |  |  |
| | | | | | | 300 | 0.765 ± 0.046 | 0.685 | 0.653 | 0.241 |  |  |
| size | crack to the rim | 58 | 19.7 | 10 | 0.019 | 100 | 0.336 ± 0.084 | 0.351 | 0.323 | 0.237 | 0.71 / 2.01 | 0.80 / 2.15 |
| | | | | | | 300 | 0.605 ± 0.059 | 0.630 | 0.599 | 0.239 | 0.52 / 1.51 | 0.57 / 1.53 |
| size | intact | 85 | 24.0 | 0 | 0.295 | 100 | 0.502 ± 0.073 | 0.465 | 0.403 | 0.242 |  |  |
| | | | | | | 300 | 0.823 ± 0.032 | 0.788 | 0.747 | 0.254 |  |  |
| size | crack to the rim | 85 | 24.0 | 12 | 0.069 | 100 | 0.303 ± 0.070 | 0.367 | 0.323 | 0.237 | 1.55 / 4.40 | 1.65 / 4.55 |
| | | | | | | 300 | 0.586 ± 0.050 | 0.661 | 0.614 | 0.245 | 1.14 / 3.29 | 1.20 / 3.29 |
| size | intact | 115 | 28.0 | 0 | 0.717 | 100 | 0.559 ± 0.055 | 0.574 | 0.477 | 0.253 |  |  |
| | | | | | | 300 | 0.849 ± 0.023 | 0.856 | 0.811 | 0.279 |  |  |
| size | crack to the rim | 115 | 28.0 | 12 | 0.156 | 100 | 0.267 ± 0.057 | 0.385 | 0.323 | 0.239 | 2.27 / 6.09 | 2.44 / 6.37 |
| | | | | | | 300 | 0.557 ± 0.041 | 0.693 | 0.627 | 0.256 | 1.68 / 4.59 | 1.81 / 4.72 |

Measured minus model over the 29 runs: rms 0.096 without the tension, 0.063 with it (range -0.107
to +0.112; intact +0.056, closed loops +0.022, cracks to the rim -0.055 on average).

- **Stiffness.** The intact and the partial cap follow the model with tension within 0.05 from
  K = 30 to 1000. The cracked cap is below it at every K, by 0.05 to 0.10. In stiffness: the
  cracked cap at K = 300 keeps what the intact cap keeps near K = 75, and at K = 1000 what the
  intact cap keeps near K = 170, so the crack costs a factor of 4 to 6 in K where the model's
  `B_eff` says 3.6.
- **Crack state.** The eight lattices at K = 100 fall into the two groups of 12.3. A crack that
  ends inside the lattice keeps 0.59 to 0.70 (intact 0.73); a crack that reaches the rim keeps
  0.19 to 0.28. One bond across the mouth of the crack is the difference between 0.28 and 0.64. The
  measured order of all eight is the order of their network flattening energies.
- **Cap size.** The intact cap keeps more of its curvature the larger it is (0.45, 0.50, 0.56,
  0.73 at K = 100), which is the geometric rigidity growing as `a^6`. The cracked cap does not
  (0.34, 0.30, 0.27, 0.28): it stays where bending and tension alone put it (0.31, 0.30, 0.29,
  0.28, the model with the stretching term removed). The crack therefore costs little on a 20 nm
  cap (0.34 against 0.45) and most of the curvature on the 32 nm one (0.28 against 0.73).
- **The crack opens as the network says on every run**: mean opening within 0.35 nm and widest
  within 0.6 nm of the flattened network's opening times `1 - (c/c0)^2`, for all 12 runs with a
  crack to the rim, from 0.5 to 13.7 nm.

Where the model is off, and what I checked:

- **Intact caps are stiffer than the model, most on the small ones**: by 0.08 to 0.11 at 20 and
  24 nm, 0.04 or less at 32 nm. Read as one number, the intact caps at
  K >= 100 want `B` of 0.7 to 1.0 `K_theta` at every size, the caps cracked to the rim 0.2 to 0.5,
  against the 0.433 used. I have not separated the candidates for the intact caps: the in-plane
  stiffness of the `theta` terms, and the edge offset, which weighs more on a small cap. (12.7
  measures the first: it accounts for about half of the intact caps' excess.)
- **A cap cracked to the rim is flatter than the model on the 28 and 32 nm caps**, by 0.05 to 0.11
  after the tension, and sits at the bending-and-tension value at every size: in these runs the
  rim crack removes nearly all of the stretching rigidity, where the network keeps 7 to 27 % of
  the intact value.
- **Part of that is the single sphere.** `flattenability_diagnostics.py` fits spheres to patches of
  three bonds around a monomer, which never span a crack. On the intact caps the patch curvature
  equals the global one within 0.012. On the caps with one or two cracks to the rim it is higher
  by 0.04 to 0.12 at K >= 100 (0.332 against 0.282 for the full cap at K = 100, 0.653 against
  0.587 at K = 300), and then within 0.08 of the model with tension: the pieces keep about what
  the model says and tilt against each other, so the whole reads flatter. The three-cut lattice is
  the exception (0.176 local, 0.185 global, model 0.291). The crack's flanks also step out of
  plane, by 0.8 to 1.2 nm at the rim on the full cap at K = 100 to 1000 and by 0.5 nm or less
  on the smaller caps and the multi-cut lattices. The network of 12.2 holds every node on one
  sphere, so neither freedom is in it.
- **The mesh.** The lFace 20 sweep reads 0.37 where lFace 15 reads 0.28 (cracked, K = 100) and
  0.85 against 0.82 at K = 1000: a mesh dependence the size of the model's residual. The tension
  term above is measured on the lFace 15 sheet only.
- One seed per point and 6 ms. The K = 30 lattices lie nearly flat and their curvature is noisy
  (0.05 to 0.08 over frames).

### 12.6 Using it, and what is not done

```text
    python analysis/cracked_lattice/flattenability.py <cracked.json> [--family]
    python analysis/cracked_lattice/flattenability_report.py <cracked.json> <out dir>
    python analysis/cracked_lattice/make_variants.py <cracked.json> <lattices dir>
    python analysis/cracked_lattice/flattenability_slimed.py <run dir> ... [--lattices <dir>]
    python analysis/cracked_lattice/flattenability_slimed_figure.py <out.png> --runs ... --sweep ... [--lattices <dir>]
    python analysis/cracked_lattice/make_sample.py <cracked.json> <sample dir>
    python analysis/cracked_lattice/flattenability_sample_figure.py <sample dir> <out.png> [--sweep ...] [--table <csv>]
    python analysis/cracked_lattice/flattenability_diagnostics.py <run dir> ...
```

A run names its lattice folder in `input.params`; `--lattices` supplies the folder for runs copied
from another machine. `make_sample.py` writes the lattices, the run folders and `manifest.csv`; the
runs are started by hand (26 of them took 1.5 h, nine at a time on single threads). The table of
12.5 is `analysis/cracked_lattice/figures/flattenability/flattenability_sample.csv`.

For a new defected lattice: a crack counts as a leaflet boundary only if it reaches the rim;
`Psi ~ integral of d^4 / 11` over the footprint (edge 1.4 nm, 0.27 of a bond, outside the
outermost nodes) then gives the Gaussian part of `B_eff` to about 20 %, and the plate solve does
the loops. Against
SLIMED that is an upper estimate for a lattice cracked to the rim: at every size sampled the runs
keep about the curvature that bending and tension alone give (12.5).

- The bonds are harmonic and do not break. With a rupture force the ligament result becomes a
  propagation criterion (the force on the last ligament grows as `a^3 / R0^2`); not done.
- `B` has not been measured from the code's energy on an imposed curvature; 12.7 derives it and
  measures the `theta` contribution to `Y`, which the model still leaves out.
- The edge offset is one number fitted on one lattice of 5 nm bonds, and it is limited by the
  width of the crack gaps, not by the fit (12.2).
- Not tried on the three-coordinated GagR50 lattices of section 11, whose bonds are not a
  triangulation: the network route works on any bond list, the plate route needs a footprint.
- One seed per run; no cap larger than the 32 nm parent; the sample is at lFace 15 only, and the
  lFace 20 sheet's tension is unmeasured until the sweep's runs end.
- The model gives a rim-cracked lattice one curvature. A version with a curvature per leaflet and
  a tilt between leaflets is the next step if the 0.05 to 0.11 gap of 12.5 matters.

### 12.7 Where `Y` and `B` come from (2026-12-03)

Derivations and checks are in `docs/lattice_flattenability_theory.pdf`, appendices A and B;
`analysis/cracked_lattice/lattice_moduli_check.py <lattice folder>` prints every number below.

**`Y` is computed on the bond list, as central springs of constant `k = K_sigma`.** The nodes are
laid flat in the chart; those beyond 0.72 of the rim radius (78 of 156) are displaced by a uniform
strain and the inner 78 relaxed (one linear solve); the energy of the 124 triangles made of inner
nodes, each bond on their outline counted by half, over their area (1428 nm^2) is `2 K2D eps^2` for
a dilation and `2 mu eps^2` for a pure shear:

```text
    K2D = 0.870 k    mu = 0.451 k    Y = 4 K2D mu / (K2D + mu) = 1.19 k    nu = 0.32
    regular triangular lattice, same procedure:  0.8660, 0.4330, 1.1547, 0.3333  (exact: sqrt3/2, sqrt3/4, 2/sqrt3, 1/3)
```

`Y` is 1.17 to 1.20 `k` for a measured region of 0.5 to 0.85 of the rim radius, and the two shear
orientations differ by 5 %. The model of 12.4 does not use `Y`: it takes `K_sigma E / k` from the
network directly. `Y` only converts that energy to `Psi`, and a continuum `Psi` to an energy.

**`B` is derived, not computed.** Two bonded subunits on a sphere of curvature `c`, a distance `l`
apart, with their frames following the normal: the chord dips `l c / 2` below each tangent plane,
the interfaces were set on the chord at `c0`, so each arm is `l (c0 - c) / 2` off the chord, both
to the same side, and both `theta` change by exactly that (checked from the definition of `theta`
to six digits). `omega` does not change; `sigma` changes by 0.0065 nm at full flattening. So

```text
    E_bond = K_theta l^2 (c - c0)^2 / 4,      B = K_theta sum(l^2) / (8 A)
    regular triangular lattice   sqrt3 / 4 = 0.433 K_theta      (used in 12.4 and 12.5)
    this lattice, 429 bonds      0.467 K_theta                  (bulk, without the rim's excess: 0.455)
```

For a general change of the curvature tensor the same sum gives a bending modulus
`3 sqrt3 / 8 K_theta` and a Gaussian modulus `-sqrt3 / 4 K_theta`; `B` is the first plus half the
second, the rigidity against a change that stays spherical.

**What `Y` leaves out, measured.** `theta` also resists a bond turning within the surface against
its subunits. The line between the two interfaces is shorter than the bond (`sigma0 = l - 2 d`,
2.2 nm with the interface distance `d = 1.5 nm`), so it turns by `l / sigma0` times the bond's
angle, and on a regular lattice

```text
    mu = sqrt3/4 K_sigma + sqrt3/2 K_theta / sigma0^2,     K2D unchanged
```

A plane model of the lattice as rigid subunits with a position and a rotation, with the `sigma`
and `theta` terms of section 3 and the strains above, reproduces that on the regular lattice
(0.6123 against 0.6119) and gives for this one, with `K_theta` and `K_sigma` the same number,

```text
    K2D = 0.883 K    mu = 0.633 K    Y = 1.47 K    nu = 0.17        (24 % above the spring network)
```

It depends on `K_theta / K_sigma sigma0^2`, so on the interface distance. Put into the model of
12.5 as a factor 1.24 on the stretching term (the flattening energy of a sheet with free edges is
proportional to `Y`), and with `B` from the bond list:

| model | rms over the 29 runs | intact (10) | closed cracks (7) | cracks to the rim (12) |
|---|---|---|---|---|
| as in 12.5 | 0.063 | +0.056 | +0.022 | -0.055 |
| `B = 0.467 K_theta` | 0.064 | +0.047 | +0.016 | -0.069 |
| stretching x 1.24 | 0.061 | +0.028 | -0.020 | -0.066 |
| both | 0.066 | +0.020 | -0.025 | -0.079 |

(measured minus model, mean per group). The in-plane `theta` stiffness accounts for half of what
the intact caps keep above the model and does nothing for the caps cracked to the rim, which move
further below. The overall rms does not improve, so the figures and tables of 12.4 and 12.5 are
left as they are.

## 13. A preconditioner for the implicit lattice solve (2026-12-04)

The conjugate gradients of section 9 take about `4.7 sqrt(1 + mobility * k * dt)` iterations, each
a lattice force evaluation: 46 a step on the NERDSS lattice at `gagK*` = 1000 and dt 0.06 us, 155
at `gagKtheta` = 10^4, and at dt 0.24 us the stiff lattice needs more than the 200 the code
allowed and stopped there without a word (`docs/integrator_options.md`, sections 2.2 and 3.2).
`proteinAssemblyImplicitPreconditioner = factor`, now the default, brings the count to 3 to 5 at
any stiffness and step.

**The factor.** `P = I + dt S H+ S`, with `H+` the sum over the active bonds of their 12 x 12
Hessians (central differences of the closed-form kernel in the bond's twelve coordinates, `h` =
1e-5, symmetrized) with the negative eigenvalues removed. On run frames nearly every bond has one
(-52 to -104 against a largest one of 3.9e4 to 4e5), from the forces it carries; without them
`P >= I` and the factorization cannot fail. `P = L L^T` is a sparse Cholesky factorization in 6 x 6 blocks,
one node per subunit and one edge per bond, eliminated in minimum-degree order
(`include/dynamics/Block_cholesky.hpp`: no new dependency; GSL has no sparse direct solver).
`ProteinAssembly::build_lattice_factor()` builds it.

**When it is rebuilt.** When a subunit is added, when dt changes, and when it has aged: the count
of the first solve after a build is remembered, and once later solves have together taken
`proteinAssemblyImplicitRefreshIterations` (60) more iterations than they would have at that
count, the next step builds a new one. A build costs about 35 preconditioned iterations (in a
run that builds every 27 steps the builds are 3.7 % of the step and the 4.8 iterations of each
solve 14 %), so the rule spends on building about what the stale factor has cost. A stale factor
that has cost one solve the whole budget is replaced inside that solve, which starts again.

**The operator had to be made symmetric.** The torque is the derivative of the energy for a
rotation composed onto the subunit's current frame, the unknown is a rotation vector from the
start frame, and the two differ at first order: the directional difference of the force that
serves as `H v` is `H_c v + (1/2) T x v` on each subunit's rotation, with `H_c` the symmetric
Hessian and `T` the torque on the subunit. In a strained lattice `T` is not small, the operator
is not symmetric, and conjugate gradients are not entitled to converge on it. The plain iteration
does anyway, slowly; the preconditioned one stopped gaining at a relative residual of 3e-5 on a
shaken 25-mer and ran to the ceiling. With the factor the product therefore has that term taken
out (`relax_implicit()`), and the same solve reaches 1e-11 in 7 iterations. As a Jacobian of the
backward-Euler residual the symmetric operator is off by a term of relative size the lattice's
strain, so a single Newton iteration, the default, gives a step that differs from the plain
solver's by about that (2 % of the step on the test lattice, where one iteration of either
solver is 46 % from the converged step), and Newton iterated to convergence gives the same step
to 1e-7 of itself. `proteinAssemblyImplicitPreconditioner = none` keeps the solve of before,
arithmetic unchanged: its runs are byte-identical to those of the earlier binary (table).

**Negative curvature** ends the solve as before, with what was gained; if that is nothing, the
step is the positive model's, `P y = rhs`, within the cap, in place of the plain solver's
steepest descent. The preconditioned iteration meets it more often (41 against 11 of 24 000
solves at `gagKtheta` = 10^4), because it reaches every direction in a few iterations. A first
version also stopped where the curvature along a search direction fell under a tenth of the
factor's: that left the stiff lattice under-relaxed under thermal forcing (lattice energy 1345
against 352 pN nm) and was removed; the blow-up it guarded against came from the antisymmetric
term.

**The ceiling** is `proteinAssemblyImplicitMaxIterations` (200), and a solve that reaches it is
counted. The run ends with, for example,

```
[run_dynamics_flat] Implicit lattice solve: preconditioner factor, built 901 times, 41 solves stopped on negative curvature; 0 solves stopped at proteinAssemblyImplicitMaxIterations = 200 without converging.
```

**Measured** on the time-step ladder of `docs/integrator_options.md` (NERDSS lattice grown to 751
subunits in 24 000 steps on the clamped 300 nm sheet, one subunit every 32 steps, cap 0.1 nm; `t_`
thermal, `z_` T -> 0; one thread each, four runs at a time on the Mac; energies over the last
third; `analysis/integrator_study/precond_compare.py`, table in `precond_compare.md`):

| run | solver | CG / step | factor builds | stopped on negative curvature | stopped at the ceiling | steps at the cap | wall (s) | E_bend | E_bond | E_lattice (pN nm) | lattice radius (nm) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| `t_K1000_dt0.06` | none | 44.1 | | 0 | 0 | 1.9 % | 275 | 549 | 138.8 | 519.9 | 85.77 |
| | factor | 3.3 | 791 | 0 | 0 | 1.7 % | 178 | 549 | 138.7 | 518.3 | 85.73 |
| `t_Kth1e4_dt0.06` | none | 142.3 | | 11 | 0 | 1.3 % | 531 | 698 | 319.8 | 352.4 | 75.44 |
| | factor | 4.4 | 901 | 41 | 0 | 1.3 % | 184 | 697 | 319.4 | 352.8 | 75.42 |
| `t_Kth1e4_dt0.24` | none | 182.0 | | 11 | 5215 of 6000 | 7.8 % | 179 | 731 | 340.3 | 405.9 | 76.32 |
| | none, ceiling 2000 | 281.6 | | 11 | 0 | 7.8 % | 231 | 731 | 340.4 | 405.8 | 76.32 |
| | factor | 4.7 | 749 | 64 | 0 | 7.9 % | 79 | 729 | 337.8 | 412.0 | 76.22 |
| `z_K1000_dt0.06` | none | 36.1 | | 0 | 0 | 1.6 % | 270 | 336 | 79.8 | 375.4 | 81.30 |
| | factor | 3.4 | 827 | 0 | 0 | 1.4 % | 202 | 336 | 79.7 | 373.9 | 81.26 |
| `z_Kth1e4_dt0.06` | none | 114.4 | | 8 | 0 | 1.0 % | 499 | 522 | 209.7 | 236.7 | 73.06 |
| | factor | 4.2 | 905 | 33 | 0 | 1.0 % | 203 | 522 | 209.5 | 237.3 | 73.05 |
| `z_Kth1e4_dt0.24` | none | 185.2 | | 8 | 5214 of 6000 | 5.8 % | 162 | 528 | 214.9 | 278.1 | 73.25 |
| | none, ceiling 2000 | 255.8 | | 7 | 0 | 5.8 % | 214 | 528 | 214.9 | 278.1 | 73.24 |
| | factor | 4.6 | 749 | 58 | 0 | 6.4 % | 69 | 525 | 212.4 | 284.8 | 73.16 |

- **`none` is the solver of before.** The assembly logs of all six `none` runs are byte-identical
  to those the binary of 2026-12-03 wrote for the same inputs.
- **Iterations: 3.3 to 4.7 a step in place of 36 to 185**, the same at both stiffnesses and both
  steps. At dt 0.24 us the plain solve reached the old ceiling in 87 % of its steps; with the
  ceiling at 2000 it takes 256 to 282 iterations and gives the same energies, so those stops did
  no visible harm.
- **Energies.** At 0.06 us the two solvers agree to 0.1 % in the bending and bond energies and
  0.1 to 0.4 % in the lattice energy, thermal and cold alike (the thermal pairs share their noise
  and stay on the same trajectory). At 0.24 us the lattice energy is 1.5 to 2.4 % higher with the
  factor and the bond energy 0.7 to 1.2 % lower, against a step error of the scheme itself of
  +20 % in the lattice energy at that step (`ladder_table.md`). Iterating Newton
  (up to three, two taken) closes none of that gap: the cold run at 0.24 us gives 277.7 with the
  plain solve and 284.7 with the factor. What is left is, I think, the 6 % of steps cut at the
  cap and the 1 % ended on negative curvature, where the two iterations stop at different points
  of the same model; I did not test that separately. At the last frame the order is the other
  way round (403 against 410), so the difference is in the transients after each addition, not a
  drift.
- **Wall-clock**, at 375 subunits on average and one thread: 1.3 to 1.5 times faster at `gagK*` =
  1000, 2.5 to 2.9 times at `gagKtheta` = 10^4 and 0.06 us, 2.3 times at 0.24 us (2.9 to 3.1
  against the plain solve that converges). Four runs shared the machine, so these are good to
  about 10 %.
- **What a step is made of now** (`sample`, `t_Kth1e4_dt0.06` with the factor at 525 to 575
  subunits, to compare with the profile of `docs/integrator_options.md` section 2.2):
  `relax_implicit` 18 % (it was 45 %), of which the builds are 3.7 % and the block solves 2.6 %;
  `Mesh::calculate_scaffolding_energy_force`, which runs twice a step, 56 %, of which the lattice
  energy is 40 % and `std::vector<Matrix>` assignment 8 %. The lattice solve is no longer the
  largest part of a step; the Mesh's own lattice energy is.

- **On the periodic fluid tile** (`f_Kth1e4_dt0.06` of the same ladder: flips, elastic box,
  `gagKtheta` = 10^4; `precond_fluid.md`) the `none` run is byte-identical to the earlier
  binary's as well; the factor takes 4.4 iterations a step against 142.8 and 977 s against
  1296 s. The trajectories part at the first flip decided differently, so the energies agree
  only within the scatter between such runs: bending 1715 against 1720, bond 259 against 265,
  lattice 208 against 199 pN nm.

**A factor that ages.** In the ladder a subunit arrives every 32 steps, so the factor is never
old. To see it age, a 796-mer at `gagK*` = 10^4 was grown in 3975 steps on the thermal clamped
sheet and run 16 000 steps more (`~/slimed_runs/integrator_study/precond_aging`,
`precond_aging.md`; averages after 300 us):

| solver | CG / step | factor builds | wall (s) | E_bend | E_bond | E_lattice (pN nm) |
|---|---|---|---|---|---|---|
| none | 184.1 | | 1248 | 838 | 392.1 | 313.2 |
| factor, never rebuilt for age | 9.8, rising from 2.9 to 11.2 | 795 | 681 | 838 | 392.0 | 313.2 |
| factor, refresh budget 60 (the default) | 3.3 | 1125 | 655 | 838 | 392.0 | 313.2 |
| factor, refresh budget 0 | 3.2 | 8550 | 773 | 838 | 392.0 | 313.2 |

A factor 16 000 steps old still solves in 11 iterations, so nothing depends on the rule; the
default rebuilds every 49 steps here and is the cheapest of the three by a small margin. The
four runs agree in every energy to 0.03 %.

Tests: `BlockCholesky.*` (six: a ring with chords against the dense solve, the order and the fill
of a chain, accumulation and re-use, the identity, a matrix that is not positive definite,
misuse) and `ProteinAssembly.TheImplicitPreconditionerKeysParse`,
`ThePreconditionedImplicitStepIsTheSameStepInFewerIterations`,
`TheFactorIsKeptWhileItIsGoodAndRebuiltWhenTheLatticeGrows`,
`AStaleFactorIsRebuiltOnceItHasCostTheRefreshBudget`,
`ASolveStoppedAtTheIterationCeilingIsCounted`. The full suite passes (474 tests).

## 14. The lattice energy off the per-step path (2026-12-04)

With the solve preconditioned, more than half of a one-thread step at 550 subunits was
`Mesh::calculate_scaffolding_energy_force`, which every step runs twice: in the full evaluation
and in the bond-force refresh after the lattice has moved. Most of it was not the bond but the
lattice's internal energy (`calculate_gag_scaffolding_internal_energy`, 40 % of the step), which
walks every interaction through string-keyed lookups and `Matrix` temporaries and costs about 13
lattice force evaluations a call, and the reallocation of the per-point force vectors (8 %). The
lattice energy drives nothing in a dynamics run: it is a column of `EnergyForce.csv` and of the
assembly log and a part of `E_Total`. Three changes:

- **The Mesh remembers the lattice energy.** The no-argument
  `calculate_gag_scaffolding_internal_energy()` keeps its last result together with the state it
  belongs to: the stiffnesses and mode flags, a counter and a checksum for the reference
  geometry, and every active subunit's position and rotation, compared bit for bit. A step asks
  twice for the same lattice (the refresh after the lattice step, then the next full evaluation),
  so the second call returns the first's number and computes nothing. Nothing is tracked by hand:
  whatever moves a subunit, activates one, changes a stiffness or rebuilds the lattice is seen in
  the key (`Mesh::LatticeEnergyMemo`, `gag_scaffolding_energy_key()`). The overloads that take
  the points as an argument always compute.
- **The kernel gives the Mesh the energy** (`proteinAssemblyLatticeEnergy = kernel`, the
  default). Each time the assembly leaves the lattice in a new state
  (`ProteinAssembly::refresh_bond_forces()`), one pass of the closed-form kernel gives its energy,
  for the cost of one force evaluation, and hands it to the Mesh
  (`Mesh::set_gag_scaffolding_internal_energy()`); the Mesh's own routine then does not run in a
  step at all. It is the same function, equal to the Mesh's to 1e-9 of itself
  (`ProteinAssembly.AnalyticLatticeForcesMatchCentralDifferences`). `mesh` keeps the Mesh's own
  number.
- **The per-point force vectors are zeroed and copied in place** instead of being assigned,
  which freed and allocated a `Matrix` per subunit of the whole lattice twice a step; and
  `ProteinAssembly::poses()` reads the matrices' storage instead of calling a checked accessor
  per entry (9 % of a step once the rest was gone).

**Identity** (`t_K1000_dt0.06` and `t_Kth1e4_dt0.06` of the ladder with the factor, against the
runs of section 13; `~/slimed_runs/integrator_study/energy_path`). With `mesh` every output file
is byte-identical: energies, assembly log, protein frames, vertices, mesh and surface points.
With `kernel` the trajectory and the assembly log are byte-identical and `EnergyForce.csv`
differs in the lattice-energy column in 1 and 6 of 24 001 rows, by at most 1e-11 pN nm: the
lattice of two subunits at zero energy, where one routine prints 2.8e-18 and the other 2.2e-13.

**Wall-clock**, same conditions as section 13 (four runs at a time, one thread each):

| run | plain CG (before section 13) | factor | factor, energy remembered (`mesh`) | factor, `kernel` |
|---|---|---|---|---|
| `t_K1000_dt0.06` | 275 s | 178 s | 120 s | 91 s |
| `t_Kth1e4_dt0.06` | 531 s | 184 s | 125 s | 96 s |

On the periodic fluid tile (`f_Kth1e4_dt0.06`: flips, elastic box) the same holds: with `mesh`
all eight output files, the flip log and the box log among them, are byte-identical to the run
before the change; with `kernel` all but `EnergyForce.csv`, whose lattice-energy column differs
in 30 of 24 001 rows by at most 1e-8 pN nm. That run takes 1296 s with plain CG, 977 s with the
factor, 881 s with the energy remembered and 850 s with the kernel energy: at 750 subunits the
flips and the irregular-patch kernels are most of it.

**What a step is made of now** (`sample`, `t_Kth1e4_dt0.06`, factor and kernel, 525 to 600
subunits): `relax_implicit` 32 % (of which the factor builds, one every 27 steps in this ladder,
7 %); the surface bond, twice a step, 15 %; the membrane's face kernels 12 % and its step 7 %;
additions 9 % (every 32 steps here, every 1233 in production); the kernel pass for the energy
about 2 %; the key of the remembered energy 3.5 %. The Mesh's lattice-energy routine is gone
from the profile.

Tests: `ProteinAssembly.TheLatticeEnergyKeyParsesAndIsTheKernelByDefault`,
`TheLatticeEnergyIsRememberedOnlyForTheSameLattice` (a point moved by 1e-9 nm, a subunit turned
by 1e-9 rad, a subunit taken out and put back, a stiffness, a rest length: each is noticed and
the energy is the routine's; a full evaluation after a lattice step computes nothing),
`TheKernelGivesTheMeshItsLatticeEnergyAndTheSameTrajectory` (the Mesh's routine never runs, the
reported energy is the kernel's, the lattice goes the same way to the last bit as with `mesh`).
The full suite passes (477 tests).

**At production size (2026-12-05).** `docs/integrator_options.md` section 9.6: the two
production inputs with lattices of 250 to 3761 subunits, four threads, the old solve
(`none`, `mesh`) against the defaults in one binary. A step in the steady lattice goes from
14.5 to 4.3 ms at 1000 subunits on the clamped sheet and from 50.7 to 16.6 ms on the fluid
tile (caps of the NERDSS lattice), from 42.7 to 15.5 ms and from 120.8 to 31.0 ms at 3761 (flat
lattices of the same network); 2.8 to 3.5 iterations a step at every size. Those are the Mac's
figures (M5). On a Rockfish Xeon node (7 December, two passes) the same steps cost 22.4 → 6.5
and 81.1 → 26.5 ms at 1000 subunits, 72.2 → 28.4 and 214.8 → 55.8 ms at 3761: the same gain,
on a machine 1.2 to 1.8 times slower. Summed over a production run (one subunit per 1233
steps to 3761, then 5000 µs) that is 53 h → 13 h for the clamped sheet and 183 h → 44 h for
the fluid tile. A run that adds a subunit more often than about every 5 steps is slower with
the factor, which is rebuilt at every addition.

## 15. Checkpoint and restart (2026-12-07)

A growth of the NERDSS lattice does not fit into one 36 h job (`run044_p400_flip_Kth10000` was
stopped at 104.8 ms and 1417 of 3761 subunits). The dynamics driver can now be stopped and
continued. The keys are the minimizer's:

```
checkpointOutputFile = run.ckpt        # alias checkpointFile
checkpointOutputInterval = 30000       # iterations
restartInputFile = run.ckpt            # alias restartFrom; only in the job that continues
```

**Writing.** `run_dynamics_flat` checkpoints only when the parameter file names
`checkpointOutputFile` or `checkpointOutputInterval` (and the interval is positive; the file
is `slimed_restart.chk` when only the interval is given): an input that names neither runs as
before, to the byte. The checkpoint is written at the end of every
`checkpointOutputInterval`-th iteration, at the end of the run, and when the process receives
SIGTERM or SIGUSR1 (`timeout -s TERM`, as `job.sh` sends it; whether `scancel` or the queue's
own time limit reach the driver depends on how Slurm signals the batch step and has not been
tried): the driver finishes
the iteration it is in, writes the checkpoint, prints `Stop requested (signal): stopped after
iteration N` and returns normally, without the `vertex_final` files of a finished run. The
file is written beside itself (`run.ckpt.tmp`), synced and renamed, so a run killed while
writing leaves the previous checkpoint whole. A run that diverged writes none at the
divergence. Without the keys the signal kills the run as it always did.

**Restarting.** The same `input.params` plus `restartInputFile`, in the directory of the run,
with the same binary. The driver sets the run up from the parameter file as at the start
(mesh, lattice, bonds, reference areas, the box's mobility; it writes none of the start-up
files again), loads the checkpoint over it, cuts every output it appends to back to the length
recorded in the checkpoint (`EnergyForce.csv`, `meshpointinput.csv`, `surfacepointinput.csv`,
`inputproteins.csv`, `inputassembly.csv`, `inputbox.csv`, `inputEdgeFlips.csv`, the local
frames, or the binary trajectory of `docs/binary_trajectory.md`), removes the `inputface_<n>.csv` of later iterations, and goes on at the next
iteration, appending. So a run that was killed after its last checkpoint and had written past
it loses those rows and writes them again; nothing is repeated or missing. A checkpoint that
is damaged, cut short, of another mesh or lattice, or the minimizer's, and outputs that are
shorter than the checkpoint says, are refused before anything is changed. `maxIterations` may
be raised to extend a finished run; changing anything else between the jobs is not checked
(a different `timeStep` or `randomSeed` gets a note) and gives a different run.

**What the file holds** (`include/io/Dynamics_checkpoint.hpp`, binary, every double as its
eight bytes; 4.4 MB for the 400 nm tile with the 3761-subunit lattice): the control points
with their previous and reference positions, the per-term forces and energies the next step
is driven and logged with, the connectivity as it stands after the flips (edge table, every
neighbour list and one-ring in its order, the sparse surface solver's own tables), the box
and its running tension, the area and virial totals, the subunits (active set, order and
iteration added, positions, rotations, foot points as face and barycentric coordinates,
counters, the state of the addition's random stream), the poses the preconditioner was built
at and its refresh counters (the factor is rebuilt from them, with the same arithmetic), the
flip totals, and the output lengths. The thermal noise, the flip draws and the box noise are
counter-based (keyed on `randomSeed`, the iteration and the vertex or attempt), so they need
no state; the mean-height pin has no reference to carry. It is not the minimizer's file
(`SLIMED_RESTART_V2`): that one rebuilds the edge table and the neighbour lists from the
faces, which numbers the edges differently, and the flip sweep draws edges by their number.

**How exact.** At one thread the restarted run is the uninterrupted run, bit for bit, in
every output file. Checked on the production input (`precond_dt012/smoke`: periodic 400 nm
tile, elastic box, pinned mean height, flips, 3 wall substeps, the bonded NERDSS lattice on the
surface bond with the implicit step, re-binding every 50 steps; 12 000 steps) against the
binary from before the change: 15 restarts, among them at iterations 616, 617 and 618 (an
addition is at 617), 1000 and 1001 (a frame), 1050 and 1051 (a re-binding) and six SIGTERM
stops at arbitrary iterations, and separately five `kill -9` with restarts from the interval
checkpoint: all 27 output files identical. The same for a fast growth on that tile (a subunit
every 60 steps, 67 subunits, the factor rebuilt 151 times; 10 restarts, 4 kills) and for the
clamped 300 nm sheet without flips or box (12 restarts, 4 kills). With checkpointing on and
no stop, and with the keys absent, the outputs are also identical to the old binary's.

With several threads no two runs of this code are identical, restart or not: the energy, area
and virial totals are OpenMP reductions whose order of summation changes from run to run, and
the virial drives the box. Two uninterrupted 4-thread runs of the old binary on the
production input first differ in the box log's tension at iteration 1000, the first frame
after the start (0.0123041722358 against 0.0123041722344 pN/nm), in `E_bond` of the assembly
log at the same frame (0.02277802842 against 0.0227780398), in `EnergyForce.csv` at row 126
(the last printed digit of `E_HarmonicBond`); after 12 000 steps the control points still
agree to the eight digits of the frame and `E_bond` to nine, and the flip log holds the same
63 325 attempts with the same outcomes. A 4-thread run stopped twice by SIGTERM (restarted at
iterations 2131 and 5970) differs from the first of those two in the same places by the same
amounts (tension 0.0123041722343, `E_bond` 0.0227780388 at iteration 1000, the same row
126; the same eight and nine digits at the end): it is the continuation of the run, not a
copy of it to the last bit. For that, run at `OMP_NUM_THREADS=1`.

One thing found on the way: a refused flip trial flips the edge and flips it back, which
leaves the triangulation and its version number as they were but two neighbour lists in a
different order. The sparse surface solver is not rebuilt for it and keeps summing in the old
order. A restart that built the solver from the lists as they stand was one unit in the last
place off in the first step after any iteration whose flips were all refused; hence the
solver's tables in the file.

**`EnergyForce.csv`** used to be written once, when the run returned, so a run stopped by the
queue had none. It is now appended to as the run goes: the header and row 0 at the start, the
rows so far at every trajectory frame (every 1000 steps in a run without frames), at every
checkpoint and at the end. The finished file is the same, byte for byte.

**Not covered.** `beadEnabled`, `vertexMoveEnabled` and `lipidFlowMode = local | global`
carry state the file does not hold; the driver refuses to checkpoint or restart with them. The
CUDA backend is allowed but untested. The file is read back on the kind of machine that wrote
it (native byte order and struct layout), by the same build.

**On the cluster** (`analysis/nerdss_lattice/`): `make_run.py --checkpoint-steps N` writes the
two keys; `job.sh` stops the run at `RUN_HOURS` with `timeout -s TERM`, and a later job on the
same run finds `run.ckpt`, adds `restartInputFile` to `input.params` and continues, appending
to `run.log`, `time.txt` and `timing.txt` (`== part N` marks each job in `run.log`).
`cluster.sh chain <name> <jobs>` submits the first job with `CHAIN=<jobs - 1>`; each job that
was stopped with a checkpoint submits the next. `cluster.sh submit <name>` continues one job
at a time; `--export=ALL,FRESH=1` starts the run over. A finished run leaves `done.txt`.
Rebuilding the binary between the jobs of a chain (`cluster.sh build`) gives a continuation
that is not bit-identical and, if the checkpoint layout changed, a refusal.

**Tests** (`tests/test_dynamics_checkpoint.cpp`, 17): the byte stream; a fresh set-up loaded
from a checkpoint writes the same checkpoint, byte for byte, with the flipped connectivity in
the same order; damaged, short, foreign and minimizer files are refused and change nothing;
outputs are cut back, or refused when shorter than recorded; the signal sets the flag and
the handlers are put back; on a small periodic fluid sheet with the bonded lattice a run in
six pieces (stops on an addition, after one, on a frame, on a re-binding) writes the outputs
of the run in one piece, also after an iteration whose flips were all refused, after writing
past its checkpoint, and after a stop request in mid-run; the same on the clamped sheet;
interval checkpoints do not change the run; a run without the keys writes no checkpoint and
leaves the signal alone; the features above are refused.

## 16. Starting from a frame of an earlier run (2026-12-10)

`run044_p400_flip_Kth10000` ended before the driver could checkpoint. What it left are its
frames, and a run can now be started from one of them:

```
seedStateFile = seed.dat               # alias seedFrom
```

`analysis/nerdss_lattice/make_seed.py <run folder> <new run folder>` writes `seed.dat` and
the new folder's `input.params` (the old input with the key added; `--checkpoint-steps N` adds
the checkpoint keys, `--set KEY=VALUE` replaces or adds a key). It takes the last frame that
is whole in every output (or `--iteration N`): the control points from `meshpointinput.csv`,
the connectivity from the last `inputface_<n>.csv` at or before it, the box strain from
`inputbox.csv`, and from `inputproteins.csv` each assembled subunit's position, normal,
`added_at` and foot point. The numbers are copied as text. `cluster.sh seed <name> <new name>
[options]` does this on the cluster, where the run's files are.

**This is a new trajectory from the frame's configuration, not a continuation.** A frame does
not hold what a checkpoint holds:

| not in a frame | what the seeded run does |
|---|---|
| a subunit's rotation about its normal (only the normal is logged) | fitted, see below |
| the edge numbering and the order of the neighbour lists | rebuilt from the faces: the flip sweep draws other edges, the surface solver sums in another order |
| the coordinates past their printed digits (8 for control points, 10 for subunits) | taken as printed; periodic images are placed from their sources and the strained offsets |
| forces, virials, the box tension of the last step, the preconditioner | evaluated again; the factor is built at the first lattice step |
| the random streams | the noise is keyed on `randomSeed`, iteration and vertex, so it is what the old run would have drawn; the trajectory still differs from the first step, by the rows above |

What is kept is what the set-up fixes from the input, exactly as a restart keeps it: the
relaxed area and volume (`area0` is the flat sheet's, 166 277 nm² for run 44, not the budded
sheet's), the box mobility, the reference coordinates (strained with the box), the divergence
bounds, the lattice's reference placement. That is why the seed goes over a normal set-up
(`slimed::apply_dynamics_seed`, `src/io/Dynamics_seed.cpp`) instead of being read as a mesh
file: `meshVerticesFile` would take all of these from the budded sheet.

**The frames of the subunits.** The logged normal fixes two of a subunit's three angles. The
third is first set per subunit, in closed form, to the turn about the normal that brings its
reference bond directions closest to the directions of its assembled neighbours as they
stand; then the lattice energy is minimized over those angles alone, all subunits together
(conjugate gradients on the kernel's torque about each normal), with positions and normals
held. The run the frame came from relaxes rotations much faster than positions move
(rotational mobility × stiffness × dt = 0.01 × 10⁴ × 0.06 = 6 per bond and step, implicit), so
its frames sat at that minimum to within one step's lag. For the frame used here the check is
the run's own log: `E_lattice` 73.97403 pN nm logged at iteration 1 740 087, 75.79 from the
bond directions alone, 73.97404 after the minimization (largest turn 0.0016 rad), and `E_bond`
179.771083 against the logged 179.771081, largest bond stretch 1.134865 against 1.134865 nm.

**Where the seeded run starts.** A frame is written in the middle of a pass of the driver's
loop: after the step, before the force evaluation, the flip sweep, the proteins' relaxation
and the addition that may be due. The seeded run evaluates the frame's state, writes its
starting outputs under the frame's iteration N (`inputface.csv`, the first rows of
`inputassembly.csv`, `inputbox.csv`, `inputproteins.csv`, `meshpointinput.csv`,
`inputface_N.csv`, `EnergyForce.csv`), and enters the loop in the pass that wrote the frame,
after its outputs: flips of iteration N − 1, relaxation and addition of N. Without that a
monomer due at the frame's own iteration would never be added. Iterations, and so the
addition schedule, the frame labels and the times of the logs, count on from N; the old run's
rows are not copied. `EnergyForce.csv` has no iteration column: its first row is N.

**With the checkpoint.** A seeded run checkpoints and restarts like any other; a restart
reads the checkpoint and ignores `seedStateFile`, which stays in the input. Refused with the
same features as the checkpoint (`beadEnabled`, `vertexMoveEnabled`, `lipidFlowMode = local |
global`); a seed of another mesh (vertex or face count), a connectivity that is not a
manifold, a box strained along an axis that does not wrap, and subunits that are not a
cluster grown on this lattice are refused, the unreadable ones before anything is written.

**Checks.** Locally (M5, 4 threads), a run seeded from the copy of run 44's frame at
iteration 1 740 087 (1412 subunits) and taken 6700 steps: it adds the monomers the old run
added in the 0.4 ms it ran past that frame, in the same order at the same iterations (1853,
1177, 452, 1611, 70, known from the old `run.log`), within 0.05 to 0.15 nm of where the old
run put them, and at the next frame (1 746 754) has 1417 subunits, `E_bond` 181.6 and
`E_lattice` 59.0 pN nm against 182.8 and 64.0 in the old run's last log row.

**Tests** (`tests/test_dynamics_checkpoint.cpp`, 9, suite `DynamicsSeed`): the seed file
returns what it was given and files that are not seeds are refused; a set-up run to a frame
and a second set-up seeded from its state agree in connectivity, control points, image
offsets, reference coordinates, box, subunits, normals and foot points, keep the flat sheet's
`area0` and box mobility, and the fitted frames have a lattice energy not above the true
state's and lie within 0.05 rad of it (periodic fluid and clamped; the rigid mode by its
translation); a driver run seeded from the files of another starts at that frame's iteration
with its state, writes its own outputs from there and has the other run's subunits at every
later frame; a seeded run in four pieces writes the outputs of the seeded run in one piece;
seeds that cannot be used stop the run before it writes anything.

## 6f. The 1 s runs (finished 2026-11-07 and 2026-11-08)

Both ran to 1 s on Rockfish with the corrected coupling and the settings of section 6e (300 nm,
`lFace` 10, dt 0.02 us, tension 0.1 pN/nm, one monomer per millisecond, so the lattice is
complete at 109 ms): the rigid one in 46 h, the bonded one (stiff lattice, mobility 1e-4) in 70 h,
just inside the 3-day limit. Data in `~/slimed_runs/protein_assembly/S1v4_results/`, figures
`docs/figures/protein_assembly_S1_{rigid,bonded}_summary.png`. "Bud" below is the membrane
height within 7 nm of the lattice's centre minus the far field (the 4 nm stencil of the analysis
script often finds no vertex on this mesh).

**Rigid: the lattice walks to the frame.** Bound to a frozen mesh through bonds that are re-chosen
every step, the rigid lattice diffuses sideways: its mean square displacement over 10 ms is
5500 nm^2, D = 0.14 nm^2/us (0.14 um^2/s, a plausible value for an 80 nm object in a membrane,
though here it is set by the bond re-binding, not by any viscosity). Over the second it travels
97 nm net and comes within 25 nm of the clamped frame (164 nm from the centre at the farthest).
While it is still more than 60 nm from the frame (320 frames after 150 ms) the bud is
10.5 +- 2.2 nm and the rim 20 to 27 nm out sits 5.5 nm up; near the frame the tail of the K0
profile is cut and the bud reads 8.1 to 8.4 nm. So the 14 nm of section 6e's 20 ms runs is not
reproduced: those lattices had wandered 30 nm, these 100, and the bud of a cap next to a clamp is
not the free-sheet bud. A 1 s run of a mobile lattice on a 300 nm clamped sheet is a run of the
lattice's walk; the sheet would have to be larger, periodic, or the lattice's lateral motion
suppressed, before the bud height at 1 s means more than it did at 20 ms.

**Bonded at mobility 1e-4: still relaxing at 1 s.** The lattice does not walk (1.8 nm in the
second) and holds 1.1 to 1.3 pN nm of strain (0.3 kT) with 135 to 145 pN nm in the membrane
bonds, but its centroid rises monotonically through the whole run, from -2.8 nm at 109 ms to
+0.2 nm at 1 s, and the bud from 0.5 nm (150 to 400 ms) to 2.4 nm (700 ms to 1 s), without
levelling off. That is the mobility: a 109-mer whose subunits each move at 1e-4 nm/(pN us)
rises under the net membrane force 1000 times slower than the rigid lattice at 0.1. The bonded
1 s run therefore is not a bonded-lattice result but an under-relaxed one; the implicit step of
section 9 exists so that it can be repeated at the physical mobility, and that run is in
progress on the Mac (`~/slimed_runs/protein_assembly/S1v5_local/`, mobility 0.1, implicit,
about 3 days).

| run | bud (nm) | rim at 20-27 nm (nm) | E_bond (pN nm) | E_lattice (pN nm) | lateral motion |
|---|---|---|---|---|---|
| rigid, > 60 nm from the frame | 10.5 +- 2.2 | 5.5 | 116 | 0 | 97 nm in 1 s, D = 0.14 nm^2/us |
| rigid, 400-1000 ms (near the frame) | 8.3 +- 1.7 | 3.2 | 119 | 0 | |
| bonded 1e-4, 700-1000 ms | 2.4 +- 0.9 | -2.4 | 134 | 1.15 | 1.8 nm in 1 s |

## 7. What stays the same, and the tests

The byte-identity gate of the shipped periodic workload (`input.params` shrunk to a 100 nm sheet,
300 iterations, `isEnergyHarmonicBondIncluded = false`, serial Release build on both sides,
2026-11-02): all eight dynamics outputs are identical between `main @ 4f762b0` and this tree. The
change to the Brownian step is gated on `isEnergyHarmonicBondIncluded`, the activity mask is empty
unless the assembly fills it, and the per-interaction energy accumulates its terms in the order the
whole-lattice loop did, so a Gag or idealized-lattice minimizer run is unchanged too. The full unit
suite passes (438 tests). `tests/test_protein_assembly.cpp` covers: the keys parse; the sample
lattice is read, bonded (56 bonds, radius 50 nm) and oriented (seed at the centre, `lbond` below
the membrane, normal +z, the rest of the sphere below its tangent plane, only the seed bonded);
rigid growth adds every monomer, each bonded to an earlier one, without moving any; bonded placement
reproduces the lattice at zero energy, with vanishing lattice forces that turn restoring when a bond
is stretched; bonded relaxation takes a stretched bond back; rigid relaxation translates every
monomer by `mobility * F * dt`; the Metropolis test refuses a strained monomer and takes a favoured
one; the bond force is in the step's nodal force; a disconnected lattice is refused; and the driver
runs end to end on a tiny sheet and writes both logs with the right row counts.

## 8. Not covered, and what to do next

- **No Brownian motion of the proteins.** The lattice (rigid) or every subunit (bonded) relaxes
  deterministically; the only noise reaching it is the membrane's. A Brownian step on the proteins
  with the same mobilities (`sqrt(2 mobility kT dt)` per axis, and the rotational analogue) is a
  small addition once the question needs the proteins' own diffusion. Likewise the Metropolis
  addition is one-way: nothing dissociates, so the `metropolis` acceptance biases the pathway but
  does not sample a grand-canonical ensemble. A removal move with the same `dG` would complete it.
- **The rigid lattice does not rotate.** A torque from asymmetric growth tilts the membrane, not the
  lattice. Adding the rotational step of the bonded mode to the rigid body is straightforward.
- **One vertex per bond** was the limitation that section 10 removes: `scaffoldingBindingSite =
  surface` bonds every monomer to its own closest point of the limit surface. It is the default
  since 2026-12-01; every run before 2026-11-30 used `vertex`, and its parameter file needs
  `scaffoldingBindingSite = vertex` added to reproduce it.
- **The vertex-move sweep does not price the bond.** `Mesh::vertex_move_sweep()` differences
  bending, the mesh terms and the constraints; a move of a control point a monomer is bonded to
  (or, under the surface bond, of any control point of its face) changes the bond energy too, and
  that is not in its Metropolis difference. The flip sweep does price it (section 10.3). No
  assembly run has used vertex moves.
- **The bond is isotropic.** `getDistance()`'s sign convention keeps the membrane on the outer side
  of the lattice, but the bond does not care which direction the monomer's normal points. A bond
  along the normal (`d = n . (x_v - x_i)`) would tie the membrane's orientation to the lattice's.
- **The `phi` torsions need a reference with real interfaces.** Built from a point cloud the
  interfaces lie on the bond, `theta = pi`, and `phi` is undefined, as in NERDSS. Point the bonded
  mode at a NERDSS `.dat`/`.inp` pair (`isGagScaffoldingEnergyIncluded`) for the full six-term bond.
