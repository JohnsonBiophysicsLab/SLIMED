# Integrator options for assembly runs at the scale of the NERDSS lattice

**Date:** 2026-12-04. **Status:** a study, of which recommendation 1 is implemented and
measured: the preconditioner of the lattice solve, with the iteration ceiling made a parameter
and logged (sections 9.1 to 9.4), and the lattice energy off the per-step path (section 9.5). Section 9.6 times
the result at production size (to 3761 subunits, four threads, on the Mac on 5 December and on Rockfish on 7 December). Sections 0 to 8 are the study as written before that and
are left as they were, including its estimates.
**Question:** which algorithms or integration methods could relax the time-step limits or
otherwise cut the wall-clock cost of a `proteinAssemblyEnabled` run with 3761 subunits and 5178
bonds grown over 280 ms (`analysis/nerdss_lattice/README.md`), in the spirit of the implicit
lattice step of `docs/protein_assembly.md` section 9.
**Scripts and tables:** `analysis/integrator_study/` (section 8). **Runs:**
`~/slimed_runs/integrator_study/`, binary identical to `build-omp/bin/membrane_dynamics` of
2026-12-03 03:23.

Every number carries its origin:

- **[M]** measured in this study;
- **[M-doc]** measured earlier, in the document named;
- **[D]** derived here from those numbers or from the equations of the step;
- **[C]** taken from the cited source (section 7). Sources marked † I cite from memory and did not
  re-read for this report.

## 0. The answer

1. **At lFace 20 the membrane does not limit the step.** With `diffConst` = 0.0625 the explicit
   bending step is stable to about 5 µs and accurate to 2.6 µs, and the walls are already
   substepped [M-doc, rescaled: D]. The production step of 0.06 µs is set by two other things.
2. **The stability limit is the membrane-lattice bond.** Membrane and lattice both move under the
   bond force evaluated at the start of the step, which is an explicit Euler step on the bond's
   relative coordinate. Its rate under a complete lattice is `k (ρ a D/kT + μ_p)` = 2.1 per µs,
   so the step is unstable at 0.95 µs and overestimates the bond's fluctuation by `Γ dt / 2`: 6 % at
   0.06, 13 % at 0.12, 25 % at 0.24 µs [D]. The ladder agrees: at T = 1 runs at 0.12 µs are
   indistinguishable from 0.06, at 0.24 the bond energy is 11 % up, at 0.48 it is 24 % up, and 0.96
   fails, on the clamped sheet and on the fluid tile; without noise, bending and bond energies hold
   to 0.1 % up to 0.24 µs [M].
3. **The cost limit is the lattice's implicit solve.** It is unpreconditioned conjugate gradients
   on a system whose condition number is `1 + μ k_max dt`: 46 to 56 iterations a step at
   `gagK*` = 1000, 110 to 180 at `gagKtheta` = 10⁴, each a full lattice force evaluation, serial,
   and the count grows as √dt, so a larger step buys only √dt [M]. At 550 subunits it is 45 % of a
   one-thread step, and another 25 % is the Mesh's slow lattice-energy routine, which runs twice
   a step for a number that is only logged [M].
4. **Recommended first:** (a) precondition that solve with a sparse factorisation of the lattice
   Hessian, refreshed every few hundred steps: 4 to 7 iterations at any stiffness and any step,
   against 54 to 630 without [M]; with it, take the lattice energy off the per-step path and lift
   the 200-iteration ceiling. (b) Then raise the step to 0.12 µs, which needs no new code, and to
   0.24 µs once the bond force is re-evaluated in the existing wall substeps. Projected for the
   complete lattice on the cluster: clamped sheet 57 h → 14 h (0.12) or 8 h (0.24); fluid tile
   with `gagKtheta` = 10⁴ about 150 h → 29 h or 19 h [D, ±30 %].
5. **Not worth doing for these runs:** an implicit, IMEX or exponential step for bending (the
   wrong limit at lFace 20), a rigid-body split or deflation of the lattice (six rigid modes among
   22 566, with a continuum of soft modes above them [M]), a quasi-static lattice, block-Jacobi or
   incomplete factorisations, Leimkuhler-Matthews noise (it does not combine with the wall
   substeps [D]), and `proteinAssemblyPropagateInterval` > 1.
6. **Not an integrator, but decisive for a 36 h queue:** the dynamics driver cannot restart an
   assembly run. With a restart none of the above is needed to *finish* a run, only to finish it
   sooner.

## 1. How a step is built today

Read from `src/Run_dynamics_flat.cpp`, `src/dynamics/Dynamic_model.cpp`,
`src/dynamics/Protein_assembly.cpp`, `include/dynamics/Lattice_kernel.hpp`,
`src/energy_force/Scaffolding_surface_binding.cpp`, `src/mesh/Edge_flip_sweep.cpp`; the order is
also written out in `docs/surface_binding.md` section 5.1.

1. **Membrane Brownian step** (`DynamicModel::next_step`). The limit surface `S = M C` moves by
   `(D dt / kT) M^-T F_C + sqrt(2 D dt / n) ξ`, Euler-Maruyama with a scalar mobility in `S`. `F_C`
   is the force of the last full evaluation: bending, area, the membrane-lattice bond, and `1/n` of
   the wall force.
2. **Wall substeps** (`mesh_force_substeps`, `n - 1` of them): tether, altitude floor and crease
   wall only, each with its share of the noise. The bond force is not re-applied in them.
3. **Elastic box** step, if on.
4. **Full energy and force evaluation** (`Compute_Energy_And_Force`): every face's patch kernel,
   then `finalize_energy_and_force`, which evaluates the bond and the lattice energy through the
   Mesh's own routine (`calculate_gag_scaffolding_internal_energy`).
5. **Edge-flip sweep**, serial Metropolis, a Poisson number of attempts with mean
   `edgeFlipAttemptRate × dt × edges`; then the incremental force update of the flipped patches.
6. **Lattice step** (`ProteinAssembly::relax`). `relax_implicit` takes one linearly implicit Euler
   step of all active subunits (6 degrees of freedom each): `(I + dt S H S) y = dt S G`, `S` the
   square root of the mobilities, `H` the lattice Hessian, by conjugate gradients from zero to a
   relative residual of 10⁻⁴, at most 200 iterations, `H v` from one directional difference of the
   closed-form force (one pass over all bonds), Steihaug's truncation at
   `proteinAssemblyImplicitMaxStep`. The membrane's force on the subunits is the reaction of the
   bond force that drove step 1, held: it is not part of `H`.
7. **Re-binding** of every foot point on `proteinAssemblyRebindInterval`, then
   `refresh_scaffolding_bond_forces`, which calls `calculate_scaffolding_energy_force` and so
   evaluates the Mesh's lattice energy a second time.
8. **Addition** of a subunit when due; every foot point is searched again.

So three different integrators act in one step: explicit Euler-Maruyama for bending, area and the
bond; substepped Euler-Maruyama for the walls; linearly implicit Euler for the lattice's internal
forces. The lattice has no noise of its own.

## 2. What limits these runs now

Production values: lFace 20 nm, `diffConst` 0.0625 nm²/µs (D lFace² = 25), κ = 83.4 pN nm,
kT = 4.17 pN nm, dt 0.06 µs with 2 wall substeps, bond `k` = 4.5 pN/nm, subunit mobility
0.1 nm/(pN µs) and 0.01 /(pN nm µs), interface distance 0.9 nm.

### 2.1 The time step, term by term

| term | how it is integrated | rate that matters | stable to | within 5 % to | origin |
|---|---|---|---|---|---|
| walls (tether, altitude, crease) | Euler-Maruyama in substeps | mask-amplified, up to 16 D/kT per control point | substep ≤ 0.08 µs (D dt_sub ≤ 0.005 nm²) | not the limit | [M-doc] `resolution_limits.md` 2.6.2, rescaled by D [D] |
| bending | explicit Euler-Maruyama | Γ(q) = D a κ q⁴ / kT; 0.043 per µs at q lFace = 2 | 5 µs (D dt = 0.32 nm² ran, 0.48 diverged) | 2.6 µs (Γ dt ≤ 0.1) | [M-doc] 2.6.5, rescaled [D] |
| membrane-lattice bond | explicit Euler on both sides, from one force | Γ_b = k (ρ a D/kT + μ_p) = 2.1 per µs under a complete lattice (ρ = 0.071 nm⁻², a = 346 nm², 24.5 bonds a vertex); 0.85 per µs at the lattice's edge | 0.95 µs | 0.05 µs (Γ_b dt / 2) | [D], section 3.4; ladder [M] |
| lattice, internal | linearly implicit Euler | up to 2400 per µs (K = 1000), 24 000 per µs (K_θ = 10⁴) | any step | soft modes (0.0005 to 0.07 per µs) are resolved, stiff ones are slaved | [M] section 3.2 |
| lattice, non-linearity | step cap 0.1 nm | | the cap binds on 2 % of steps at 0.06 µs, 10 % at 0.24, 68 % at 0.48 (fast growth) | | [M] section 3.1 |
| elastic box | explicit | 0.5 per µs | rate × dt < 1: 2 µs | | [M-doc] `elastic_box.md` |
| re-binding | every 100 steps = 6 µs | bonds swing off their normals when held for more than about 24 µs | | | [M-doc] `nerdss_lattice/README.md` |
| flips | Poisson attempts per µs | no limit; attempts per step grow with dt | | | code |
| addition | one per 74 µs | | | | input |

Two remarks.

- **Γ_b does not depend on lFace** as long as D lFace² is held, because the bonds per vertex grow
  as lFace² and the vertex mobility falls as lFace⁻² [D]. The bending bounds scale as lFace⁴ in
  time: 0.03 µs stable and 0.01 µs accurate at lFace 5, 0.48 and 0.16 µs at lFace 10, 5 and 2.6 µs
  at lFace 20. So at lFace 5 bending limits the step, at lFace 10 bending and the bond are
  comparable, and at lFace 20 only the bond is left. Everything recommended below is for lFace 20;
  section 4.3 says what changes on a finer mesh.
- **The 5 % column is about the equilibrium fluctuation of that term.** For the bond it is the
  bond-length variance (0.036 nm² under a full lattice), which is not an observable of these runs;
  the budding shape lives in modes with Γ of 0.003 to 0.05 per µs. That is why 0.12 µs changes
  nothing that was measured (section 3.1).

### 2.2 Where the wall-clock goes

Measured by the production jobs on a Xeon 6248R node with 4 threads [M-doc,
`analysis/nerdss_lattice/README.md`]: the clamped sheet at `gagK*` = 1000 costs about 3 ms a step
at the start and 0.023 ms more per subunit (the README's figure); the periodic fluid tile at
`gagKtheta` = 10⁴ costs 22 ms a step at 50 subunits, with the solver at 109 iterations against 39.
Integrated over the growth (4.64 million steps, 1880 subunits on average) that is about 57 h for
the clamped run and 150 to 180 h for the fluid one [D], against 36 h per job and no restart. The
two clamped jobs bracket the estimate: 22.6 ms a step on average to 1579 subunits (12 h 14 min)
and 26.5 ms to 2553 subunits (23.2 h), which is 0.025 and 0.018 ms per subunit and puts the
complete lattice at 48 to 59 h [D from M-doc].

A profile of one ladder run (`t_K1000_dt0.06`, one thread on the Mac, 535 to 560 subunits, 10 s
of `sample`, 7559 samples on the main thread) [M]:

| part of the step | share |
|---|---|
| `relax_implicit`: the conjugate-gradient solve (lattice kernel, `atan2`, `gsl_matrix_get` on the held membrane force, pose copies) | 45 % |
| `refresh_scaffolding_bond_forces` after the lattice step | 18 %, of which 13 % is `calculate_gag_scaffolding_internal_energy` |
| `finalize_energy_and_force` in the full evaluation | 18 %, of which 13 % is the same routine again |
| `std::vector<Matrix>` assignment and allocation in those two | about 9 % (inside the two rows above) |
| membrane patch kernels (`compute_face_energies_and_forces`) | 3 % |
| membrane step, wall substeps, surface solves | about 5 % |
| addition (re-binding all foot points; every 32 steps here, every 1233 in production) | 3 % |

So with a few hundred subunits the membrane is already under a tenth of the step, and a quarter
of the step is the Mesh's string-keyed lattice energy, computed twice for the `E_Total` column.
That routine sits in an OpenMP region and the solve does not, so on four threads the solve's share
is larger: about 70 % of the per-subunit cost at K = 1000 and more at K_θ = 10⁴ [D].

For the fluid tile the membrane part is different: the 22 ms are the irregular-patch kernels of a
mesh that flips have made irregular, plus the flip sweep itself (2.6 attempts a step at 0.9 ms
each on an M5 core, [M-doc]). The kernels are paid per step, the flips per microsecond.

## 3. Experiments

### 3.1 A time-step ladder of the present scheme

`make_ladder.py`, `reduce_ladder.py`; runs in `~/slimed_runs/integrator_study/ladder` and
`fluid`; full tables in `analysis/integrator_study/ladder_table.md` and `fluid_table.md`.

The production set-up on the 300 nm clamped sheet with only the step changed, and every interval
that the parameter file counts in steps held fixed in *time*: one subunit every 1.92 µs, foot
points re-found every 5.76 µs, wall substeps of at most 0.04 µs. The lattice grows to 750 subunits
in 1.44 ms, forty times faster than production, so this tests the scheme under a strong drive and
not the budding pathway. Energies are means over the last third (500 to 750 subunits). One seed
per row; the runs shared the Mac with each other, so the wall times are relative only.

**T = 1, `gagK*` = 1000, cap 0.1 nm** [M]:

| dt (µs) | substeps | steps cut at the cap | CG per step | E_bend (pN nm) | E_bond | E_lattice | largest bond stretch (nm) | lattice radius (nm) | wall s per simulated ms |
|---|---|---|---|---|---|---|---|---|---|
| 0.03 | 1 | 1 % | 32 | 542 ± 42 | 136 | 499 | 1.50 | 84.6 | 577 |
| 0.06 | 2 | 2 % | 46 | 549 ± 43 | 139 | 520 | 1.64 | 85.8 | 275 |
| 0.12 | 3 | 5 % | 66 | 549 ± 50 | 139 | 563 | 1.68 | 86.0 | 146 |
| 0.24 | 6 | 10 % | 88 | 569 ± 43 | 154 | 604 | 1.85 | 87.5 | 93 |
| 0.48 | 12 | 68 % | 35 | 566 ± 48 | 172 | 840 | 1.82 | 87.6 | 48 |
| 0.96 | 24 | 99 % | 6 | fails: bonds stretched 18 nm, E_bond 6660 | | | | | |

**T = 1, `gagKtheta` = 10⁴** [M]:

| dt (µs) | steps cut at the cap | CG per step | E_bend | E_bond | E_lattice | largest bond stretch (nm) | lattice radius (nm) | wall s per simulated ms |
|---|---|---|---|---|---|---|---|---|
| 0.03 | 1 % | 105 | 692 ± 57 | 310 | 341 | 2.44 | 74.5 | 1118 |
| 0.06 | 1 % | 155 | 698 ± 59 | 320 | 352 | 2.35 | 75.4 | 803 |
| 0.12 | 3 % | 191 | 705 ± 73 | 316 | 383 | 2.94 | 75.2 | 537 |
| 0.24 | 8 % | 179 | 731 ± 57 | 340 | 406 | 2.88 | 76.3 | 260 |
| 0.48 | 59 % | 93 | 746 ± 64 | 386 | 526 | 3.14 | 76.1 | 119 |
| 0.96 | 98 % | 18 | fails: bonds stretched 23 nm, E_bond 17 000 | | | | | |

**T → 0** (`KBT` and `diffConst` × 10⁻⁶: every rate unchanged, no noise, so the runs follow one
trajectory), `gagK*` = 1000, differences from the run at 0.03 µs (E_bend 336, E_bond 80,
E_lattice 366 pN nm) [M]:

| dt (µs) | cap 0.1 nm: E_bend | E_bond | E_lattice | cap scaled with the step (nm): E_bend | E_bond | E_lattice |
|---|---|---|---|---|---|---|
| 0.06 | +0.1 % | +0.2 % | +2.5 % | (0.1) the same run | | |
| 0.12 | +0.3 % | +0.5 % | +7.9 % | (0.2) +0.1 % | 0.0 % | +3.3 % |
| 0.24 | +0.7 % | +1.4 % | +19.7 % | (0.4) +0.1 % | −0.1 % | +6.9 % |
| 0.48 | +1.7 % | +4.0 % | +50 % | (0.8) +2.8 % | +5.5 % | +139 % |
| 0.96 | fails (bonds stretched 8 nm) | | | (1.6) fails | | |

The same at `gagKtheta` = 10⁴, cap 0.1 nm, differences from 0.03 µs (E_bend 521, E_bond 209,
E_lattice 231 pN nm) [M]:

| dt (µs) | E_bend | E_bond | E_lattice | steps cut at the cap | CG per step |
|---|---|---|---|---|---|
| 0.06 | +0.1 % | +0.3 % | +2.7 % | 1 % | 122 |
| 0.12 | +0.5 % | +0.9 % | +8.3 % | 2 % | 183 |
| 0.24 | +1.3 % | +2.7 % | +20.6 % | 6 % | 184 |
| 0.48 | +4.3 % | +9.5 % | +67 % | 19 % | 146 |
| 0.96 | fails at 636 subunits | | | | |

**Periodic fluid tile** (400 nm, elastic box, flips at 0.05 per edge per µs, `gagKtheta` = 10⁴,
T = 1, cap 0.1 nm) [M]:

| dt (µs) | steps cut at the cap | CG per step | E_bend | E_bond | E_lattice | largest bond stretch (nm) | lattice radius (nm) | flips accepted | wall s per simulated ms |
|---|---|---|---|---|---|---|---|---|---|
| 0.06 | 1 % | 155 | 1720 ± 136 | 265 | 199 | 2.45 | 70.0 | 24.2 % of 63 760 | 1351 |
| 0.12 | 3 % | 193 | 1615 ± 135 | 239 | 175 | 2.42 | 69.8 | 24.4 % of 64 002 | 984 |
| 0.24 | 7 % | 183 | 1634 ± 108 | 244 | 218 | 2.52 | 69.2 | 24.1 % of 64 384 | 697 |
| 0.48 | 53 % | 109 | 1716 ± 147 | 290 | 271 | 2.24 | 70.1 | 24.0 % of 64 724 | 458 |
| 0.96 | 98 % | | fails at 0.87 ms (454 subunits), energies not finite | | | | | |

(`ladder_table.md` and `fluid_table.md` have every column of every run.)

What it shows:

- **Membrane and bond are unaffected up to 0.24 µs when there is no noise.** With the cap scaled,
  the bending and bond energies of the deterministic trajectory agree to 0.1 % from 0.03 to
  0.24 µs. The explicit bond is therefore not a *deterministic* accuracy problem below its
  stability limit: what a larger step changes is the thermal part.
- **At T = 1, 0.12 µs is clean and 0.24 µs is not quite.** At 0.12 the bending and bond energies
  equal those at 0.06 to the noise (549 and 139 pN nm in both). At 0.24: E_bond +11 %, E_bend
  +4 %, the lattice 1.7 nm flatter; at 0.48: E_bond +24 %.
- **The rise of the bond energy is the explicit bond's thermal excess, quantitatively.** Take the
  bond energy without noise (80 pN nm) as the part that is mean stretch and the rest as thermal.
  The model of section 3.4 multiplies the thermal part by 1.03, 1.05, 1.12, 1.26 and 1.70 at
  0.03 to 0.48 µs; with a thermal part of 56 pN nm at dt → 0 that gives 138, 139, 142, 151 and
  175 pN nm, against 136, 139, 139, 154 and 172 measured [D against M]. At `gagKtheta` = 10⁴
  (209 pN nm without noise, thermal part 98): 310, 312, 318, 332 and 376 against 310, 320, 316,
  340 and 386.
- **The lattice energy rises with the step, for two reasons.** More than half of the rise at a
  fixed cap is the cap (it binds on 5 to 10 % of steps at 0.12 to 0.24 µs; scaled with the step it
  binds on 1 to 2 %). The rest, +3 % at 0.12 and +7 % at 0.24 µs with the cap scaled, I attribute
  to the first-order lag of backward Euler behind a lattice that is driven by an addition every
  1.92 µs (8 steps at 0.24 µs); that attribution was not tested separately. In production an
  addition comes every 74 µs, so this part should be smaller there; it is the term to watch in a
  pilot.
- **0.48 µs is past the accurate range and 0.96 µs past the stable one**, where section 2.1 puts
  them (Γ_b dt = 1 and 2), on the clamped sheet and on the fluid tile alike. A cap of 0.8 nm,
  close to the interface distance of 0.9 nm, lets the lattice energy run away at 0.48 µs, so the
  cap should not exceed about 0.4 nm.
- **Throughput grows less than the step**: 275 → 146 → 93 s per simulated ms at K = 1000, because
  the solver count rises 46 → 66 → 88. At `gagKtheta` = 10⁴ the count is 105 at 0.03 µs, 155 at
  0.06 µs and sits at 180 to 190 from 0.12 µs on, against the code's ceiling of 200: many of those solves stop
  unconverged without saying so.
- **The fluid tile behaves the same, and flips do not care.** Acceptance is 24 % at every step
  from 0.06 to 0.48 µs, close to the production run's 26 %. From 0.06 to 0.24 µs the three runs
  differ by their own scatter and not by a trend (E_bend 1720, 1615, 1634; E_bond 265, 239, 244;
  E_lattice 199, 175, 218 pN nm): with flips each run is a different realisation, and one seed
  resolves nothing below about 10 %. 0.48 µs stands out in the lattice energy and 0.96 µs fails.

### 3.2 The lattice's implicit system

`lattice_system.py` rebuilds `A = I + dt S H S` in numpy from the energy of
`Lattice_kernel.hpp` (σ, θ1, θ2, ω per bond, idealized mode) on the production lattice, with the
bond Hessians from second differences. Its growth order reproduces the code's first additions
(626, 989, 457, 366, ...) and its iteration counts reproduce the runs': 43 at 49 subunits and
K = 1000 (the job logged 39), 109 at 49 subunits and K_θ = 10⁴ (109), 154 at 375 (143 to 150 in
the smoke run). `lattice_solver_study.py`, table `lattice_solver_results.md` [M]:

| subunits | `gagKtheta` | dt (µs) | cond(A) | CG to 10⁻⁴, white force | smooth force |
|---|---|---|---|---|---|
| 49 | 1000 | 0.06 | 98 | 43 | 33 |
| 3761 | 1000 | 0.06 | 145 | 56 | 46 |
| 3761 | 1000 | 0.24 | 579 | 113 | 101 |
| 3761 | 1000 | 0.96 | 2312 | 223 | 217 |
| 49 | 10⁴ | 0.06 | 966 | 109 | 85 |
| 3761 | 10⁴ | 0.06 | 1444 | 177 | 154 |
| 3761 | 10⁴ | 0.24 | 5774 | 358 | 338 |
| 3761 | 10⁴ | 0.96 | 23 094 | 707 | 726 |

- The count is `≈ 4.7 sqrt(cond)` and cond `= 1 + μ k_max dt`, as section 9 of
  `protein_assembly.md` said; it saturates with size by a few hundred subunits.
- **At `gagKtheta` = 10⁴ the complete lattice needs 155 to 177 iterations at 0.06 µs and more than
  200 at any larger step.** The solver stops at 200 (`maxCg` in `relax_implicit`) and takes what
  it has. A truncated conjugate-gradient iterate is still a descent step, so nothing blows up, but
  the step is no longer the implicit Euler step.
- **The spectrum has no gap to exploit.** Relaxation rates of the lattice alone (`S H S`), 1500
  subunits at K = 1000: six zero modes, then 0.0005, 0.0005, 0.002, 0.003, 0.005, 0.007 per µs and
  a continuum up to 2400 per µs; 1664 of 9000 modes are slower than 1/0.06 µs and 229 slower than
  1/0.96 µs. At K_θ = 10⁴: 716 and 99. The softest internal modes of a 1500-subunit patch take
  2 ms to relax.

### 3.3 Preconditioners

The full lattice at rest (`lattice_solver_study.py` part C), iterations for a white / a smooth
force [M]:

| `gagKtheta` | dt (µs) | none | block Jacobi 6 × 6 | incomplete LU, drop 10⁻² | incomplete LU, drop 10⁻³ | exact factor |
|---|---|---|---|---|---|---|
| 1000 | 0.06 | 56 / 46 | 44 / 47 | 7 / 18 | 3 / 3 | 1 |
| 1000 | 0.96 | 223 / 217 | 161 / 177 | fails | 5 / 12 | 1 |
| 10⁴ | 0.06 | 179 / 155 | 132 / 142 | fails | 5 / 7 | 1 |
| 10⁴ | 0.96 | 710 / 725 | 481 / 545 | fails | fails | 1 |

Block Jacobi does nothing, as `protein_assembly.md` found. An incomplete factorisation works
where the system is mild and breaks down (no convergence in 2000 iterations) where it is not,
which is where it is needed.

A deformed lattice from a run (`stale_preconditioner_test.py`): the last frame of a ladder run,
750 subunits, each subunit turned about 98 degrees from the lattice file's frame by the set-up
rotation and the growth, lattice energy 761 pN nm (K = 1000) and 530 pN nm (K_θ = 10⁴), rebuilt
from the frame and relaxed, with a thermal-size jiggle between steps. The system of one step
there, preconditioned by a factorisation of an *earlier* state [M]:

| `gagKtheta` | dt (µs) | none | factor of the lattice as built, turned into each subunit's current frame | factor of the state 1 step earlier | 3 steps earlier |
|---|---|---|---|---|---|
| 1000 | 0.06 | 54 / 40 | 5 / 6 | 4 / 3 | 4 / 3 |
| 1000 | 0.24 | 106 / 86 | 7 / 8 | 4 / 3 | 4 / 4 |
| 1000 | 0.96 | 210 / 180 | 10 / 12 | 4 / 4 | 5 / 5 |
| 10⁴ | 0.06 | 170 / 132 | 9 / 10 | 5 / 4 | 5 / 4 |
| 10⁴ | 0.24 | 330 / 281 | 13 / 15 | 5 / 5 | 6 / 5 |
| 10⁴ | 0.96 | 629 / 589 | 21 / 25 | 6 / 6 | 7 / 6 |

- **A factorisation a few steps old brings the count to 4 to 7 at every stiffness and step.**
- **Even the factorisation of the undeformed lattice works**, 5 to 25 iterations, provided each
  subunit's force and torque are turned into the frame the factor was built in (`Q A0^-1 Q^T`,
  `Q` the subunits' rotations). Without that turn it is worse than nothing (63 to 1949). This is
  the fallback that never needs refreshing except when a subunit is added.
- Not tested: how the count grows when the factor is hundreds of steps old on a production
  trajectory. The two rows above bracket it: 4 to 7 when fresh, 5 to 25 when the factor has never
  seen the deformation at all.

Cost, the full lattice, scipy on one loaded core [M]: `A` has 22 566 unknowns and 508 212
non-zeros. A product `A v` takes 0.63 ms; SuperLU with minimum-degree ordering factorises in
164 ms to 4.0 times the non-zeros of `A` and solves in 3.4 ms. A Cholesky factor would be half of
that. Reverse Cuthill-McKee as a banded solve (half bandwidth 497) takes 1.8 s to factorise and
15 ms to solve, so a hand-written envelope solver is not good enough and a fill-reducing ordering
is needed. For scale, one lattice force evaluation of the C++ kernel is 0.69 ms for 5178 bonds on
an M5 core (35 µs per 262 bonds, [M-doc] `protein_assembly.md` section 9): a solve is worth four
to five force evaluations, a factorisation about 240.

So a preconditioned step costs about 1 + 5 force evaluations and 5 solves, some 26 force
evaluations' worth, at any stiffness and any step, plus a factorisation every few hundred steps
(under one evaluation's worth a step). Today's step costs 47 to 57 at K = 1000 and 0.06 µs, 110
to 180 at K_θ = 10⁴, 90 to 115 and more than 200 at 0.24 µs [D].

### 3.4 The bond under the present split, and three alternatives

`bond_split_toy.py`, table `bond_split_toy_results.md`: one membrane height `u` (mobility D/kT,
thermal noise), the `n` subunits bonded under it as one coordinate `v` (no noise), the lattice's
stiffness against moving them `K_L`, and the membrane's own restoring force. Everything is linear,
so stationary variances come from a Lyapunov equation and stability from a spectral radius; no
sampling. Bond-length variance against the exact one, full coverage (`n` = 24.5), stiff lattice
[D]:

| dt (µs) | Γ_b dt | present | present with Leimkuhler-Matthews noise | bond in the wall substeps (0.04 µs) | bond and lattice in one trapezoidal solve |
|---|---|---|---|---|---|
| 0.06 | 0.13 | 1.05 | 1.00 | 1.03 | 1.00 |
| 0.12 | 0.25 | 1.12 | 1.00 | 1.03 | 1.00 |
| 0.24 | 0.50 | 1.26 | 1.00 | 1.03 | 1.01 |
| 0.48 | 1.01 | 1.70 | 1.00 | 1.03 | 1.01 |
| 0.96 | 2.02 | 5.7 | 1.00 | 1.03 | 1.02 |
| 1.92 | 4.04 | unstable | unstable | 1.03 | 1.05 |

- The present split is explicit Euler on the bond: `d' = (1 − Γ_b dt) d` for the relative
  coordinate, because step 6 of section 1 uses the force of step 1. The model puts the limit at
  0.95 µs and the ladder fails at 0.96.
- With a soft lattice mode under the bond (`K_L` small) the substep variant under-samples the
  bond variance at large steps (0.94 at 0.24 µs, 0.83 at 0.48), because the lattice still takes
  one damped implicit step. It stays stable.
- Leimkuhler-Matthews noise repairs the variance up to the stability limit in this model, but
  only because the model has no substeps; see 4.2.

## 4. The candidates

Gain is in cost per simulated microsecond at lFace 20 unless said otherwise. "Ensemble" is what
the method does to the sampled dynamics and distribution.

| # | candidate | limit it removes | expected gain | ensemble / dynamics | effort, risk | verdict |
|---|---|---|---|---|---|---|
| 1 | Sparse-factor preconditioner for the lattice solve, refreshed lazily | cost ∝ sqrt(K dt) of the solve; the hidden 200-iteration ceiling | lattice part × 2 now (K 1000, 0.06 µs), × 4 to 7 at K_θ 10⁴, × 4 to 10 at 0.24 µs; makes the lattice cost per µs ∝ 1/dt [M, D] | none: the same linear system to the same tolerance | medium (sparse Cholesky dependency), low risk | **first** |
| 2 | Take the Mesh lattice energy and the `Matrix` churn off the per-step path | 25 to 35 % of the step outside the solve | × 1.3 to 1.5 on a lattice-dominated step, one thread [M] | none | small, low | **with 1** |
| 3 | Thread the lattice force evaluation above about 1000 bonds | serial solve | up to × 2 to 3 on what is left of the solve at 4 threads [D] | none (summation order: not bit-identical) | small, low | after 1 |
| 4 | Raise dt to 0.12 µs, intervals fixed in time, cap scaled | nothing: uses slack the present scheme has | × 1.9 measured on the ladder; × 2 with 1 [M] | E_bend, E_bond unchanged (0.1 % without noise, within the noise at T = 1); lattice energy +3 % under fast growth; bond-length variance +13 % [M, D] | none (parameters), low | **second** |
| 5 | Bond force re-evaluated in the wall substeps, and the bond's stiffness in the lattice operator | Γ_b dt < 2 and the Γ_b dt / 2 bias | opens 0.24 to 0.48 µs: a further × 2 to 4 | Lie splitting; bond variance within 3 % (stiff lattice), −6 % at 0.24 µs for soft lattice modes [D] | small to medium, medium (touches the flip carry and the periodic fold) | third |
| 6 | One coupled implicit (trapezoidal) solve of bond + lattice + membrane | the same, to 1 to 2 µs | × 2 over 5 at best: bending accuracy (2.6 µs) and the box (2 µs) are next | exact static variance for the linear modes; noise goes through the same solve [D, C] | large, medium to high | not now |
| 7 | Implicit / IMEX / linearly implicit bending and walls | bending stability and accuracy | none at lFace 20; up to × 3 to 10 at lFace 5 to 10 if a constant approximate operator is factorised | backward Euler samples stiff modes cold by 1/(1 + Γdt/2); the trapezoidal form is exact for linear modes [D, C] | large, high | only for a finer mesh |
| 8 | Exponential integrator (exact linear modes) | the same as 7 | as 7, at a higher cost per step (matrix functions by Krylov iteration, each a full force evaluation) | exact for the linearised modes [C] | large, high | no |
| 9 | Filtered mobility (a constant smoothing operator in the mobility and its square root in the noise) | bending and wall stiffness at the zone edge | as 7, without a Hessian | Boltzmann distribution kept exactly as dt → 0; modes shorter than the filter length slowed [D, C] | medium, medium | the better route to 7's gain |
| 10 | Leimkuhler-Matthews noise | first-order bias of the stationary distribution | none in cost; accuracy only | second-order invariant measure, exact variance for a harmonic mode [C, D] | trivial alone; conflicts with split substeps [D] | no, see 4.2 |
| 11 | More multiple time stepping (bending every m-th step) | cost of the patch kernels per step | only the fluid tile: up to × 2 on its membrane part | the slow force held longer: the same Euler error at the outer step | medium, medium | after 5, fluid only |
| 12 | Rigid-body + internal split, deflation, constraints, reduced modes | conditioning of the lattice solve | none: 6 rigid modes of 22 566, no spectral gap [M] | constraints would make the lattice rigid, which is `proteinAssemblyMode = rigid` | medium, medium | no |
| 13 | Quasi-static lattice between additions | the lattice's own time scales | negative: a minimisation costs more than a step | removes lattice relaxation times of up to milliseconds [M] | medium, high | no |
| 14 | Adaptive time step with rejection | running close to the stability limit safely | × 1.5 to 2 by allowing 0.24 µs with a fallback; no gain in the mean | conditioning on accepted noise biases the ensemble unless a Brownian bridge refines the same noise | medium, medium | later, as insurance |
| 15 | Block Jacobi, incomplete Cholesky, algebraic multigrid | as 1 | block Jacobi none, incomplete factor unreliable [M]; multigrid untested and unnecessary at 22 566 unknowns | none | medium | no |
| 16 | `proteinAssemblyPropagateInterval` > 1 | lattice steps per membrane step | made moot by 1 | diverged at 4 [M-doc] | | no |
| 17 | Re-binding: warm-started search, interval in time | global closest-point search | 1 to 2 % now, 5 to 10 % after 1 [D] | none if the walk reaches the same point | small, low | housekeeping |
| 18 | Flip sweep: independent patches priced in parallel | serial sweep, paid per µs | fluid tile only: up to × 3 on a part that is 13 to 30 % of the membrane cost now and half of it at 0.24 µs [D] | none if the accepted set is applied in the drawn order on non-overlapping patches [C] | medium, medium (bit-identity of the sweep) | after 5, fluid only |
| 19 | Restart for the assembly in the dynamics driver | the 36 h wall | finishes any run | none | medium, low | independent of the above, do it |
| 20 | Hybrid Monte Carlo / pure Monte Carlo (TriMem, FreeDTS style) | time step altogether | large for equilibrium sampling | no physical time: the growth pathway is the point of these runs [C] | large | no |

### 4.1 The lattice solve (1, 2, 3, 12, 15)

**What to build.** Keep `relax_implicit` as it is, including the matrix-free product, the
negative-curvature exit and the cap, and give its conjugate gradients a preconditioner
`P^-1 = Q L^-T L^-1 Q^T`:

- `L L^T` is a sparse Cholesky factor of `I + dt S H_0 S` over the active subunits, where `H_0` is
  assembled from 12 × 12 bond blocks. The blocks need no new derivation: difference the existing
  closed-form kernel in the 12 coordinates of a bond (24 kernel calls a bond, about a dozen
  force evaluations' worth for the whole lattice).
- `Q` turns each subunit's 3-vectors from the frame the factor was built in to its current
  frame, so that a factor stays good while the lattice turns and bends (section 3.3).
- Refresh the factor when a subunit is added (the matrix changes size) and whenever the iteration
  count exceeds a threshold, say 10. In production an addition comes every 1233 steps, so the
  amortised cost is negligible.
- Symmetrise the assembled blocks and, if the factorisation meets a non-positive pivot on a
  strained state, fall back to the reference blocks (positive semi-definite by construction: at
  the rest geometry every term is a square).

The system is the linearly implicit Euler step of a stiff elastic network solved by preconditioned
conjugate gradients, which is how cloth and mass-spring solvers have done it since Baraff and
Witkin [C1]; reusing one factorisation across steps is the idea behind the constant system matrix
of Liu et al. and of projective dynamics [C2, C3], and using a stale Jacobian inside a linearly
implicit step is a W-method [C4†].

**A sparse Cholesky is needed.** GSL, the code's only numerical dependency, has no sparse direct
solver. Eigen's `SimplicialLLT` (header-only) or CHOLMOD [C5†] would do; a banded solver written
by hand would not (section 3.3).

**Gain.** Iterations 46 to 180 → 4 to 7, each now also paying one solve of four to five force
evaluations: the lattice solve is about twice cheaper at the present operating point, four to
seven times at K_θ = 10⁴, and its cost no longer grows with the step or the stiffness [M, D]. A
bolder variant applies the preconditioner once and takes one or two iterations (tolerance 10⁻²
instead of 10⁻⁴): about 8 to 12 force evaluations' worth a step. I would not start there.

**Ensemble.** None: the same equations to the same tolerance. The trajectory differs from the
present one at the level of the solver tolerance, as it does between thread counts.

**Validation.** (i) A unit test that the preconditioned and the present solve agree to a tightened
tolerance (10⁻¹⁰) on a strained 109-mer; (ii) `ProteinAssembly.TheImplicitStepAgreesWithAConvergedExplicitOne`
and `TheImplicitStepHoldsAStiffLatticeAtAnyMobility` unchanged; (iii) the ladder's T → 0 runs
reproduced to the solver tolerance with the logged iteration count at 4 to 7; (iv) timing of
`t_Kth1e4_dt0.06` before and after.

**With it (2).** `calculate_gag_scaffolding_internal_energy` runs in `finalize_energy_and_force`
and again in `refresh_scaffolding_bond_forces`. The refresh needs only the bond forces, and the
energy column needs the lattice energy only on rows that are written; the kernel returns the same
energy in one pass (`lattice_forces_at`). Together with the `std::vector<Matrix>` assignments this
is a third of a one-thread step at 550 subunits [M]. Also raise `maxCg` or make it a parameter and
log when it is hit.

**Threading (3).** The earlier test that found a parallel region slower was at 262 bonds
(`protein_assembly.md` section 9). At 5178 bonds one evaluation is 0.7 ms and a region's overhead
is tens of microseconds; the accumulation needs per-thread buffers or a colouring of the bonds.
After 1 the evaluations are a fifth of the solve, so this comes last.

**Why not a rigid-body split, deflation or constraints (12).** The suggestion at the end of
`protein_assembly.md` section 9 was to treat the six rigid modes explicitly and solve the rest
implicitly. On this lattice the rigid modes are six of 22 566 and the internal spectrum starts at
0.0005 per µs: a three-coordinated shell with holes bends almost for free. Removing the rigid
modes moves the smallest eigenvalue of `A` from 1 to 1.00003, so the condition number is the same
to four digits [D]. Constraining the stiff coordinates (σ, θ and ω of every bond: 5.5 constraints
per subunit against 6 degrees of freedom) leaves a near-rigid body, which is the existing `rigid`
mode and removes the flexibility these runs are about (in the ladder the lattice built on a 65 nm
sphere sits at a fitted radius of 85 to 88 nm at K = 1000 and 75 nm at K_θ = 10⁴ [M]).

### 4.2 The time step at lFace 20 (4, 5, 6, 10, 14)

**Raising the step with the scheme as it is (4).** Section 3.1: 0.12 µs changes nothing measured
in the membrane or the bond and raises the lattice energy of the fast-grown patch by 3 %; 0.24 µs
costs 11 % in the bond energy and 7 to 9 % in the lattice energy with the cap scaled. Three things
have to change with the step, all in the parameter file: `meshForceSubsteps` = ceil(dt / 0.04),
`proteinAssemblyRebindInterval` and `proteinAssemblyAddInterval` held in microseconds, and
`proteinAssemblyImplicitMaxStep` scaled with dt up to about 0.4 nm. The ladder is one seed, a
fast-grown 750-subunit patch on the clamped sheet, and 1.44 ms; the production run is slower and
longer, and the divergence statistics of `resolution_limits.md` (rate ∝ dt¹⁰) say that a step
that survives 1.4 ms is not thereby safe for 280 ms. A 20 to 40 ms pilot at 0.12 µs next to the
running 0.06 µs job is the validation.

**The bond in the substeps (5).** `mesh_force_substeps()` already re-evaluates the walls and
moves the surface `n − 1` times a step. Re-evaluating the bond at the held foot points in the same
loop costs one weighted sum per subunit (up to 18 weights) and turns the membrane's side of the
bond into a substepped Euler-Maruyama term, like the walls. The lattice step then takes the bond
force at the new membrane position and carries the bond's own stiffness (`k` times the projector
on the bond direction, on each centre's diagonal block) in its operator. The model of section 3.4
is then stable at any step with the bond variance within 3 % under a stiff lattice. The price is
a Lie splitting in place of the present simultaneous update: momentum between membrane and lattice
is still exchanged pairwise (the reaction of each substep's force can be accumulated for the
lattice), but the lattice sees the time-average of the bond force, and soft lattice modes are
damped by the one implicit step (−6 % in bond variance at 0.24 µs, −17 % at 0.48). Validation:
the T → 0 ladder against 0.06 µs, the bond-length histogram at T = 1 against the 0.03 µs run, and
the unit test that force and reaction balance over a step.

**One coupled solve (6).** Treating the bond implicitly on both sides needs the membrane's
unknowns in the linear system. In control-point coordinates the operator is
`M^T M + θ dt (D/kT) K_CC`, sparse and symmetric, coupled to the lattice block through the 18
weights of every bond; the trapezoidal form (θ = 1/2, with the noise passed through the same
solve) gives the exact stationary variance of every linear mode at any step [D], which is the
reason the fluctuating-hydrodynamics literature prefers implicit midpoint and trapezoidal
correctors to backward Euler [C6]. Backward Euler would under-sample each mode by
`1/(1 + Γ dt / 2)` [D]. It is the clean solution and the largest change: the step, the mask
solves, the mean-height pin, the periodic images and the substeps all meet in it. After 5 the
next limits are the box (2 µs) and bending accuracy (2.6 µs), so it would buy a factor of two to
four over 5 at most.

**Leimkuhler-Matthews noise (10).** Replacing `sqrt(2 D dt) R_n` by
`sqrt(2 D dt) (R_n + R_n+1) / 2` costs nothing and makes the stationary variance of a harmonic
mode exact up to the stability limit [C7; verified for the toy, D]. But it has to be applied at
the resolution at which the force is evaluated. With split substeps, a chain over the substeps
corrects the walls and leaves the once-per-step forces almost as they were (variance 1.25 against
1.33 at Γ dt = 0.5, n = 4), and a chain over full steps delivered inside the substeps halves the
noise the walls see within a step [D]. At lFace 20 a run needs wall substeps for any step above
0.04 to 0.08 µs, which is where the correction would be wanted. With candidate 5 the bond is substepped and needs no
correction. So: not for these runs. It remains the cheapest way to triple the accurate step of a
run *without* substeps.

**Adaptive stepping (14).** Divergences come at random times through the walls. A step that is
re-taken at half size when the wall energy jumps would let a run sit at 0.24 µs without the
dt¹⁰ risk. The noise is counter-based, so the two half steps can be drawn as a Brownian bridge of
the rejected draw, which keeps the path consistent; without that, rejecting large kicks is the
unrescaled truncation that `resolution_limits.md` 2.5 measured as a colder membrane. It protects
a long run; it does not make the mean step larger.

### 4.3 The membrane's own stiffness (7, 8, 9, 11), for a finer mesh

Not needed at lFace 20. At lFace 10 the bending bounds are 0.48 µs (stable) and 0.16 µs
(accurate), at lFace 5 0.03 and 0.01 µs, and there a better bending integrator is "what would
move it further" (`resolution_limits.md` 2.6.5).

- **A true implicit step (7)** needs `H v` of the membrane energy. There is no assembled Hessian
  of the Loop-patch kernels, so each Krylov iteration would be a directional difference of the
  full force evaluation: 3 ms on the clamped sheet, 20 ms on the fluid tile. It pays only if the
  step grows by more than the iteration count. The practical form is a *constant* approximate
  operator: the bilaplacian of the flat reference mesh, `K_lin = κ L^T A^-1 L`, factorised once
  (and again after flips), in
  `S' = S + (I + (dt/2)(D/kT) K_lin)^-1 [(D dt/kT) F(S) + sqrt(2 D dt) ξ]`.
  For a linear mode the stationary variance is then exact times `1/(1 + (Γ_lin − Γ) dt / 2)`: the
  error is set by the mismatch between the approximate and the true stiffness, not by Γ dt [D].
  This is the semi-implicit step of implicit fairing and of the parametric finite-element schemes
  for Willmore and Helfrich flow [C8, C9], with the noise treated as in [C6].
- **Filtered mobility (9)** reaches the same end without any Hessian. Brownian dynamics with a
  constant symmetric positive mobility matrix `μ G²` and noise `sqrt(2 kT μ dt) G ξ` samples the
  same Boltzmann distribution for any `G` [C10†]; with `G = (I + ℓ² L)^-1` the relaxation rate of
  a bending mode becomes `Γ(q) / (1 + ℓ² q²)²`, which saturates at `D a κ / (kT ℓ⁴)` instead of
  growing as q⁴. Modes longer than ℓ keep their dynamics; shorter ones are slowed and keep their
  statistics. One sparse solve for the noise and two for the force per step. The step of this code
  is already of this kind: stepping `S = M C` instead of `C` is a mobility `M^-1 M^-T` in control
  points. Since the scalar mobility is itself a model (free-draining, matched to the Oseen rate
  at one q, `docs/fluctuation_spectrum.md`), slowing sub-resolution modes costs no physics that
  the model had. Flips change `L`, which is harmless: at fixed connectivity the step samples the
  Boltzmann distribution for any constant mobility, and the flip move is Metropolis on the energy. The same filter tames the walls at the zone corner. This is the route I would take for
  lFace 5 to 10; it is untested.
- **Exponential integrators (8)** make the linear part exact in both statics and dynamics, and on
  a flat periodic membrane in Fourier space they are the method of Lin and Brown [C11]. On an
  unstructured, flipping, budding mesh the matrix functions have to be applied by Krylov
  iteration on the linearised operator, at the cost described under 7, and the linearisation
  point moves. More cost than 9 for a gain (exact decay rates of modes the mesh does not resolve)
  that is not needed.
- **Bending every m-th step (11).** The patch kernels are 3 % of the clamped step and most of the
  fluid one. Holding the bending force over m steps while walls and bond are stepped is the
  present substep scheme with the outer step enlarged, so it is candidate 5 by another name: once
  the bond is in the substeps, "bending every m-th step" *is* a larger dt.

### 4.4 What is paid per microsecond, not per step (17, 18, 19)

- **Flips (18).** At 0.05 attempts per edge per µs the sweep is 13 % of the fluid step on an M5
  [M-doc]. Doubling the step doubles the attempts per step, so the sweep's cost per microsecond is
  untouched by everything above and becomes about half of the membrane cost at 0.24 µs [D]. The
  trial energies of flips whose patches do not overlap are independent and can be priced in
  parallel and applied in the drawn order, as parallel triangulated-membrane codes do [C12]. Worth
  doing after the step has been raised, and only for the fluid runs.
- **Re-binding (17).** A global search costs about 25 to 35 µs per subunit on a Mac core [M, from
  the profile's 3 % for one addition every 32 steps at 550 subunits]: about 0.1 s for the full
  lattice, every 100 steps and at every addition, in an OpenMP region. Starting the walk from the previous foot point removes most of it
  (`protein_assembly.md` 10.5 notes this). Define the interval in microseconds.
- **Restart (19).** `job.sh` stops at 35.5 h and the frames written by then are the result. The
  state to save is small (control points, connectivity, box, foot points, subunit poses and
  activity, the counters that key the noise and the flips). With it a 57 h run is two jobs.

## 5. Ranking and recommendation

| rank | what | why here |
|---|---|---|
| 1 | Factorised preconditioner for the lattice solve (4.1), with the lattice energy off the per-step path and the iteration ceiling lifted | the solve is the largest share of every production step and the only part whose cost grows with stiffness and step; no change to the physics; measured 4 to 7 iterations |
| 2 | dt 0.12 µs now, with intervals in time and the cap scaled (4.2) | free, measured clean; halves every per-step cost; a pilot against the running 0.06 µs job validates it |
| 3 | Restart for assembly runs (4.4) | removes the 36 h wall whatever the speed |
| 4 | Bond force in the wall substeps (4.2), then dt 0.24 µs | small change to an existing loop; removes the limit that the ladder and the model both identify |
| 5 | Parallel flip trials; threaded lattice force; warm-started re-binding | what is left once 1 to 4 are in; fluid runs first |
| later | Filtered mobility (4.3) | only when a run needs lFace 10 or finer |

**Implement first: 1, and 2 as soon as it is validated.** Projected wall-clock of growing the
complete lattice on a Xeon node with 4 threads (`cost_projection.py`; a model built on the
production jobs' measured step costs, the profile shares and the iteration counts above, good to
about ±30 %) [D]:

| run | dt (µs) | present solver | with 1 |
|---|---|---|---|
| clamped sheet, `gagK*` = 1000 | 0.06 | 57 h | 26 h |
| | 0.12 | 37 h | 14 h |
| | 0.24 | 23 h | 8 h |
| periodic fluid tile, `gagKtheta` = 10⁴ | 0.06 | about 150 h (180 h by the README's projection) | 51 h |
| | 0.12 | 97 to 100 h | 28 to 30 h |
| | 0.24 | 54 to 58 h (solver at its 200-iteration ceiling) | 17 to 20 h |

So the clamped run fits one 36 h job with the preconditioner alone (26 h), is at the limit with
0.12 µs alone (37 h), and takes 14 h with both. The fluid run needs both (28 to 30 h), and 0.24 µs
to be comfortable.

## 6. Limits of this study

- The ladder is one seed per step on a fast-grown patch of 750 subunits for 1.44 ms. It locates
  where the scheme breaks; it does not certify a step for a 280 ms run.
- The preconditioner was tested in numpy on the lattice energy alone, on states rebuilt from run
  frames (the frame stores each subunit's normal, not its spin, so the rotations are a fit,
  relaxed afterwards). The staleness tested is one to three steps and "never updated"; hundreds of
  steps on a real trajectory is not.
- Costs of the factorisation are scipy's SuperLU on a loaded laptop core; the comparison with the
  C++ force evaluation mixes two programs. The factor of 26 force evaluations per preconditioned
  step could be 15 or 35.
- The projection assumes the profile shares of a one-thread Mac run carry over to four Xeon
  threads through the OpenMP split described in `cost_projection.py`.
- Nothing here addresses the two physical failures of the earlier jobs (the unsigned bond, the
  held foot points); they are handled elsewhere. A scheme that survives a larger step on a healthy
  trajectory says nothing about a trajectory that is failing for those reasons.
- Candidates 5, 6, 7, 9, 14 and 18 are judged from the equations and a two-coordinate model, not
  from a prototype in the code.

## 7. Sources

- [C1] D. Baraff, A. Witkin, "Large steps in cloth simulation", SIGGRAPH 1998: linearly implicit
  Euler for a stiff network, solved by a modified preconditioned conjugate gradient.
- [C2] T. Liu, A. Bargteil, J. O'Brien, L. Kavan, "Fast simulation of mass-spring systems", ACM
  Trans. Graph. 32 (2013) 214 †.
- [C3] S. Bouaziz, S. Martin, T. Liu, L. Kavan, M. Pauly, "Projective dynamics: fusing constraint
  projections for fast simulation", ACM Trans. Graph. 33 (2014) 154: a constant, pre-factorised
  system matrix (the pre-factorisation is from memory †).
- [C4] T. Steihaug, A. Wolfbrandt, Math. Comp. 33 (1979) 521: linearly implicit methods with an
  inexact Jacobian (W-methods) †.
- [C5] Y. Chen, T. Davis, W. Hager, S. Rajamanickam, "Algorithm 887: CHOLMOD", ACM Trans. Math.
  Softw. 35 (2008) 22 †; Eigen's `SimplicialLLT` †.
- [C6] S. Delong, B. Griffith, E. Vanden-Eijnden, A. Donev, "Temporal integrators for fluctuating
  hydrodynamics", Phys. Rev. E 87 (2013) 033302; S. Delong, Y. Sun, B. Griffith,
  E. Vanden-Eijnden, A. Donev, "Multiscale temporal integrators for fluctuating hydrodynamics",
  arXiv:1410.0240 (Phys. Rev. E 90 (2014) 063312 †): implicit-explicit predictor-correctors that keep
  fluctuation-dissipation balance; explicit midpoint and implicit trapezoidal recommended. The
  exact-variance statement for the trapezoidal step is derived in section 4.2, not quoted.
- [C7] B. Leimkuhler, C. Matthews, "Rational construction of stochastic numerical methods for
  molecular sampling", Appl. Math. Res. eXpress 2013 (2013) 34, arXiv:1203.5428; B. Leimkuhler,
  C. Matthews, M. Tretyakov, Proc. R. Soc. A 470 (2014) 20140120: one force evaluation per step,
  error of long-time averages second order in dt.
- [C8] M. Desbrun, M. Meyer, P. Schröder, A. Barr, "Implicit fairing of irregular meshes using
  diffusion and curvature flow", SIGGRAPH 1999, 317: backward Euler on a mesh Laplacian for large
  stable steps.
- [C9] G. Dziuk, "Computational parametric Willmore flow", Numer. Math. 111 (2008) 55; J. Barrett,
  H. Garcke, R. Nürnberg, parametric finite elements for Willmore and Helfrich flow (2008 to
  2016); H. Garcke, R. Nürnberg, Q. Zhao, arXiv:2507.00193 (2025): an unconditionally
  energy-stable linear scheme for Willmore flow of surfaces (preprint).
- [C10] D. Ermak, J. McCammon, "Brownian dynamics with hydrodynamic interactions", J. Chem. Phys.
  69 (1978) 1352 †; G. Batrouni et al., "Langevin simulations of lattice field theories", Phys.
  Rev. D 32 (1985) 2736 (Fourier acceleration) †.
- [C11] L. Lin, F. Brown, "Brownian dynamics in Fourier space: membrane simulations over long
  length and time scales", Phys. Rev. Lett. 93 (2004) 256001.
- [C12] M. Siggel, S. Kehl, K. Reuter, J. Köfinger, G. Hummer, "TriMem: a parallelized hybrid
  Monte Carlo software for efficient simulations of lipid membranes", J. Chem. Phys. 157 (2022)
  174801. That its flips are parallelised over non-overlapping patches is from memory †.
- Also consulted: G. Lord, A. Tambue, stochastic exponential integrators for semilinear SPDEs
  (arXiv:1005.5315, 1103.1986); smoothed-aggregation multigrid with rigid-body modes as the
  near-null space (for example arXiv:2202.09056), which is why multigrid is the standard answer
  for elasticity at sizes far beyond this lattice.

## 8. Files

| file | what |
|---|---|
| `analysis/integrator_study/make_ladder.py` | the time-step ladder's `input.params` (sets `ladder`, `cap`, `fluid`), built on `analysis/nerdss_lattice/make_run.py` |
| `analysis/integrator_study/reduce_ladder.py` | its table; `ladder_table.md`, `fluid_table.md` |
| `analysis/integrator_study/lattice_system.py` | the lattice energy, bond Hessians and `I + dt S H S` in numpy/scipy |
| `analysis/integrator_study/lattice_solver_study.py` | iterations, spectrum, preconditioners, factorisation cost; `lattice_solver_results.md` |
| `analysis/integrator_study/stale_preconditioner_test.py` | a factor of an earlier state on a lattice rebuilt from a run frame; `stale_preconditioner_K1000.md`, `_Kth1e4.md` |
| `analysis/integrator_study/bond_split_toy.py` | the two-coordinate model of the bond; `bond_split_toy_results.md` |
| `analysis/integrator_study/cost_projection.py` | the wall-clock model of sections 5 and 9.3 |
| `analysis/integrator_study/precond_compare.py` | section 9: the same inputs with and without the preconditioner; `precond_compare.md`, `precond_aging.md` |
| `analysis/integrator_study/timing_make_runs.py`, `timing_cap_lattice.py`, `timing_flat_lattice.py` | section 9.6: the timing inputs (the two production cases, old and new solve, on caps of the NERDSS lattice and on flat lattices of N subunits) |
| `analysis/integrator_study/timing_job.sh`, `timing_reduce.py`, `timing_cluster.sh` | section 9.6: one case (new then old on the same cores, a time stamp about every 2 s), the tables (`timing_local.md`, `timing_local_repeat.md`, `timing_rockfish.md`, `timing_rockfish_repeat.md`), and the Rockfish side (build, push, submit, pull) |
| `analysis/integrator_study/preconditioner_design_check.py` | the factor's design (clipped bond blocks, staleness) in numpy before it was written in C++; `preconditioner_design_K1000.md`, `_Kth1e4.md` |
| `~/slimed_runs/integrator_study/precond`, `precond_aging`, `precond_fluid` | the runs of section 9 (binary `bin/slimed_precond2`, a copy of `build-precond/bin/membrane_dynamics`) |
| `~/slimed_runs/integrator_study/ladder`, `fluid` | the runs (run with `~/slimed_runs/gag_nerdss/run_local.sh`, `SLIMED_BIN` set to the renamed binary) |
| `~/slimed_runs/integrator_study/profile/t_K1000_dt0.06_sample.txt` | the `sample` profile of section 2.2 |

## 9. Implemented: the preconditioner of the lattice solve (2026-12-04)

`proteinAssemblyImplicitPreconditioner = factor` (the default; `none` is the solve of before,
arithmetic unchanged), `proteinAssemblyImplicitRefreshIterations` (60) and
`proteinAssemblyImplicitMaxIterations` (200, counted and reported when reached). The description,
the tests and the full tables are in `docs/protein_assembly.md` section 13; this section records
what turned out differently from section 4.1 and what it does to the numbers of section 5.

### 9.1 What differs from the plan

- **No new dependency.** The factorisation is a block sparse Cholesky written in the tree
  (`include/dynamics/Block_cholesky.hpp`, 6 × 6 blocks, minimum-degree order), not Eigen or
  CHOLMOD.
- **No turning of the factor into the current frames, and no fallback to reference blocks.** The
  bond blocks are those of the current state with their negative eigenvalues removed, which makes
  the factor positive definite by construction; and a factor ages slowly enough that rebuilding
  is cheaper than turning it: on a thermal 796-mer at `gagK*` = 10⁴ a factor 16 000 steps old
  still solves in 11 iterations against 3 for a new one [M]. It is rebuilt when a subunit is
  added and once it has cost 60 iterations more than a new one would have.
- **The operator was not symmetric, and section 4.1's "Ensemble: none" is not exact.** The
  directional difference of the force that serves as `H v` carries a term `(1/2) T × v` per
  subunit (`T` the torque on it), because the torque is a derivative for a rotation composed
  onto the current frame and the unknown is a rotation vector from the start frame. On strained
  lattices plain conjugate gradients converge on it anyway, slowly; the preconditioned iteration
  stalled at a relative residual of 3 × 10⁻⁵ [M]. The preconditioned solve therefore removes the
  term. One Newton iteration of it differs from one of the plain solve at the order of the
  linearisation's own error, and Newton iterated to convergence gives the same step to 10⁻⁷ [M,
  unit test]. In the runs: bending and bond energies within 0.1 %, lattice energy within 0.4 %
  at 0.06 µs; lattice energy +1.5 to +2.4 % at 0.24 µs, where the step's own error is +20 % [M].
  Iterating Newton does not close the gap at 0.24 µs (277.7 against 284.7 pN nm) [M]; it sits,
  probably, in the 6 % of steps cut at the cap and the 1 % ended on negative curvature, where
  the two iterations stop at different points of the same model [not tested separately].
- **A guard that was tried and removed.** A first version stopped a solve where the curvature
  along a search direction fell under a tenth of the factor's. That under-relaxed the stiff
  lattice under thermal forcing (lattice energy 1345 against 352 pN nm at 0.06 µs) [M]; the
  blow-up it was written against came from the antisymmetric term. Negative curvature ends the
  solve as it always did.
- **The solve is cheaper than estimated.** Section 4.1 took one application of the factor as
  four to five force evaluations (scipy's SuperLU against the C++ kernel). In the code it is
  0.45 of one; a preconditioned iteration costs about 1.7 force evaluations in all and a build about 63 [M,
  profile]. A step is 8 force evaluations' worth at `gagK*` = 1000 and 10.5 at `gagKtheta` = 10⁴,
  against the 26 assumed.

### 9.2 Measured

Ladder inputs of section 3.1 (751 subunits grown in 24 000 steps, one thread, four runs at a time
on the Mac), the same binary with `none` and with `factor`
(`analysis/integrator_study/precond_compare.py`, `precond_compare.md`) [M]:

| run | CG / step, none | CG / step, factor | wall, none (s) | wall, factor (s) | ratio |
|---|---|---|---|---|---|
| `t_K1000_dt0.06` | 44.1 | 3.3 | 275 | 178 | 1.5 |
| `z_K1000_dt0.06` | 36.1 | 3.4 | 270 | 202 | 1.3 |
| `t_Kth1e4_dt0.06` | 142.3 | 4.4 | 531 | 184 | 2.9 |
| `z_Kth1e4_dt0.06` | 114.4 | 4.2 | 499 | 203 | 2.5 |
| `t_Kth1e4_dt0.24` | 182.0 (at the ceiling in 87 % of steps); 281.6 with the ceiling at 2000 | 4.7 | 179; 231 | 79 | 2.3; 2.9 |
| `z_Kth1e4_dt0.24` | 185.2 (87 %); 255.8 | 4.6 | 162; 214 | 69 | 2.3; 3.1 |

The `none` runs reproduce the assembly logs of the earlier binary byte for byte. On the periodic
fluid tile of section 3.1 (`f_Kth1e4_dt0.06`, flips and elastic box on; `precond_fluid.md`) the
`none` run is again byte-identical to the earlier one, and the factor takes 4.4 iterations a
step against 142.8 and 977 s against 1296 s (1.3 times: at 750 subunits the flips and the
irregular-patch kernels are most of that step). There the two trajectories part at the first
flip that is decided differently, so the energies compare only within the run-to-run scatter of
section 3.1: bending 1715 against 1720, bond 259 against 265, lattice 208 against 199 pN nm,
flip acceptance 0.244 against 0.242 [M].

A profile of `t_Kth1e4_dt0.06` with the factor at 525 to 575 subunits, to set against section
2.2 [M]:

| part of the step | share |
|---|---|
| `relax_implicit` | 18 % (was 45 %), of which factor builds 3.7 % (one every 27 steps here) and block solves 2.6 % |
| `Mesh::calculate_scaffolding_energy_force`, twice a step (`finalize_energy_and_force` and `refresh_scaffolding_bond_forces`) | 56 %, of which `calculate_gag_scaffolding_internal_energy` 40 % and `std::vector<Matrix>` assignment 8 % |
| addition (every 32 steps here) | 5 % |

So the second half of recommendation 1, taking the Mesh's lattice energy off the per-step path,
was then the largest item of a step. It is done: section 9.5.

### 9.3 The projection of section 5, with the measured solve

`cost_projection.py` with 8 and 10.5 force evaluations a step in place of 26, Xeon node with 4
threads, a model good to about ±30 % as before [D from M]:

| run | dt (µs) | plain solver | preconditioner as implemented | and the lattice energy off the step |
|---|---|---|---|---|
| clamped sheet, `gagK*` = 1000 | 0.06 | 57 h | 27 h | 12 h |
| | 0.12 | 37 h | 14 h | 7 h |
| | 0.24 | 23 h | 8 h | 4 h |
| periodic fluid tile, `gagKtheta` = 10⁴ | 0.06 | about 150 h | 53 h | 39 h |
| | 0.12 | 97 to 100 h | 29 to 32 h | 22 to 24 h |
| | 0.24 | 54 to 58 h | 17 to 21 h | 14 to 17 h |

The middle column lands where section 5's "with 1" did, because the cheaper solve makes up for
the energy still being computed twice a step.

### 9.4 Not done

- No production run with the new binary yet. Section 9.6 times the step with four threads up
  to 3761 subunits, on the Mac and on the Xeon nodes, with lattices grown quickly and held. In
  a production job with the new binary the `solver_iterations_mean` column should read 3 to 5
  and the last lines report the builds and the stops.
- The solve is not threaded, and recommendations 2 to 4 of section 5 are untouched.

### 9.5 The lattice energy off the per-step path

`docs/protein_assembly.md` section 14. The Mesh now remembers the lattice energy together with
the state it belongs to (compared bit for bit), so the second request of a step computes
nothing; the assembly hands it the energy of one pass of the closed-form kernel each time it
leaves the lattice in a new state (`proteinAssemblyLatticeEnergy = kernel`, the default; `mesh`
keeps the Mesh's own number); and the per-point force vectors are no longer reallocated twice a
step. With `mesh` every output file is byte-identical to before; with `kernel` the trajectory
and the assembly log are, and `EnergyForce.csv` differs in 1 and 6 of 24 001 rows of the
lattice-energy column by at most 10⁻¹¹ pN nm [M].

Ladder inputs, one thread, four runs at a time [M]:

| run | plain CG | factor | factor, energy remembered | factor, kernel energy | plain CG / last |
|---|---|---|---|---|---|
| `t_K1000_dt0.06` | 275 s | 178 s | 120 s | 91 s | 3.0 |
| `t_Kth1e4_dt0.06` | 531 s | 184 s | 125 s | 96 s | 5.5 |

On the periodic fluid tile (`f_Kth1e4_dt0.06`: flips, elastic box) the same holds: with `mesh`
all eight output files, the flip log and the box log among them, are byte-identical to the run
before the change; with `kernel` all but `EnergyForce.csv`, whose lattice-energy column differs
in 30 of 24 001 rows by at most 1e-8 pN nm. That run takes 1296 s with plain CG, 977 s with the
factor, 881 s with the energy remembered and 850 s with the kernel energy: at 750 subunits the
flips and the irregular-patch kernels are most of it.

At 525 to 600 subunits a step is now `relax_implicit` 32 % (factor builds 7 % of the step at
this ladder's addition rate), the surface bond twice a step 15 %, the membrane 19 %, additions
9 % (ladder rate); the Mesh's lattice-energy routine is gone from the profile [M]. The last
column of the table in 9.3 is the model's figure for this state of the code; section 9.6 has
the measurement on the Xeon.

### 9.6 Timed at production size (2026-12-05, on Rockfish 2026-12-07)

**Where.** First on the Mac (M5, four threads; the cluster could not be reached on 5
December), then on Rockfish on 7 December with the same source and the same inputs
(`timing_cluster.sh build | built | push | submit | status | pull`, its own tree
`/scratch4/mjohn218/yying7/slimed_precond_timing`, one 4-CPU job per case on `shared`). The
design, the Mac's numbers and what they showed come first; the Xeon's numbers and the
projection of a production run from them are under "On the Xeon node" below.

**What is timed.** One binary (`build-precond`, the code of 9.5), each case twice on the same
cores, one after the other: `_new` with the defaults (`factor`, `kernel`) and `_old` with
`proteinAssemblyImplicitPreconditioner = none`, `proteinAssemblyLatticeEnergy = mesh`, which is
the arithmetic of the binary the production jobs run. The two cases are the two production
inputs of `analysis/nerdss_lattice` (lFace 20, dt 0.06 µs, 2 wall substeps, bond on the limit
surface signed by the membrane normal, foot points re-found every 100 steps): the 300 nm
clamped sheet with `gagK*` = 1000, and the periodic 400 nm tile with the elastic box, flips at
0.05 per edge per µs and `gagKtheta` = 10⁴. A lattice of N subunits is grown quickly and then
held for 6000 steps; the cost of a step is the wall time over the last 3000 of them, where
nothing is added, from a time stamp taken about every 2 s on the iteration the binary last
announced.

**Why two lattices.** The driver has no restart, so the state of a production run at N
subunits cannot be loaded, and for a large lattice it cannot be reached quickly [M]:

- grown at one subunit per 4 steps, a 3000-subunit cap of the NERDSS sphere ends with bonds
  stretched by 17 to 29 nm, 60 to 70 % of the steps cut at the cap and about a thousand solves
  stopped on negative curvature, and the old and the new solve take the same time (271 s and
  273 s for the run). That is not the state a production step is paid in;
- with the membrane bond taken away (`scaffoldingSpringConstant` 10⁻⁴) the lattice has no load
  at all, because it has no noise of its own: `E_lattice` 0.02 pN nm, 1 iteration a step with
  the factor and 26 without, against 3 to 5 and about 50 in a run.

So: the first N subunits of the NERDSS lattice (`timing_cap_lattice.py`) at one subunit per 16
steps for N ≤ 1000, where the membrane keeps up (5 % of the steps cut at N = 1000, largest
bond stretch 1.9 nm); and for all sizes a flat lattice with the same bond network
(`timing_flat_lattice.py`: hexamers 10.3 nm apart, bonds of 2.6 and 5.1 nm, degree 3) under the
flat sheet. The flat lattice is at rest at any size, one bond length below the membrane, and
is driven through the same bond by the membrane's thermal motion; every part of the step is
paid at full size. It lacks the strain of a lattice that the membrane flattens, and the dome.
Its clamped sheet is 400 nm (the 3761-subunit patch is 300 nm across); at 1000 subunits the
300 nm sheet gives 12.0 → 4.5 ms against 12.5 → 5.3.

**Cost of a step in the hold on the Mac, ms, old → new [M].**

| subunits | clamped, NERDSS cap | clamped, flat | fluid tile, NERDSS cap | fluid tile, flat |
|---|---|---|---|---|
| 250 | 4.3 → 2.0 | 4.8 → 2.9 | 21.1 → 13.8 | 19.5 → 13.9 |
| 500 | 7.4 → 2.8 | 7.3 → 3.7 | 30.6 → 14.9 | 26.8 → 15.3 |
| 1000 | 14.5 → 4.3 | 12.5 → 5.3 | 50.7 → 16.6 | 40.8 → 17.3 |
| 2000 | | 23.5 → 8.8 | | 69.4 → 22.2 |
| 3000 | | 34.7 → 12.5 | | 98.5 → 27.2 |
| 3761 | | 42.7 → 15.5 | | 120.8 → 31.0 |
| old / new at the largest size | 3.4 | 2.8 | 3.1 | 3.9 |

Conjugate-gradient iterations a step: 2.8 to 2.9 (`gagK*` 1000) and 3.4 to 3.5 (`gagKtheta`
10⁴) with the factor at every size, for both lattices; without it 45 to 50 and 146 to 164 on
the cap, 36 and 108 to 112 on the flat lattice. The flat lattice is the quieter problem for
the old solve (its `E_lattice` is 17 pN nm at 1000 subunits against 1600 on the cap), so the
flat columns understate the old cost by about 20 % at 1000 subunits and the gain with it; the
new cost is the same to 5 % on the same sheet. No solve reached the iteration ceiling in any
run.

**Scaling.** Every column is a straight line in the subunit count to within 0.4 ms [D]:

| | old | new |
|---|---|---|
| clamped, cap (N ≤ 1000) | 0.7 ms + 13.7 µs per subunit | 1.2 ms + 3.1 µs per subunit |
| clamped, flat | 1.9 ms + 10.9 µs | 1.8 ms + 3.6 µs |
| fluid tile, cap (N ≤ 1000) | 11.1 ms + 39.6 µs | 13.0 ms + 3.7 µs |
| fluid tile, flat | 12.2 ms + 28.8 µs | 12.7 ms + 4.8 µs |

Nothing grows faster than the lattice up to 3761 subunits. The factor's fill does (5.1
off-diagonal blocks a subunit at 250, 13.0 at 3761, 14 MB; flat lattices), but the block solve
stays 15 to 16 % of the main thread at 3000 and at 3761 [M, `sample`]. The slope of the old
clamped line is 1.7 times smaller than the production job's on the Xeon (3.0 ms + 23 µs per
subunit there, foot points re-found at every addition); 1.85 was the ratio of the two machines
measured before on the membrane code.

**What a step is made of now** (clamped, flat, 3000 and 3761 subunits, main thread [M]): the
lattice step 66 to 69 % (the solve 46 to 49 %: the lattice kernel 19 %, the block solve 15 to
16 %, factor builds 9 %), the membrane bond pass 30 % (`calculate_scaffolding_energy_force`);
29 % of all samples are in `gsl_matrix_get` and `gsl_matrix_set` called through the library
stub, element by element, wherever a `Matrix` is read with `operator()`.

**Two things the timing showed that the ladder runs did not.**

1. *The factor is rebuilt every 60 to 80 steps in a steady lattice* (69 to 94 builds in each
   hold of 5500 to 6000 steps, at every size of the flat set). The solve takes 2 iterations
   with a fresh factor and 3 from a few steps later on, and one excess iteration a step fills
   the budget of 60 in that time. A build costs what about 35 iterations cost at 750 subunits,
   more at 3761 (267 block products a subunit in the factorisation against 77 at 1000): builds
   are 9 % of the main thread there. The budget would better be counted against the cost of a
   build at the current size.
2. *Additions faster than about one per 5 steps are slower with the factor*, since each
   addition builds one: growing the 3000-subunit flat lattice at one subunit per 2 steps costs
   35 ms a step on average with the factor and 27 ms without (clamped); at one per 16 steps
   the factor is still 1.6 to 2.1 times faster. The production runs add one subunit per
   1233 steps and are not affected; a fast-growth test run should set
   `proteinAssemblyImplicitPreconditioner = none` or a slower rate.

**A production run from the Mac's numbers [D].** One subunit per 1233 steps to 3761, then
5000 µs, with the cap lines extended beyond 1000 subunits (the flat lines show the extension
is straight), on the M5 with four threads: clamped 35 h → 9 h, fluid tile 114 h → 26 h. With
the flat lines: 30 h → 11 h and 88 h → 29 h. The same sum with the Xeon's lines is below.

**How good the Mac's numbers are.** The Mac carried other work throughout (load 3 to 4 on ten
cores). Three cases were run twice: 34.7 → 12.5 ms (3000, flat) and 4.3 ms (1000, cap, new)
came out the same to 0.1 ms (the old half of the cap repeat is void: the Mac went to sleep
during it); the 3761 flat case gave 20.8 ms for the new solve the first time
and 15.5 ms the second, the old solve 42.8 and 42.7. A third run of it under the profiler went
at 15.7 ms, so the table carries 15.5 and the first pass is kept in `timing_local.md` as it
came out. One seed per case.

Tables: `analysis/integrator_study/timing_local.md`, `timing_local_repeat.md`. Runs:
`~/slimed_runs/integrator_study/timing_local`, `timing_local_repeat`, `timing_profile`; the
first two designs, kept for the record, in `timing_local_strained_discarded` and
`timing_trial`.

**On the Xeon node (Rockfish, 2026-12-07) [M].** The same 19 cases with the same inputs. The
binary is built there (GCC 12.3.0, Release, OpenMP) from the source the Mac's binary was built
from, tarred from the working tree before the restart work of that day; a copy of that source
stays in the tree (`SLIMED/`, `src.rev`). One 4-CPU job per case on `shared` (Xeon Gold 6248R
nodes of 48 cores that other users' jobs share: node load 10 to 65 while the jobs ran), new
then old on the same cores, the whole set twice (jobs 33445648 to 33445666 and 33446967 to
33446985). Cost of a step in the hold, ms, old → new, mean of the two passes:

| subunits | clamped, NERDSS cap | clamped, flat | fluid tile, NERDSS cap | fluid tile, flat |
|---|---|---|---|---|
| 250 | 7.4 → 3.6 | 6.4 → 3.4 | 32.9 → 20.6 | 29.8 → 20.6 |
| 500 | 11.3 → 3.8 | 10.8 → 4.8 | 48.4 → 22.5 | 41.5 → 22.7 |
| 1000 | 22.4 → 6.5 | 17.8 → 7.7 | 81.1 → 26.5 | 65.2 → 27.5 |
| 2000 | | 37.9 → 15.2 | | 117.2 → 36.8 |
| 3000 | | 57.2 → 22.7 | | 169.8 → 45.9 |
| 3761 | | 72.2 → 28.4 | | 214.8 → 55.8 |
| old / new at the largest size | 3.4 | 2.5 | 3.1 | 3.9 |

(The two clamped 250-subunit entries are the second pass alone, see below; 1000 subunits on
the 300 nm sheet: 16.8 → 6.7.)

- *The gain is the Mac's.* Old over new at the largest size was 3.4, 2.8, 3.1 and 3.9 there.
  The work of a step is the same on the two machines: iterations a step, factors built, steps
  cut and energies agree in every logged digit for the clamped runs, and to the last digits
  for the fluid tile (2.8 to 2.9 and 3.4 to 3.5 iterations with the factor; 36 to 50 and 108
  to 164 without).
- *The Xeon node is 1.2 to 1.8 times slower than the M5*, old and new alike, and more so the
  larger the lattice: about 1.5 at 500 to 1000 subunits, 1.7 to 1.8 at 3000 and 3761. The
  1.85 measured before on the membrane code was the upper end.
- *Lines* [D], residuals up to 0.7 ms on the cap, 3.1 ms (old) and 1.2 ms (new) on the flat
  lattice, whose cost a subunit rises a little with size on this machine (new solve, clamped:
  5.8 µs a subunit between 500 and 1000, 7.5 between 3000 and 3761):

  | | old | new |
  |---|---|---|
  | clamped, cap (N ≤ 1000) | 1.9 ms + 20.2 µs per subunit | 2.3 ms + 4.1 µs per subunit |
  | clamped, flat | 0.7 ms + 18.8 µs | 1.1 ms + 7.2 µs |
  | fluid tile, cap (N ≤ 1000) | 16.6 ms + 64.4 µs | 18.6 ms + 7.9 µs |
  | fluid tile, flat | 14.5 ms + 52.4 µs | 17.7 ms + 9.8 µs |

  The old clamped cap line is the production job's to 15 % (3.0 ms + 23 µs per subunit
  there, foot points re-found at every addition): the quickly grown cap is paid like the
  slowly grown one.
- *Growth at one subunit per 2 steps is again slower with the factor* on the clamped flat
  lattice (old over new 0.76 to 0.85 from 2000 subunits up), as on the Mac.

**A production run on the Xeon node [D from M].** One subunit per 1233 steps to 3761, then
5000 µs (4.72 million steps), summed over the lines above:

| run | old solve | new solve | section 9.3's model | assumed from the Mac × 1.85 |
|---|---|---|---|---|
| clamped sheet, `gagK*` = 1000, cap lines | 53 h | 13 h | 57 h → 12 h | 65 h → 17 h |
| the same, flat lines | 48 h | 20 h | | |
| periodic fluid tile, `gagKtheta` = 10⁴, cap lines | 183 h | 44 h | about 150 h → 39 h | about 210 h → 50 h |
| the same, flat lines | 151 h | 48 h | | |

The cap lines are extended from 1000 to 3761 subunits; the flat lines are measured to 3761
but understate the old solve (above). The clamped run fits in one 36 h job with room to
spare. The fluid tile does not at dt 0.06 µs: its membrane, box and flips alone are 18 ms a
step, 23 to 24 h for the whole run before any lattice. At 0.12 µs, with the intervals held in
µs, it would be about half (recommendation 2 of section 5); and since 7 December the driver
can be stopped and continued (`docs/protein_assembly.md` section 15), so two jobs carry it at
0.06 µs.

**How good the Xeon's numbers are.** Two passes on different nodes: 27 of the 34 numbers that
both passes have agree to 5 %, the other seven differ by 8 to 16 %, all on the clamped flat
lattice or at 3761 subunits (for instance 26.9 and 29.8 ms, 58.6 and 53.0 ms for the new
solve at 3761; 19.2 and 16.3 ms for the old one at 1000). The nodes are shared, and several
of these jobs ran side by side on one node. The first pass stamped the time with a file the
binary's output filter rewrote at every step and a shell loop read every 2 s; on the cluster's
scratch file system the reader mostly finds that file empty when steps take a few ms, so the
runs of about 20 s lost nearly all their stamps and the two clamped 250-subunit entries of
that pass are dropped. `timing_job.sh` now stamps in the filter itself (perl, no file per
step; it reproduces the Mac's 4.3 → 2.0 ms at 250 subunits), which is what the second pass
ran. One seed per case; no profile was taken on the Xeon.

Tables: `analysis/integrator_study/timing_rockfish.md`, `timing_rockfish_repeat.md`. Runs
(small files only): `~/slimed_runs/integrator_study/timing_rockfish`,
`timing_rockfish_repeat`; on the cluster `/scratch4/mjohn218/yying7/slimed_precond_timing`
(scratch, purged in time).


