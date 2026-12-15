# Protein assembly with the implicit lattice step: mesh size, time step, lattice stiffness (2026-11-18/19)

Scripts in this directory; runs under `~/slimed_runs/implicit_assembly/` on the Mac (`tests/` the
dt ladders, `production_local/` the first 10 ms set, `production_long/{L20,L10}/` the final 40 ms set).
The lFace 5 set was dropped: it needs the cluster (2e6 steps per run) and the Rockfish control socket
was down for the whole campaign; `job.sh` / `cluster.sh` and its parameter files
(`~/slimed_runs/implicit_assembly/production/p_L5_*`) are ready but unused.

| file | what |
|---|---|
| `make_runs.py` | writes `input.params` for the ladders (`--set tests`, `tests0`), the stiffness checks (`checks`), the 10 ms set (`production`) and the 40 ms set (`production_long`) |
| `run_local.sh` | local batch driver (renamed binary, one thread each, detached) |
| `job.sh`, `cluster.sh` | the Slurm job (pre-flight timing, fit to the limit, heartbeat) and the build / push / submit / pull helper through the control socket (unused) |
| `reduce.py` | one run -> `reduced.npz` (bud height, cap height above the rim, lattice lift, energies, mesh health, throughput) |
| `tests_table.py`, `ladder_figure.py` | the ladder table and figure |
| `production_report.py` | the production table and figures (bud and cap height, energies, throughput) |
| `make_gifs.sh` | the three animations of one run: two-panel cut + height map, styled top-down heatmap, styled 3D side view |

## 1. What "the implicit integrator" is in this tree

`proteinAssemblyLatticeIntegrator = implicit` (docs/protein_assembly.md section 9) replaces the
substepped explicit Euler relaxation of the **bonded lattice** by one linearly implicit
(Rosenbrock-Euler) step, solved matrix-free by conjugate gradients at a relative residual of 1e-4,
one Newton iteration. It is stable at any `mobility x k x dt`, so the lattice stiffness no longer
sets the time step; its cost is one lattice force evaluation per CG iteration, and the CG count
grows like the square root of `mobility x k x dt`. The **membrane** is still advanced by the
explicit Brownian step with the mesh walls substepped (`meshForceSubsteps`), and the
membrane-monomer bond (4.5 pN/nm on the vertex) is part of that explicit step. The time-step limits
measured below are therefore the membrane's and the bond coupling's, not the lattice's.

Only the bonded mode uses `gagKsigma/theta/phi/omega` (the rigid mode has no lattice energy), so
every run here is `proteinAssemblyMode = bonded`, with the closed-form lattice forces
(`proteinAssemblyLatticeForces = analytic`, the default).

## 2. Common settings

300 x 300 nm clamped sheet (`boundaryType = Mixed`, X/Y `Fixed`, two fixed rings, sheet at z = 10,
`surfaceSolver = iterative`), kc = 83.4 pN nm, K_A = 250 pN/nm referenced to the flat area (the
prescribed setting; at T = 1 it holds about 1.7 pN/nm of frame tension), kT = 4.17 pN nm, global
area constraint. In-plane dynamics with the prescribed mesh terms (edge tether 0.7-1.75, altitude
floor 0.4, crease wall 60 deg / 500, constants 83.4) and no edge flips. The 109-mer Gag cap
(`data/sample_csv/GagR50S_109.csv`, 4.21 nm spacing, 50 nm sphere, 5.8 nm sagitta) grown from the
apex monomer 54 by `nearest` selection, `always` accepted; bond 9.0 nm / 4.5 pN/nm; mobility
0.1 nm/(pN us), rotational 0.01 1/(pN nm us); implicit step, tolerance 1e-4, one Newton iteration.

Resolution rules: `diffConst = 25 / lFace^2` (1, 0.25, 0.0625 at lFace 5, 10, 20) so the
membrane clock `D lFace^2` is the same on every mesh; `meshForceSubsteps = ceil(dt / delta_W)` with
`delta_W = 0.0025 (lFace/5)^2 us`, because the wall relaxation rate is mobility x k_wall and the
mobility scales as D.

## 3. The dt ladders (short tests)

Full table: `ladder_table.md`; figure: `ladder.png`. Every test is 50 us of physical time at
K = 1000 with one monomer every 0.05 us (lattice complete at 5.5 us), frames every 1 us, the same
seed at every dt, run twice: at T = 1 (`t_` runs) and as the T -> 0 steepest descent on the same
energy (`z_` runs: KBT and diffConst x 1e-6, mobility unchanged), so that bud height and E_bend
carry no thermal noise and their dt dependence is the discretisation error alone. The tail is the
last 25 us. Thermal roughness makes the 5 % rule on a 1-2 nm bud meaningless at T = 1 (the T = 1
bud columns differ by their noise realisation, 0.3-0.5 nm frame to frame), so the bud criterion is
read from the T -> 0 ladder; the T = 1 E_bend is kept because it carries a real dt dependence that
the T -> 0 runs cannot show.

![ladders](ladder.png)

| lFace | stable (finite, lattice intact) | E_bend (T = 1) within 5 % of dt/4 | bud and E_bend (T -> 0) within 5 % of dt/4 | bond coupling | chosen dt | wall substeps |
|---|---|---|---|---|---|---|
| 5 | dt <= 0.02 (0.04 finite but E_bend x25, 0.08 diverged) | dt <~ 0.003 (0.005: +6.5 % vs 0.0025; 0.01: +26 %; 0.02: x2.5) | dt <= 0.01 (+0.5 % / +0.3 %); 0.02: +11 % / +27 % | fine to 0.02 | **0.005** | 2 |
| 10 | dt <= 0.16 (0.32 finite, E_bond x15) | dt <= 0.04 (+3.7 %); 0.08: +11 %; 0.16: +27 % | dt <= 0.02 (+3.2 % / +0.6 %); 0.04: -7 % / -1.5 %; 0.08: +16 % / +5 % | E_bond x1.8 at 0.16 | **0.03** | 3 |
| 20 | dt <= 0.32 (0.64: 78 steps only, E_bend x2) | no dt dependence seen (E_bend 68-82 kT, 10 % noise) | 0.04: +5.4 % / +5.1 %; 0.08: -5.1 % / -5.7 %; 0.16: +20 % / +27 % | no clear trend to 0.32 | **0.06** | 2 |

What the ladders say:

- **The implicit step took the lattice out of the dt budget, not the membrane.** At every dt the
  lattice stayed intact (largest nearest-neighbour distance 5.05-5.07 nm, 109 of 109 assembled,
  E_lattice finite) up to the step at which the *membrane* blew up; the CG count rose from 9 to 90
  iterations per step over the ladder (it scales as sqrt(mobility x k x dt)) and never failed.
- **The binding limit at lFace 5 is the explicit bending step.** Gamma_max = D kc q_max^4 a / kT =
  4.2e4 / lFace^4 per us is 67/us at lFace 5, 4.2 at lFace 10, 0.26 at lFace 20 (D lFace^2 fixed),
  so the Euler stability bound 2 / Gamma_max is 0.03 us at lFace 5 and the mesh-scale modes are
  overheated by Gamma dt / 2 before that: the total E_bend at T = 1 is +6.5 % at dt 0.005 and
  +26 % at 0.01, which is where the earlier 300 nm campaigns ran (lFace 4.2 at dt 0.01 had
  Gamma_max dt = 1.35). The modes that carry the bud (q lFace <= 2) are within 5 % up to dt 0.01
  (docs/mesh_force_substeps.md), and the T -> 0 ladder confirms the shape is converged there.
  dt 0.005 at lFace 5 is the compromise: the shape error is nil, the mesh-mode overheating +6.5 %,
  and 10 ms of run fit a 36 h job; the strict reading (dt 0.0025) would need 4e6 steps.
- **At lFace 10 and 20 the bending step is slack and the bond coupling takes over.** The vertex
  under a monomer is driven by 4.5 pN/nm times the monomers it carries at the zone-corner mobility;
  E_bond rises steeply once dt passes ~0.1 us (lFace 10: 31 -> 57 -> 450 kT at 0.08 -> 0.16 -> 0.32
  at T -> 0). The chosen steps sit a factor 3-5 below that.
- **Mesh health:** the min altitude sits at 0.24-0.39 lFace (the 0.4 floor is a soft wall) and
  free edges at 0.44-0.57 to 1.9 lFace at lFace 5 against 0.6-1.8 at lFace 10/20: the fine mesh
  under the lattice is the most squeezed. Doubling the substeps at lFace 5, dt 0.01 (8 instead of
  4) changed E_bend by 0.5 % and the bud by 0.02 nm.
- **The stiffness checks** at the chosen dt (`c_` runs, K = 100 and 10 000) are all finite and
  complete. At K = 100 the lattice flattens (sagitta 1.7-2.2 nm, E_lattice 16-19 kT) and the bud is
  negative; at K = 10 000 it keeps its 5.9-6.2 nm sagitta at < 1 kT of strain and the CG count is
  37 / 91 / 126 per step at lFace 5 / 10 / 20 (mobility x k x dt = 5 / 30 / 60).

## 4. Production set

lFace 10 and 20 x 3 K_lattice (gagKsigma = gagKtheta = gagKphi = gagKomega = 100, 1000, 10 000;
pN/nm for the bond, pN nm for the angles), seed 20261118, plus a second seed (20261119) at K = 1000
for each lFace: eight runs of **40 ms** each. The lattice grows at **one monomer every 37 us: 0.027
monomers per us (27 per ms)**, so the 109-mer is complete at 4.0 ms and then relaxes with the membrane
for 36 ms. (A first set of 10 ms runs, `production_local/`, was still rising in bud height; the 40 ms
runs use the same seeds, steps and rate, so their first 10 ms reproduce it.) Frames every 20 us (2000
per run) with the per-face energies beside every frame (`localOutput = true`).

| lFace (nm) | dt (us) | diffConst (nm^2/us) | wall substeps | steps for 40 ms | addition every | faces / free vertices | frame tension sigma (pN/nm) |
|---|---|---|---|---|---|---|---|
| 10 | 0.03 | 0.25 | 3 | 1 333 333 | 1233 steps | 2160 / 891 | 0.55-0.59 |
| 20 | 0.06 | 0.0625 | 2 | 666 667 | 617 steps | 540 / 180 | 0.14 |
| (5) | 0.005 | 1 | 2 | 8 000 000 | 7400 steps | 8400 / 3819 | 1.56 (ladder run) |

The frame tension is measured from the global-area energy, sigma = K_A (A - A0) / A0 with A0 the flat
area: the constraint holds the thermal area excess of the modes the mesh resolves, so the coarser
sheets are *less tense* (7x between lFace 20 and lFace 5). This is a resolution artefact of the
setting, not of the integrator, and it matters for what follows. `figures/frame_tension_vs_lface.png`
(`tension_figure.py`) plots it against the continuum estimate alpha = kT/(8 pi kc) ln((kc q_max^2 +
sigma)/(kc q_min^2 + sigma)) with sigma = K_A alpha: the estimate matches at lFace 5 and
over-predicts the coarse meshes (1.2 against 0.56 at lFace 10, 0.77 against 0.11 at lFace 20), i.e. the
Loop limit surface of a coarse control net carries much less excess area in its mesh-scale modes than
kc q^4 modes would (the measured excess is worth ~760 / 27 / 2 modes at lFace 5 / 10 / 20).

![tension](figures/frame_tension_vs_lface.png)

All eight ran on the Mac, one thread each, four at a time, detached (`production_long/chain.sh`):
lFace 20 in 38-87 min each, lFace 10 in 4-5 h each (the first hour shared the machine with another
session's 8-thread job at a third of the speed).

## 5. Results

Table: `production_table.md` (tail = last 30 % = 12 ms). Figures: `figures/bud_height_vs_time.png`,
`figures/energies_vs_time.png`, `figures/throughput.png`. Animations, one set per run, in
`figures/<run>_animation.gif` (side-view cut of the limit surface with the monomers and their bonds,
plus the height map above the far field, as for the earlier assembly runs), `<run>_topdown.gif`
(styled heatmap) and `<run>_sideview.gif` (styled 3D geometry), runs `p_L{10,20}_K{100,1000,10000}` and
`p_L{10,20}_K1000_s2`.

Two heights are reported. The **bud above the far field** (the earlier definition: the limit surface
within 5 nm of the lattice centroid, minus the mean height of the free vertices beyond 0.35 of the
side) and the **cap above its own rim** (the same, minus the limit surface at the lattice's radius).
The first contains the sheet's slow undulations under the lattice, the second does not.

| lFace | K | seed | steps/s | bud above far field (nm) | cap above rim (nm) | rim above far field (nm) | lattice lift (nm) | E_bond (kT) | E_lattice (kT) | E_bend, sheet (kT) | mesh transients |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 10 | 100 | 1 | 92 | 3.9 +- 0.9 | 2.35 +- 0.41 | 1.5 +- 0.7 | 3.1 +- 0.8 | 26.7 | 8.3 | 445 +- 21 | none |
| 10 | 1000 | 1 | 88 | 6.1 +- 0.8 | 3.82 +- 0.33 | 2.3 +- 0.7 | 4.4 +- 0.8 | 30.2 | 1.5 | 451 +- 21 | none |
| 10 | 1000 | 2 | 87 | 5.6 +- 1.2 | 3.79 +- 0.33 | 1.8 +- 1.1 | 3.8 +- 1.3 | 30.2 | 1.5 | 450 +- 21 | none |
| 10 | 10 000 | 1 | 74 | 6.3 +- 0.8 | 3.96 +- 0.32 | 2.3 +- 0.7 | 4.5 +- 0.7 | 30.9 | 0.3 | 451 +- 21 | none |
| 20 | 100 | 1 | 292 | 4.8 +- 1.1 | 2.94 +- 0.35 | 1.9 +- 1.1 | 4.5 +- 0.9 | 60.9 | 4.0 | 90 +- 9 | 4 of 2003 frames (106 kT) |
| 20 | 1000 | 1 | 232 | 5.3 +- 1.0 | 3.14 +- 0.31 | 2.2 +- 1.1 | 4.8 +- 0.8 | 62.9 | 0.8 | 91 +- 9 | 3 of 2003 (30 kT) |
| 20 | 1000 | 2 | 233 | 5.6 +- 1.1 | 3.04 +- 0.29 | 2.6 +- 1.0 | 5.8 +- 1.4 | 63.4 | 0.8 | 92 +- 9 | 6 of 2003 (126 kT) |
| 20 | 10 000 | 1 | 127 | 5.2 +- 1.1 | 3.13 +- 0.29 | 2.1 +- 1.1 | 4.7 +- 0.9 | 64.0 | 0.2 | 91 +- 9 | 3 of 2003 (31 kT) |

All eight: 109 of 109 assembled ("the lattice is complete" in `run.log`), every energy finite, min
altitude 0.33-0.40 lFace (the 0.4 wall), edges 0.62-1.78 lFace (tether walls 0.7 / 1.75), run to the
end (no cuts).

![bud](figures/bud_height_vs_time.png)

Cap above the rim by 5 ms window (nm), with the rim's own height above the far field:

| run | cap above rim, 0-5 / 5-10 / ... / 35-40 ms | rim above far field |
|---|---|---|
| L10 K100 | 1.25 2.35 2.44 2.22 2.19 2.27 2.38 2.35 | +0.8 +2.2 +3.1 +1.8 +1.6 +1.3 +1.7 +1.6 |
| L10 K1000 | 2.09 3.79 3.87 3.66 3.73 3.78 3.82 3.82 | +1.0 +2.9 +3.7 +2.5 +2.4 +2.1 +2.4 +2.3 |
| L10 K1000 s2 | 2.09 3.72 3.75 3.80 3.82 3.82 3.78 3.76 | -0.7 +1.8 +2.3 +2.0 +1.7 +2.0 +2.4 +1.2 |
| L10 K10000 | 2.18 3.94 4.00 3.79 3.87 3.93 3.96 3.96 | +1.0 +3.0 +3.8 +2.5 +2.5 +2.1 +2.5 +2.4 |
| L20 K100 | 1.12 2.53 2.75 2.68 2.42 2.70 2.83 3.04 | -2.5 -2.0 +1.0 -1.6 -1.9 +0.5 +1.9 +1.7 |
| L20 K1000 | 1.62 2.71 2.78 2.79 2.75 2.88 3.22 3.12 | -2.4 -2.0 +0.9 -2.0 -1.7 +0.6 +2.5 +1.8 |
| L20 K1000 s2 | 1.47 3.08 3.14 3.25 3.18 3.15 2.95 3.12 | +1.2 +5.5 +4.3 +5.8 +4.9 +3.6 +2.1 +3.3 |
| L20 K10000 | 1.38 2.79 2.86 2.91 2.89 3.00 3.12 3.12 | -2.5 -2.0 +0.9 -1.9 -1.7 +0.7 +2.4 +1.6 |

- **The cap height above its rim is converged** by the second 5 ms window at lFace 10 (3.8 nm at K =
  1000 from 5 ms on, the two seeds within 0.05 nm) and by 10-15 ms at lFace 20 (the K = 1000 runs drift
  from 2.8 to 3.1 nm over 40 ms; call it 3.0 +- 0.15). The remaining windows move by less than the
  frame-to-frame roughness (0.3 nm).
- **The bud above the far field does not converge on this sheet**: the rim under the lattice wanders by
  +- 1 nm at lFace 10 and +- 3 nm at lFace 20 on ms time scales for the whole 40 ms (upper panels: the
  three lFace 20 runs that share a seed move together; seed 2 sits 3-5 nm higher for 20 ms). That is the
  300 nm sheet's own long-wavelength undulation, <h^2> ~ kT / (A sigma q^2) at the frame tension of
  0.14-0.6 pN/nm above, relaxing in kT / (D a sigma q^2) ~ 1-3 ms. It is a property of the sheet at this
  tension, not a lack of simulated time; the earlier 10 ms numbers (6.9 nm at lFace 10 K = 1000, 1.4 nm
  at lFace 20) were snapshots of it.
- **lFace 10 resolves the stiffness dependence, lFace 20 does not.** At lFace 10 the cap is 2.35 nm at
  K = 100 (the lattice flattens: 8 kT of strain, sagitta ~2 nm, lift 3.1 nm) against 3.82 and 3.96 nm at
  K = 1000 and 10 000 (the lattice keeps its sagitta at 1.5 / 0.3 kT). The last factor of ten in K buys
  0.15 nm. At lFace 20 the three are 2.9-3.1 nm: the 50 nm cap spans two and a half faces, the cap at
  K >= 1000 is under-resolved by ~20 % (3.1 against 3.9 nm), and the K = 100 cap is *over*-estimated
  (2.9 against 2.35) because the coarse mesh cannot follow a flattened lattice either.
- **The coarse mesh carries twice the bond energy** (61-64 kT at lFace 20 against 27-31 at lFace 10):
  109 monomers tied to the few vertices under the cap cannot all sit 9 nm from one.
- **Mesh transients at lFace 20, dt 0.06**: 3-6 single frames per run (of 2003) where one vertex at the
  lattice rim slides ~10 nm in the plane and drops 5 nm, the mesh energy jumps from 9 to 30-126 kT and
  (in one case) the bond stretch to 19 nm, all gone by the next frame 20 us later. The lattice step is
  not involved (CG counts unchanged), and nothing of the kind happens at lFace 10 (dt 0.03). dt 0.06 is
  at the edge the ladder found (+- 5 % at 0.04-0.08); a dt of 0.04 would cost 1.5x and probably remove
  them. They do not move the tail statistics (medians and the cap height are unaffected).
- **Mesh health** is the same across K: the altitude floor is touched (0.33-0.40 lFace against the 0.4
  wall) and the tether walls are reached on both sides at both mesh sizes; nothing crossed.

## 6. What mesh size and time step cost in accuracy and bought in throughput

The implicit lattice step made the lattice stiffness free: the step time rises only through the CG
count (K = 10 000 costs 1.25x at lFace 10 and 2.3x at lFace 20 against K = 100, the lattice being a
larger share of a cheap step), and no stiffness ever limited dt. Everything else is the membrane's:

| lFace | dt (us) | steps / s (Mac, 1 thread, 4 runs on a free machine) | simulated ms per wall hour | 40 ms run | accuracy cost |
|---|---|---|---|---|---|
| 5 | 0.005 | ~20-30 (ladder; not run) | ~0.4-0.5 | ~80-100 h | reference; mesh-mode E_bend bias +6.5 % |
| 10 | 0.03 | 74-92 | 8-10 | 4-5 h | shape converged (ladder); cap height resolved to +- 0.3 nm per frame, K dependence resolved: ~25x the lFace 5 throughput |
| 20 | 0.06 | 127-292 | 27-63 | 0.6-1.5 h | cap under-resolved by ~20 % and K-independent, bond energy doubled, rare mesh transients, sheet 4x softer than lFace 10: ~100x throughput |

The time step scales as the mesh allows: bending-step stability sets it at lFace 5 (Gamma_max dt
< 2, with the E_bend overheating before that), the bond coupling (~0.1 us) at lFace 10 and 20. The
useful trade is lFace 5 -> 10: 25 times the throughput for a cap that the ladder shows converged in
shape; lFace 20 is too coarse for a 50 nm cap on this sheet. Across mesh sizes the comparison is not
at equal physics, however: D lFace^2 was held fixed (same membrane clock) but the frame tension was
not (0.14 / 0.6 / 1.6 pN/nm), so the coarse sheets undulate more under the lattice and the far-field
bud reads differently for that reason alone. The cap-above-rim comparison is insensitive to it.

## 7. Caveats, unconverged and cut runs, suggested changes

- **lFace 5 dropped** (user decision 2026-11-19 after the socket stayed down): no reference-mesh run,
  so the lFace 10 cap heights are "converged in dt and in time", not "converged in mesh". The ladder's
  T -> 0 comparison (section 3) is the only mesh statement at lFace 5.
- **No run was cut**; all eight ran their 40 ms. Converged: the cap above its rim, everywhere. Not
  converged, and not convergeable at this sheet size and tension: the bud above the far field, which
  is the cap plus a +- 1-3 nm random walk of the sheet under it.
- **Two seeds only at K = 1000**; at lFace 10 they agree to 0.05 nm in the cap, so the K = 1000 vs
  10 000 difference (0.15 nm) is marginal and the K = 100 difference (1.5 nm) is real.
- **Throughput**: the lFace 20 runs shared the Mac with another session's 8-thread job for part of the
  time, the lFace 10 runs for their first hour; use the numbers as ratios.
- Code changes suggested, none made: (1) reference the global area constraint to a prescribed tension
  or to a per-lFace thermally renormalised area, so that sheets of different mesh size sit at the same
  tension (today sigma scales ~1/lFace^2 through the resolved thermal excess); (2) an implicit or
  substepped bending force would lift the lFace 5 step from 0.005 to the bond-coupling bound
  (~0.05-0.1 us), a 10-20x gain the lattice step cannot give; (3) the mesh transients at lFace 20
  suggest the wall substep count (2 at dt 0.06) is marginal there, a check of `meshForceSubsteps = 4`
  would tell.
- A blown-up ladder run (`z_L5_dt0.04`) left NUL bytes in its trajectory file; `reduce.py` cannot read
  it.
