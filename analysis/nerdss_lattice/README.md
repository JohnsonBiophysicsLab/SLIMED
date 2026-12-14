# Assembly runs on lattices taken from NERDSS (2026-12-02)

Near-complete Gag lattices grown by NERDSS
(`/home/yying7/scr4-mjohn218/sikao/gag_generate_initial/run/<X>/restart0319` on Rockfish, X = 1..240)
used as the lattice of a SLIMED protein-assembly run.

| file | what |
|---|---|
| `pdb_survey.py` | largest complex, fitted sphere and coverage of a set of PDB frames |
| `nerdss_to_lattice.py` | a NERDSS restart file + the PDB of the same iteration -> `lattice.csv`, `lattice_ref.json` (NERDSS's own bonds), `edges.csv`, `lattice_info.json` |
| `make_run.py` | `input.params` of one run on such a lattice |
| `make_seed.py` | `seed.dat` and `input.params` of a run started from the last whole frame of an earlier run's outputs (`seedStateFile`; a new trajectory from that configuration, not a continuation: `docs/protein_assembly.md` section 16) |
| `job.sh` | one run per Slurm job (`shared`, 4 cpus, 36 h), stopped at 35.5 h; a heartbeat (`timing.txt`) records the step cost |
| `cluster.sh` | `collect`, `build`, `setup`, `push`, `seed`, `submit`, `chain`, `status`, `pull`, `frames` through `~/.ssh/rockfish.sock` |
| `make_gifs.sh` | the three animations of a run pulled with `cluster.sh frames` (styled side view, styled top-down map, two-panel), running or finished; `FIRST=<frame>` and `FPS` for a close-up of the end |
| `divergence_report.py` | one figure of how a run ended: energies, turned bonds and lattice radius over the run, the last logged steps, the last saved mesh against the mesh the driver left |

## Which frames

Every run's last histogram entry (`DATA/histogram_complexes_time.dat`) lists the 4000 implicit
lipids, a few free Gag or Pol monomers and small oligomers (Gag is created throughout the run), and
either one lattice of about 3500 Gag or two of about 2000 each. No run ends with a single row. The
rule used: **the second-largest complex has under 10 % of the largest's Gag**. In the 48 runs that
still have PDB files the two populations are separated by a gap (at most 5.9 %, a 203-mer, against
at least 22 %, a 662-mer); over all 240 runs four sit at 9.4 to 10.3 %, so the threshold is not
sharp there.

Only runs 1 to 48 still have files in `restart0319/PDB` (2026-12-02); 192 of the 240 folders are
empty. Of the 48, 17 pass: 4, 5, 6, 9, 12, 17, 18, 22, 25, 26, 30, 33, 34, 41, 42, 44, 48. Their last
PDBs are in `/scratch4/mjohn218/yying7/gag_last_pdb/run<XXX>_<iteration>.pdb` (copy on the Mac:
`~/slimed_runs/gag_nerdss/pdb/`). Among runs 49 to 240, another 75 pass the same rule on their
histograms but have no PDB left.

All 17 are the same object: 3610 to 3760 subunits (Gag + Pol) on a sphere of radius 65.0 nm,
covering 96 to 99.6 % of it.

## The lattice of the sample run: run 44

`nerdss_to_lattice.py` on `run/44/restart0319/DATA/restart.dat` (iteration 12 990 000, the same as
the last PDB; every COM agrees with the PDB to its 0.05 nm rounding):

- 3761 subunits (3576 Gag, 185 Pol), 99.5 % of the sphere covered, largest hole 88 nm^2;
- 5178 bonds read from the restart file: 3413 hexamer contacts (COMs 2.6 nm apart) and 1765 dimer
  contacts (5.1 nm apart; 264 of them closed off-geometry by NERDSS at 2.3 to 4.9 nm). A distance
  cutoff cannot recover this network;
- every subunit has at most three bonds (2965 with three, 665 with two, 131 with one);
- seed: the subunit opposite the largest hole, so the growth ends at the hole.

Local copy: `~/slimed_runs/gag_nerdss/lattice_run044/`; cluster:
`/scratch4/mjohn218/yying7/slimed_nerdss_lattice/lattices/run044/`.

## The run

Four jobs; the first three differ only in the bond's rule and how often the foot points are re-found:

| run | job | bond | state |
|---|---|---|---|
| `run044_K1000` | 33385637, started 2026-12-02 15:02 EST | plain (`scaffoldingBondSigned = false`) | cancelled at 12 h 14 min, 1579 subunits; valid to 109.6 ms, then the lattice is through the membrane (below) |
| `run044_K1000_normal` | 33388622, started 2026-12-03 03:28 EST | one-sided on the membrane's normal (`scaffoldingBondSignedBy = normal`) | diverged at 188.8 ms (iteration 3 147 346, 2553 subunits, 23.2 h in); 473 frames; usable to about 104 ms (below) |
| `run044_K1000_normal_rebind100` | 33396388, started 2026-12-04 12:50 EST | the same, foot points re-found every 100 steps (`proteinAssemblyRebindInterval = 100`; the only line of `input.params` that differs) | diverged at 185.5 ms (iteration 3 090 908, 2507 subunits, 32.3 h in); 464 frames; clean to about 148 ms (results of 2026-12-07 below) |

| `run044_p400_flip_Kth10000` | 33397561, started 2026-12-04 13:39 EST | as `..._rebind100` | periodic 400 x 415.7 nm tile with the elastic box, edge flips, `gagKtheta = 10000` (below); stopped by the 35.5 h limit at 104.8 ms, 1417 subunits, healthy (results of 2026-12-07 below) |

`run044_K1000`, Slurm job 33385637 on `shared` (4 cpus, started 2026-12-02 15:02 EST), tree
`/scratch4/mjohn218/yying7/slimed_nerdss_lattice/{bin,lattices/run044,runs}`. It is the lFace 20
run of the lattice sweep (`../lattice_sweep`: 300 nm clamped sheet, dt 0.06 us, no flips, bonded
lattice with the implicit step capped at 0.1 nm, bond on the limit surface) with

- `gagK* = 1000`. The sweep's 796-mer (built on a 50 nm sphere) ends on a fitted sphere of radius
  188 / 69 / 54 nm at K = 100 / 1000 / 10^4: K = 100 flattens the lattice, so 1000 is the cheapest
  stiffness at which there is a curvature to follow;
- `scaffoldingBondSigned = false` in the first job: the signed rule tests the lab z axis and
  would fire on every subunit below the lattice's equator. This was the wrong way out (below);
  the second job has `scaffoldingBondSigned = true` with `scaffoldingBondSignedBy = normal`
  (`make_run.py --bond normal`, now its default);
- `proteinAssemblyRebindInterval = 0`: foot points re-found at every addition, held in between.
  Re-binding 3761 subunits at every step would cost more than the rest of the step;
- the bonds from `lattice_ref.json`;
- one subunit every 1233 steps (74 us), half the sweep's rate; frames every 400 us.

The driver has no restart and `shared` gives 36 h, so the lattice will not be complete: `job.sh`
stops the run at 35.5 h and the frames written by then are the result. `timing.txt` (epoch seconds,
iteration, subunits; every five minutes) gives the step cost against the lattice size.

What limits the run, known before it started:

- **Area and mesh.** The membrane over the complete lattice is a sphere of radius 74 nm, 68 800 nm^2,
  against a 90 000 nm^2 sheet with 180 free vertices. The bud cannot close on this sheet.
- **Fast growth diverges.** Grown at one subunit every 2 steps (local test,
  `~/slimed_runs/gag_nerdss/timing/`), the membrane blows up with 3247 subunits in at K = 1000
  and 2726 at K = 10^4; at K = 100 the lattice completes. Whether the slow run gets further is
  what it will show.
- `proteinAssemblyPropagateInterval` above 1 is not an option for a cheaper lattice step: the bond
  forces on the membrane are only refreshed when the lattice is relaxed, and the test with 4
  diverged at the 1415th subunit.

## The first 116 ms (pulled 2026-12-03 03:12 EST, job still running)

`cluster.sh frames run044_K1000 ~/slimed_runs/gag_nerdss/cluster_1203`, then
`make_gifs.sh <that>/run044_K1000 figures t116ms`: 290 frames, 1563 of 3761 subunits, no divergence.
Animations: `figures/run044_K1000_t116ms_{sideview,topdown,animation}.gif`.

- **To 109.6 ms (1482 subunits, 39 % of the sphere) the run is what was asked for.** The lattice
  sits 9 nm under the membrane and lifts a dome 35 to 36 nm above the far field. The lattice is
  flatter than it was built: fitted radius 91 / 74 / 74 / 75 / 81 / 85 nm at 271 / 541 / 812 /
  1082 / 1352 / 1450 subunits, against 65 nm in NERDSS. The lattice energy is 3500 pN nm at 1433
  subunits.
- **At 110 ms the lattice passes through the membrane.** Within 1 ms (frames 275 to 278) about
  1250 of the 1500 subunits go from 9 nm inside the dome to 9 nm outside it; the lattice radius
  drops from 85 to 70 nm and the lattice energy to 860 pN nm. `scaffoldingBondSigned = false`
  allows this: the plain bond has a minimum on either side of the membrane, and the lattice
  relaxes its curvature strain by changing sides. **Everything after 109.6 ms is not a budding
  trajectory.** The rest of this job's frames will be of the lattice outside the membrane.
- A lattice that closes on itself needs a one-sided bond that tests the membrane's local normal;
  the shipped signed rule tests the lab z axis (`diff[2] < 0`, `Scaffolding_surface_binding.cpp`),
  which is why it was switched off here.

## The fix (2026-12-03): `scaffoldingBondSignedBy = normal`

The signed rule with its test changed from "the membrane point is below the monomer along z" to
"the monomer is on the outer side of the membrane", `(x_b - p) . n < 0` with `n` the normal of the
limit surface at the bonded point, oriented to the side of the sheet that faced +z at the start
(`docs/surface_binding.md` 4.3). One minimum, on the lattice's side, wherever the membrane has
turned to. The default stays `z`, so the finished runs reproduce.

Checked: three new unit tests (`SurfaceBinding.TheSignedByKeyParsesAndNeedsASurface`,
`OnASheetTheNormalRuleIsTheZRule`, `PastTheEquatorTheNormalRuleStillKnowsItsSide`: a sheet and
its lattice turned 150 degrees keep their energy, a monomer mirrored through the membrane pays
`(k/2)(d + l)^2` and is pulled back with the gradient of that); a 1700-subunit fast growth of this
lattice is bit-identical under `normal` and under the plain bond (one thread,
`~/slimed_runs/gag_nerdss/signtest`), as it must be while nothing crosses. Not checked before
submitting: a run in which the rule has to stop a crossing. Job 33388622 is that run; its first
110 ms should repeat the first job's, and what it does at the strain where that one crossed
(3500 pN nm in the lattice at 1433 subunits) was the open question (answered in the next section).

## The second job to 119 ms (pulled 2026-12-03 16:45 EST, job still running)

`~/slimed_runs/gag_nerdss/cluster_1203_1650/run044_K1000_normal`: 299 frames, 1612 subunits, no
divergence, 13 h 16 min in.

- **The lattice has not gone through the membrane.** At 120 ms (1623 subunits, 130 past the point
  where the plain run crossed) every subunit is under the dome in the frames taken soon after an
  addition. The lattice energy keeps rising instead of dropping: 3630 pN nm at 1450 subunits,
  7120 at 1623. Lattice fitted radius 78 to 81 nm, dome 42 to 45 nm above the far field (36 at
  104 ms).
- **A sawtooth with the period of the additions, growing since about 104 ms.** The foot points
  are held between additions (`proteinAssemblyRebindInterval = 0`). Within one 1233-step interval
  the bonds turn away from the lattice's own normal: no bond is more than 60 degrees off within
  about 400 steps of an addition, 100 to 460 of 1600 are beyond 700 steps, and some tens are past
  90 degrees. The subunit-to-foot offset along the lattice surface reaches 7 to 10 nm, at the rim
  and at times in a patch at the apex. The next addition re-finds every foot point and the count
  returns to zero. The same pattern is in the plain run's frames before its crossing (the two runs
  are identical until then), so the swing on held foot points is the likely trigger of that
  crossing; frame 275 (110.0 ms), where the plain run went through, has 51 bonds past 90 degrees
  here.
- **Since 113 ms the bond energy spikes** in frames late in an interval: 6600 to 7400 pN nm
  against 850 to 1150 in the frames between, with `max_bond_stretch` 13 to 18 nm, i.e. about ten
  bonds counted as on the far side and charged `(k/2)(d + l)^2`. The membrane's highest point
  moves by 3 to 6 nm between consecutive frames (48.3, 52.5, 51.7, 54.7, 51.7 nm).
- So the one-sided rule does what it was written for, but **the frames after about 104 ms carry
  an artefact of the held foot points**, larger with every hundred subunits. Not tried: re-finding
  the foot points every 100 to 200 steps (`proteinAssemblyRebindInterval`), which the 400-step
  figure above suggests would keep the bonds near the normal at about 1 % of the cost of
  re-binding every step.

How the job ended (read 2026-12-04 12:50 EST, frames not pulled): the spikes become permanent.
From about 134 ms (1806 subunits) every logged row has `E_bond` at 20 000 to 90 000 pN nm and
`max_bond_stretch` 15 to 19 nm, the lattice energy climbs from 9500 to 64 000 pN nm, and the
total energy passes the divergence threshold at iteration 3 147 346 (188.8 ms, 2553 subunits).
The implicit lattice step was cut at `proteinAssemblyImplicitMaxStep` in 815 460 of 3 147 347
steps.

The whole trajectory (pulled 2026-12-04 into `~/slimed_runs/gag_nerdss/cluster_1204_final`, with
`EnergyForce_tail.csv`, the last 700 rows of `EnergyForce.csv`, and `inputvertex_final.csv`):

- `figures/run044_K1000_normal_full189ms_{sideview,topdown,animation}.gif`: all 473 frames, every
  fifth one;
- `figures/run044_K1000_normal_divergence_{sideview,topdown,animation}.gif`: the last 33 frames
  (176.0 to 188.8 ms), every one, at 4 frames a second (`FIRST=440 FPS=4 make_gifs.sh ...`);
- the same six with the whole 300 nm sheet in view, `..._full189ms_fullbox_...` and
  `..._divergence_fullbox_...` (`CROP=160 WINDOW=178 MARKER=0.12 make_gifs.sh ...`; the wavy
  left and right edges are the staggered rows of the mesh);
- `figures/run044_K1000_normal_divergence_report.png` (`divergence_report.py <run> --crossed-ms
  110`): the energies, the share of bonds turned more than 90 degrees from their subunit's
  normal and the lattice's fitted radius over the run, then the end.

What they show. At 110 ms, where the plain run went through, this lattice's fitted radius drops
from 85 to 78 nm in one frame and the first bonds turn past 90 degrees; their share grows to 10 to
20 % of the bonds by 150 ms. In the close-up the dome already has a crease through it at 176 ms,
with part of the lattice above the membrane's cut and part below it. In the last four frames the
lattice's fitted radius goes from 76 to 60 nm and the dome folds along the crease into a ridge
(height at the lattice's centre 39, 30, 28, 7 nm). The mesh is still intact in the last saved
frame (edges 13 to 37 nm). The blow-up is 522 steps later and takes three steps: the bending
energy rises fivefold, the mean force goes from 18 to 1836 pN, and in the state the driver wrote
96 of the 304 vertices have moved more than 5 nm, the furthest 1390 nm.

Job 33396388 (`run044_K1000_normal_rebind100`, `cluster.sh push ... --rebind 100`, same binary)
is the test of the reading above. Its first rows differ from the earlier runs' from the first
frame, as they must with the foot points moving; 3.4 ms a step at the start.

## The periodic, fluid run (2026-12-04): `run044_p400_flip_Kth10000`

Asked for: periodic with the adaptive box on a 400 nm tile, foot points re-found every 100 steps,
in-plane dynamics with edge flips, `gagKsigma = 1000` and `gagKtheta = 10000`, everything else as
before. `cluster.sh push run044_p400_flip_Kth10000 run044 --K 1000 --Ktheta 10000 --add-steps 1233
--frame-steps 6667 --rebind 100 --periodic 400 --flips`; against `run044_K1000_normal_rebind100`
the input differs in exactly these lines:

- `boundaryTypeX/Y = Periodic`, `sideX = 520`, `sideY = 519.615`: the generated sheet is the tile
  plus three image cells a side, and the tile's row count must be even, so the tile is
  400 x 415.7 nm (480 free vertices, 960 faces that carry energy);
- `meanHeightPinned = true` in place of `fixedBoundaryRings`: nothing else holds a doubly periodic
  sheet in z;
- `elasticBoxEnabled = true`, `elasticBoxTension = 0`, isotropic, thermal, vertex-gas term on,
  the code's default mobility (0.001 nm/(pN us), a relaxation rate of 0.5 per us at the sheet's
  modulus);
- `edgeFlipEnabled = true`, valences 4 to 8, **`edgeFlipAttemptRate = 0.05`** per edge per us;
- `gagKtheta = 10000` (`gagKphi` and `gagKomega` stay at 1000 with `gagKsigma`).

Choices that were not given and are mine: the tension target (0), the mean-height pin, and the
flip rate. The earlier assembly runs with flips used 0.5 per edge per us over 150 us. Here the
flip sweep is serial and at 0.5 it is 80 % of the step (local 8000-step tests on an M5, 4
threads: 53 ms a step at 0.5, 24 ms at 0.05, 35 against 3.4 attempts a step), which would stop a
36 h job near 1000 subunits. At 0.05 with the measured 26 % acceptance an edge flips about once
every 80 us, the interval between two subunits.

Local tests (`~/slimed_runs/gag_nerdss/periodic_smoke/{smoke,smoke_nu005}`, one subunit every 20
steps, 400 subunits): no divergence, bonds 8.3 to 10.5 nm and all within 26 degrees of their
subunit's normal, box area -1 %, mean frame tension 0.007 pN/nm.

First check, 25 min in (2026-12-04 14:02 EST, 55 subunits, 4.0 ms): 22.5 ms a step on `sr07`
(4 threads); 2.6 flip attempts a step, 25.8 % accepted (44 430 of 172 088, about 30 accepted
flips an edge already); box scale 0.9968 (area -0.6 %), no clipped box step; bonds 8.6 to 9.6 nm,
largest tilt 13 degrees; free vertices at z 2.7 to 19.6 nm around the pinned mean of 10.0, the
thermal roughness of a tensionless 400 nm tile. The lattice solver takes 109 iterations a step
against 39 at `gagKtheta = 1000` with the same 49 subunits, and it is serial, so the lattice
part of the step should cost about 2.8 times the earlier runs' 0.023 ms a subunit. With that,
the 35.5 h stop falls near 1400 to 1500 subunits (about 105 to 110 ms): an estimate, to be
checked against `timing.txt` once a few hundred subunits are in.

`cluster.sh frames` now also brings `inputbox.csv`, `inputmesh_{vertices,faces}.csv` and the
`inputface_<iteration>.csv` of the frames. The animation scripts have not been run on a
periodic, flipping run of this kind yet (copy faces of the image band must not be drawn).

`cluster.sh build` built the tree as it stood (uncommitted, `src.rev` on the cluster) into
`bin/slimed_nerdss_lattice`; the binary of the first job is kept beside it as
`slimed_nerdss_lattice.f13601bd`.

## How the two jobs ended (pulled 2026-12-07 to `~/slimed_runs/gag_nerdss/cluster_1207_final`)

| time (ms) | subunits | held foot points: E_lattice, E_bond, bonds over 60°, lattice R | re-bound every 100 steps: the same | periodic fluid tile, Ktheta 1e4: the same |
|---|---|---|---|---|
| 50 | 676 | 212, 117, 0 %, 75 nm | 235, 111, 0 %, 75 nm | 55, 163, 0 %, 67 nm |
| 100 | 1352 | 2988, 449, 0.1 %, 81 nm | 3231, 422, 0 %, 82 nm | 80, 168, 0 %, 66 nm |
| 110 | 1487 | 4563, 582, 20 %, 78 nm | 6048, 597, 0 %, 82 nm | (stopped at 104.8 ms) |
| 140 | 1893 | 12 203, 20 130, 23 %, 81 nm | 16 512, 1618, 0 %, 85 nm | |
| 160 | 2163 | 24 403, 59 627, 34 %, 78 nm | 36 145, 6343, 0.4 %, 76 nm | |
| 180 | 2434 | 41 588, 64 012, 35 %, 79 nm | 53 978, 12 615, 7 %, 79 nm | |

Energies in pN nm, one frame each; lattice R is the sphere fitted to the subunits (built 65 nm).

**`run044_K1000_normal_rebind100` (job 33396388)** diverged at iteration 3 090 908 (185.5 ms,
2507 subunits), 3.3 ms before the held-foot-point run did. Re-binding removes the sawtooth: no
bond is past 60° before 150 ms, where the held run has 20 % at 110 ms, and `max_bond_stretch`
stays under 5 nm until 148 ms (113 ms before). It does not remove the cause. The lattice energy
climbs the same way in both runs, and the membrane's area energy goes from 55 pN nm at 60 ms to
16 000 at 180 ms: the clamped sheet has no area to give, the lattice is held at 76 to 85 nm
instead of 65. From about 162 ms each re-binding itself raises the bond energy by 5000 to 6600
pN nm in one step against a median of 7300 (under 13 % of it up to 150 ms): the mesh under the
dome is folded by then (last frame of `figures/run044_K1000_normal_rebind100_divergence_report.png`)
and the closest point jumps. The last 3000 steps show that 100-step sawtooth in the bond and
area energies, then the blow-up in three steps.

**`run044_p400_flip_Kth10000` (job 33397561)** ran to the 35.5 h stop: 1417 subunits, 104.8 ms,
262 frames, 22.5 ms a step at the start as estimated. Lattice radius 65 to 66 nm from 60 ms on,
lattice energy 43 to 80 pN nm (3000 on the clamped sheet at the same size), bond energy 150 to
200, no bond past 60° in any frame, `max_bond_stretch` 0.7 to 1.5 nm. The box gave the area:
scale 1 -> 0.958 (400.0 x 415.7 -> 383.0 x 398.1 nm, frame area -8.3 %), membrane area constant
within 0.02 %, tension in the last quarter 0.009 +- 0.010 pN/nm, no clipped box step. Mesh on
the faces that carry energy: edges 13.4 to 35.3 nm, free-vertex valences 4 to 8 (26, 118, 200,
102, 34 at the end). Membrane z -14 to 83 nm around the pinned mean of 10. Three settings
differ from the clamped runs at once (box, flips, Ktheta), so this run does not say which one
keeps the lattice at its built radius; the constant membrane area against the clamped run's
area energy points at the box. No `EnergyForce.csv` in this run's folder.

`divergence_report.py`: the legend of the last-steps panel moved off the curves and the final
mesh panel now takes its range from the data.

## Animations of the periodic, fluid run (2026-12-07)

`figures/run044_p400_flip_Kth10000_105ms_{sideview,topdown,animation}.gif` (the usual 110 nm
window) and `..._105ms_fullbox_{...}.gif` (the whole box, `CROP=200 WINDOW=222 MARKER=0.1`),
88 frames each over the 262 saved ones, with the last frame of each as `_last.png`.

What the scripts needed for a periodic, flipping sheet (`protein_assembly_limit_surface.py`,
`protein_assembly_styled_gifs.py`, `protein_assembly_inplane_animation.py`):
- only the faces that carry energy are drawn (copy flag 0 of `inputmesh_faces.csv`, which
  stays with the face's index through the flips: their projected area equals the box log's
  frame area in every frame checked; the stale copies have edges up to 368 nm);
- those faces are one tile with a ragged, drifting edge, so the tile is repeated by the box of
  that frame (`inputbox.csv`) to fill the window; the lattice is drawn once;
- the box is outlined (white dashes) in the maps: 400.0 x 415.7 nm shrinking to 383.0 x 398.1;
- the far field is the free vertices beyond 0.35 of the tile's side (140 nm), not the sheet's.
`make_gifs.sh` now writes 256-colour GIFs (`COLORS`): at 128 the dithering of the darkest
heights of the full-box map drew a patch of dots that read as a second cluster of monomers.
Clamped runs render as before (last frame of `run044_K1000_normal` re-rendered as a check).

## The periodic run again, at 0.12 us with the new lattice solve (2026-12-07): `run044_p400_flip_Kth10000_dt012_precond`

Job 33446251, submitted 12:30 EST. The sheet, flips, box, bond and stiffnesses of
`run044_p400_flip_Kth10000`; what differs (the `diff` of the two `input.params`):

| key | before | now | why |
|---|---|---|---|
| `timeStep` | 0.06 | 0.12 | asked for |
| `meshForceSubsteps` | 2 | 3 | wall substep at most 0.04 us (`docs/integrator_options.md` 4.2) |
| `proteinAssemblyAddInterval` | 1233 | 617 | 73.98 -> 74.04 us a subunit: held in microseconds |
| `proteinAssemblyRebindInterval` | 100 | 50 | 6 us, held in microseconds |
| `proteinAssemblyImplicitMaxStep` | 0.1 | 0.2 | in proportion to the step |
| `meshpointOutputInterval` | 6667 | 3333 | a frame every 400 us |
| `maxIterations` | 4 720 236 | 2 359 764 | the same 283 ms |
| `proteinAssemblyImplicitPreconditioner` | (plain CG) | `factor` | the lattice solve of 2026-12-04 |
| `proteinAssemblyLatticeEnergy` | (mesh) | `kernel` | the same |

    cluster.sh build      # the working tree as it stands (uncommitted), md5 08079125...; the 3 Dec
                          # binary is kept as bin/slimed_nerdss_lattice.98c12a31
    cluster.sh push run044_p400_flip_Kth10000_dt012_precond run044 --K 1000 --add-steps 617 \
        --frame-steps 3333 --rebind 50 --periodic 400 --flips --Ktheta 10000 --dt 0.12 --solver new
    cluster.sh submit run044_p400_flip_Kth10000_dt012_precond

`make_run.py` has `--dt` (substeps and the cap follow it; the intervals in steps do not),
`--max-step` and `--solver new|old`; without them it writes the earlier runs' files unchanged
(checked: the old periodic run's `input.params` comes out identical).

Local test before submitting (`~/slimed_runs/gag_nerdss/precond_dt012/smoke`, the same input
cut to 12 000 steps, `build-precond` binary, M5 with 4 threads): 18.3 ms a step with 20
subunits, 5.3 admissible flip attempts a step with 25.9 % accepted, box 398.9 x 414.5 nm, no
lattice step cut at the cap, 4 solver iterations a step (17 to 55 in the first frames of the old
run), no solve stopped at the iteration ceiling. `EnergyForce.csv` is written.

**How it ended (pulled 2026-12-10 to `~/slimed_runs/gag_nerdss/cluster_1210_final`).** Stopped
by the 35.5 h limit on 9 December at iteration 2 346 432 of 2 359 764 (281.6 ms of 283): the
lattice is complete, 3761 of 3761 subunits, from 278.4 ms on, and the membrane has closed
around it into a bud on a neck. 54.5 ms a step on average (node sr07, 4 threads). Healthy
throughout: no non-finite energy, `E_lattice` 18 to 158 pN nm, largest bond stretch 3.4 nm (at
279.6 ms; about 1 nm until the last subunits), 3.8 to 5.8 solver iterations a step. The box
shrank to 0.754 of its side (301.7 x 313.5 nm, frame area 166 280 -> 94 565 nm^2). No
checkpoint was written (the run predates the restart), so the last 1.6 ms cannot be continued.

`cluster.sh frames` brought 704 frames (to 281.2 ms). Animations, 89 frames each:
`figures/run044_p400_flip_Kth10000_dt012_precond_281ms_{sideview,topdown,animation}.gif` (the
110 nm window) and `..._281ms_fullbox_{...}.gif` (`CROP=200 WINDOW=222 MARKER=0.1`).

Two changes to the animation scripts for a bud past its equator, where the surface is no
longer a height over the plane (both leave a dome's pictures as they were):

- `protein_assembly_styled_gifs.py topdown` draws the triangles and the monomers from the
  lowest to the highest, so the top of the bud covers its underside (before, the map was a
  patchwork of both);
- the "bud height" of `protein_assembly_inplane_animation.py` reads the top sheet over the
  cluster's centre (the sheet within 5 nm of the highest point over a 10 nm disc; the three
  nearest samples when none lies within 3 nm). The plain 3 nm column read 17 nm for this bud;
  it is 183.9 nm in the last frame.

The two-panel animation's side view is to one scale for a bud
(`protein_assembly_inplane_animation.py --side-scale auto|equal|free`; auto = equal once the
run's z range is at least 0.3 of the x range, so a shallow dome keeps its stretched z). The
periodic image of the bud still enters the whole-box side view at its right edge.

The neck (horizontal cuts of the limit surface, last eight frames, 278.4 to 281.2 ms): radius
10 to 12 nm, 36 nm above the far field, under a bud of equator radius 74 nm; it was about 30 nm
at 260 ms and 22 nm at 270 ms. A ring of that radius is three 20 nm edges round, so this is
at the mesh's limit and not a resolved neck. Nothing in the model cleaves it: the mesh keeps
its topology (one connected component, V - E + F = 1 and 112 boundary edges in the first and
in the last frame).

The bud is not cut off, though the side view's cut made it look so: the neck's axis is at
(x, y) = (-58, -32) nm and its radius 10 nm, while the cut is the plane y = -1.3 through the
lattice's centroid, 30 nm away, so the cut holds the bud's circle and the sheet and nothing
between. For a bud the side view now also shows the whole limit surface projected along y
(light, behind everything), in which the neck stands under the bud's flank.

No self-avoidance acts in the model (`docs/monte_carlo_vertex_moves.md` section 11): the
tether, the altitude floor and the crease wall bound each triangle and each pair of adjacent
triangles, and nothing acts between distant parts of the surface. In this run none was needed:
in 56 frames over the whole run (every 16th and the last 12) no two fine triangles of the
limit surface that share no vertex cut through each other, and the closest approach of
surface points more than 12 fine edges apart is 28 nm in the last frame (across the neck's
base), 35 to 37 nm at 256 and 269 ms.


## From 104 ms on, started from the first periodic run's frames (2026-12-10): `run044_p400_flip_Kth10000_seed104ms`

`run044_p400_flip_Kth10000` (0.06 us, the old lattice solve) was stopped by the queue at
104.8 ms and 1417 subunits and left no checkpoint. Its files do hold the last whole frame,
iteration 1 740 087 (104.405 ms, 1412 subunits), and the driver can now start from one
(`seedStateFile`, `docs/protein_assembly.md` section 16). **This is a new trajectory from that
frame's configuration, not the continuation of the run**: the frame has the control points to
8 digits and no rotation of a subunit about its normal (fitted), so it differs from the old
run from its first step; statistically it is the same run going on.

    cluster.sh build      # the working tree as it stands (uncommitted), md5 cdb43c65...; the
                          # 7 Dec binary is kept as bin/slimed_nerdss_lattice.08079125
    cluster.sh seed run044_p400_flip_Kth10000 run044_p400_flip_Kth10000_seed104ms \
        --checkpoint-steps 30000 --set proteinAssemblyImplicitPreconditioner=factor \
        --set proteinAssemblyLatticeEnergy=kernel
    cluster.sh chain run044_p400_flip_Kth10000_seed104ms 4      # job 33461367, 11:01 EST

The input is the old run's (0.06 us, 2 wall substeps, one subunit every 1233 steps, re-bound
every 100, cap 0.1 nm, `maxIterations` 4 720 236 = 283.2 ms) with four additions: the seed
key, the two checkpoint keys, and the lattice solve of 4 December (`factor`, `kernel`), which
changes how the implicit step is solved and what a step costs, not the model. 2 980 149 steps
are left; each job stops at 35.5 h with a checkpoint and submits the next (at most 4 jobs; a
finished run writes `done.txt`).

The run's outputs start at the frame: the first rows of `inputassembly.csv`, `inputbox.csv`,
`inputproteins.csv`, `meshpointinput.csv` are iteration 1 740 087, the first row of
`EnergyForce.csv` is that iteration too. To read the whole history, take the old run's rows
before 1 740 087 and this run's from there.

Before submitting:

- seeded state against the old run's own log at the frame: `E_bond` 179.771083 (logged
  179.771081), `E_lattice` 73.97404 (73.97403), largest bond stretch 1.134865 nm (1.134865);
- a local seeded run of 13 400 steps (`~/slimed_runs/gag_nerdss/seed_dev/r044_b`, M5, 4
  threads) adds the five monomers of the old run's lost 0.4 ms at the same iterations (1853,
  1177, 452, 1611, 70) and has 1417 subunits at iteration 1 746 754, as the old run's last log
  row; 1423 at 1 753 421, `E_bond` 169, `E_lattice` 76 pN nm, largest stretch 0.95 nm;
- `runs/seedtest_chain` on Rockfish (jobs 33461351 and 33461363, `RUN_HOURS=0.05 CHAIN=1`):
  the driver got `timeout`'s SIGTERM under Slurm, wrote `run.ckpt`, the job submitted the next
  from inside itself, and that one restarted at iteration 1 744 513 and went on (1419 subunits
  when it was stopped in turn). The folder is still there (13 MB) and can be deleted.

`job.sh` now also keeps "REVERSE NORM VEC ON <face>" out of `run.log`: the 7 December binary
printed it at every step for each face normal turned once the bud overhangs (117.8 million
lines, most of that run's 2.9 GB `run.log`). The working tree no longer has the print
(`src/mesh/Vertex.cpp`), so today's binary does not write it.
