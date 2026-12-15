# What the closed-form kernel and the implicit step bought (measured, 2026-11-12)

Section 9 of `docs/protein_assembly.md` introduced two changes to the bonded assembly mode:
closed-form lattice forces in place of central differences (`proteinAssemblyLatticeForces =
analytic`) and one linearly implicit step in place of substepped Euler
(`proteinAssemblyLatticeIntegrator = implicit`). This note estimates what each is worth from
the data in hand: the 2026-11-10 benchmarks, the two 1 s production runs of section 6f, and the
first 5.9 million steps of the implicit 1 s run. Figure:
`docs/figures/protein_assembly_lattice_speedup.png` (script
`analysis/protein_assembly_speedup_figure.py`).

![step cost](figures/protein_assembly_lattice_speedup.png)

## 1. The data

All runs are the 1 s set-up: 300 nm clamped sheet, `lFace` 10 (3.4 k vertices), dt 0.02 us,
tension 0.1 pN/nm, 109-mer, 5e7 steps for 1 s.

| source | machine | lattice scheme | mobility | what it gives |
|---|---|---|---|---|
| S1v4 rigid, 1 s (section 6f) | Rockfish, 16 threads | none (rigid body) | 0.1 | 46.0 h = 3.31 ms/step |
| S1v4 bonded, 1 s (section 6f) | Rockfish, 16 threads | differences, explicit | 1e-4 | 69.8 h = 5.03 ms/step |
| benchmarks (section 9) | Mac, 8 threads, 3000 steps, complete 109-mer | all four | 1e-4, 0.1, 1.0 | the table below |
| S1v5 implicit, 1 s, in progress | Mac, 8 threads | analytic, implicit | 0.1 | ms/step and CG count against lattice size |

The implicit run was sampled every half hour (`inputassembly.csv` rows, 50 000 steps each, so a
30 min window of 300 000 steps carries a 17 % quantisation error; the two long windows below
carry 4 %). The windows during which the Mac was asleep or shared with other jobs are excluded.

| window | active monomers | ms/step | CG iterations/step |
|---|---|---|---|
| steps 0.05 M to 1.15 M | 1 to 23 | 3.27 | 45 to 59 |
| steps 0.05 M to 3.65 M | 1 to 73 | 4.17 (mean) | rising to 71 |
| steps 4.30 M to 5.55 M | 86 to 109 | 5.76 (mean) | 70.5 |
| steps 4.95 M to 5.55 M (three 30 min windows) | 99 to 109 | 6.0 each | 70.1 to 70.5 |

## 2. The run reproduces the benchmarks, and shows how the cost scales

- **With almost no lattice the step costs 3.27 ms**, the rigid benchmark (10.0 s per 3000 steps
  less 0.2 s start-up = 3.27 ms). The membrane step is the baseline and has not changed.
- **With the complete lattice it costs 6.0 ms** (5.76 over the last 1.25 M steps of growth), the
  implicit benchmark's 5.80. So the lattice costs **2.7 ms per step** at 109 monomers.
- **The CG count saturates at 70** once about 60 monomers are active, the benchmark's 70 for the
  complete lattice. The count is set by `mobility * k * dt` (120 here), not by the lattice's size:
  the condition number of `I + dt S H S` is `1 + mobility * k_max * dt` and does not grow with N.
- **The cost grows linearly with the number of monomers**, 0.025 ms per monomer per step through
  the rigid baseline. That is 70 CG iterations times one lattice force evaluation whose cost is
  proportional to the number of interactions (35 us for the complete lattice's 262): 70 x 35 us =
  2.5 ms, the 2.7 ms measured. The implicit step's cost is therefore `CG(mobility k dt) x N`, and
  nothing in it is superlinear.

## 3. The speed-ups

Per step at the complete 109-mer, Mac, 8 threads. "Lattice" is the step cost above the 3.3 ms
rigid baseline. Rows marked measured are the section 9 benchmarks or this run; the one marked
extrapolated is differences at the physical mobility, which was never run: 238 substeps of the
difference force at 2.7 ms each (3.0 ms per step less the 0.3 ms of per-step overhead that the
analytic single-substep case shows: 0.4 ms for one substep against 33 / 238 = 0.14 ms per substep).

| scheme | mobility | lattice (ms) | whole step (ms) | 1 s run on the Mac | status |
|---|---|---|---|---|---|
| differences, explicit | 1e-4 | 3.0 | 6.4 | 88 h | measured (the S1v4 bonded scheme) |
| analytic, explicit | 1e-4 | 0.4 | 3.7 | 51 h | measured |
| differences, explicit, 238 substeps | 0.1 | ~640 | ~650 | ~9000 h (a year) | extrapolated |
| analytic, explicit, 238 substeps | 0.1 | 33 | 36.3 | 500 h | measured |
| analytic, implicit | 0.1 | 2.7 | 6.0 | 81 h (projected; 3.4 days awake) | measured, this run |

Three comparisons answer "what did each change buy":

1. **The kernel alone**, same integrator and same (under-physical) mobility as the production
   run: the lattice force is **7.5 times cheaper** (3.0 to 0.4 ms), the whole step **1.7 times**
   (6.4 to 3.7 ms). Had the S1v4 bonded run used it, it would have taken about 40 h instead of 70.
2. **The implicit step alone**, analytic forces on both sides, at the physical mobility: the
   lattice is **12 times cheaper** (33 to 2.7 ms) and the whole step **6 times** (36.3 to 6.0 ms).
   This is the ratio of 238 explicit substeps to 70 CG iterations, each a force evaluation, less
   the implicit step's per-iteration overhead (the directional difference costs two evaluations'
   worth of work per iteration: 70 iterations cost what 190 substeps would).
3. **Both together**, against what the old scheme would need at the physical mobility: the
   lattice **~240 times** cheaper and the whole step **~110 times** (650 to 6 ms). That is the
   difference between a run that is not feasible (a year) and one that takes 3.4 days on a laptop.

The practical statement is the last row against the first: **the physical-mobility run now
costs what the 1000-times-under-mobile run cost** (6.0 against 6.4 ms per step on the Mac, 0.94
of it). The bonded mode is no longer the expensive one; it is 1.8 times the rigid step, and the
mobility is no longer a cost knob.

## 4. What this means for the cluster job

The S1v4 bonded run took 5.03 ms per step on 16 Rockfish threads, 1.52 times the rigid run on
the same hardware (3.31). The implicit scheme's membrane part is unchanged, so on the cluster it
should cost 3.3 ms plus the serial lattice part, 2.7 ms on an M-series core and plausibly 1.5 to
2 times that on a Xeon core (the serial kernels of this code have measured that way before):
5.5 to 8.5 ms per step, 77 to 118 h for 1 s, against the partition's 72 h limit. This is why the
queued job's pre-flight times both mobilities and falls back to 0.01 unless 0.1 projects under
66 h: at 0.01 the CG count scales as the square root of `mobility * k * dt` (70 at 0.1, 198 at
1.0, so about 22 at 0.01) and the lattice costs about 0.9 ms per step, 58 h. The Mac run at 0.1
continues meanwhile and will finish in about 3.4 days of awake time if it is not shared.

## 5. Caveats

- The full-lattice rate rests on three clean 30 min windows (quantisation 17 % each, all three
  reading 6.0) and one 1.25 M-step window at 5.76 ms; the benchmark's 5.80 is the better number
  and the run confirms it rather than refines it.
- The extrapolated row is an estimate of a scheme nobody would run; the factor 110 says the old
  scheme could not reach the physical mobility, not that a 110-times-faster code was written.
  The measured factors are 1.7 (kernel), 6 (implicit step) and 0.94 (new physical against old
  under-mobile).
- All ratios are on the Mac at 8 threads. The membrane part is parallel and the lattice part is
  serial, so the ratios shift with the core count and the core: more threads make the lattice a
  larger share, a slower core makes it larger still.
- The implicit step's cost is not constant in the mobility: 6.4 ms of lattice per step at
  mobility 1.0 (198 CG iterations). The rigid-plus-internal split of section 9 would remove that
  dependence; it is not done.
