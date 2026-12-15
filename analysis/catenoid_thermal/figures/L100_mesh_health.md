Tail = last 20% of each run's frames; mean ± frame-to-frame std.

| case | membrane | N | bud (nm) | lift (nm) | sagitta (nm) | drift (nm) | E_bond (kT) | max stretch (nm) | bond tilt (deg) | bond xy (nm) | d_xy sheet / footprint (nm) | n_foot | edge/lFace | min alt (nm) | edges (nm) | flips acc/att | edges kept | valence 6 | rebind |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| thermal | in-plane, edges fixed | 109/109 | 5.29 ± 0.39 | 2.83 ± 0.39 | 5.77 ± 0.00 | 16.45 ± 3.13 | 24.7 | 1.68 | 18.9 ± 0.8 | 2.87 ± 0.12 | 2.24 / 2.37 | 1.04 ± 0.03 | 1.06 ± 0.01 | 1.44 | 2.92-9.10 | - | 1.00 | 1.00 | 0.58 |
| minimized | in-plane, edges fixed | 109/109 | 7.48 ± 0.00 | 5.52 ± 0.01 | 5.77 ± 0.00 | 0.36 ± 0.00 | 1739783.4 | 0.29 | 17.4 ± 0.4 | 2.64 ± 0.06 | 2.10 / 2.12 | 0.97 ± 0.00 | 1.17 ± 0.00 | 2.00 | 3.50-8.75 | - | 1.00 | 1.00 | 0.18 |

Notes (2026-11-05). Rows: `thermal` = L100_T1_K250_s1, `minimized` = L100_T0_K250 (prescribed in-plane
setting, 100 nm clamped sheet), measured by `analysis/protein_assembly_inplane_compare.py` over the last
20 % of the frames with no selection on lateral drift, so the thermal bud height here includes frames
where the lattice sits against the clamp. `lift` is the rise since the seed was placed (the seed starts
one bond length below the sheet), not the height above the clamp plane. The script divides E_bond by
the run's own KBT, which the minimized run scales by 1e-6: its bond energy is 7.25 pN nm = 1.74 kT at
KBT = 4.17. Final frame of the minimized run: 247 of the 996 free edges lie on the lower tether wall
(3.50 nm = 0.7 lFace) and 22 on the upper one (8.75 nm); the thermal run has 91 edges below 3.6 nm.
