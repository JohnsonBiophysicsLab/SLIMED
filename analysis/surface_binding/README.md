# Surface-point binding of the scaffolding bond: lFace 20 benchmark (2026-11-30)

`scaffoldingBindingSite = surface` (docs/protein_assembly.md section 10) bonds each monomer to its own
closest point of the Loop limit surface instead of to its nearest control point. These scripts run and
reduce the benchmark of section 10.5: the lFace 20 production run of the implicit-assembly campaign
with only the binding changed.

| file | what |
|---|---|
| `make_runs.py` | writes `input.params` for the benchmark (`--set benchmark`: vertex, surface at K 100/1000/10000, resolutions 1 and 4, vertex and surface with edge flips) and for the 3000-step timing runs (`--set timing`); the lattice csv must be an absolute path |
| `run_local.sh` | local batch driver (renamed binary `~/slimed_runs/surface_binding/bin/slimed_surface_bind`, one thread each); launch detached from a Bash call |
| `report.py` | reduces every run (`../implicit_assembly/reduce.py`), then writes `figures/benchmark_table.md`, `benchmark.json`, `benchmark_series.png` and `binding_sites.png`; `--reference` adds the campaign's vertex-bound lFace 10 and 20 runs over the same window |

| `mesh_report.py` | section 10.6: lFace 10 against lFace 20 for both bindings (`make_runs.py --set mesh`, vertex partners from the campaign); writes `figures/mesh_table.md`, `mesh.json`, `mesh_cap_vs_stiffness.png`, `mesh_series.png` and, with `--profile`, `mesh_profile.png` / `mesh_profile.md` |
| `make_gifs.sh` | the three animations of a run (two-panel side cut + height map, 3D side view, top-down map), as `../implicit_assembly/make_gifs.sh`; `--all` renders every run of `benchmark/` and `mesh/` into `figures/gifs/` (39 GIFs, 204 MB, about 6 minutes four at a time). With the surface bond the bond lines end on each monomer's own point of the limit surface |

Mesh comparison (2026-11-30): `~/slimed_runs/surface_binding/mesh/` (four lFace 10 runs and the
second lFace 20 seed, 20 ms each, 2.5 to 3 h for the batch of five).

    python make_runs.py ~/slimed_runs/surface_binding/mesh $PWD/../../data/sample_csv/GagR50S_109.csv --set mesh
    python mesh_report.py ~/slimed_runs/surface_binding ~/slimed_runs/implicit_assembly/production_long --out figures --profile

Runs: `~/slimed_runs/surface_binding/benchmark/` (20 ms each, 10 ms for the two fluid runs) and
`~/slimed_runs/surface_binding/timing/`.

    python make_runs.py ~/slimed_runs/surface_binding/benchmark $PWD/../../data/sample_csv/GagR50S_109.csv
    (cd ~/slimed_runs/surface_binding && nohup caffeinate -i ./bin/run_local.sh $PWD/benchmark 8 > launcher.log 2>&1 &)
    python report.py ~/slimed_runs/surface_binding/benchmark --reference ~/slimed_runs/implicit_assembly/production_long --out figures
