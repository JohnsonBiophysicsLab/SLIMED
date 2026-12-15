# Lattice sweep: three lattices x three stiffnesses at lFace 20 (2026-12-01)

docs/protein_assembly.md section 11. The 300 nm clamped sheet at lFace 20 with the surface bond
(the default since 2026-12-01), one Rockfish job for each of (36 h on `shared`: 72 h was asked for, but `emr` and the `extended` QOS are not open to the account and `parallel` is gone)

| lattice | file | monomers |
|---|---|---|
| `crack156` | `~/Downloads/mc_mesh_a30_b30_cracked_to_boundary.json` via `../cracked_lattice/prepare_lattice.py` | 156 |
| `gag392` | `data/csv/GagR50_392.csv` | 392 |
| `gag796` | `data/csv/GagR50_796.csv` | 796 |

and gagK* = 100, 1000, 10000.

| file | what |
|---|---|
| `make_runs.py` | the nine `input.params` (`--set sweep`, 200 ms nominal) and their fast-growth smoke copies (`--set smoke`); the lattice directory is given as the run will see it |
| `job.sh` | one run per Slurm job (`shared`, 4 cpus, 36 h): pre-flight timing of the complete lattice, `maxIterations` cut to fit 33 h, heartbeat |
| `cluster.sh` | `check`, `build`, `push`, `smoke`, `submit`, `status`, `pull` through `~/.ssh/rockfish.sock` |

Cluster tree: `/scratch4/mjohn218/yying7/slimed_lattice_sweep/{SLIMED,build,bin,lattices,runs,smoke}`.
Local smoke and diagnostic runs: `~/slimed_runs/lattice_sweep/`.

    ssh -M -S ~/.ssh/rockfish.sock -o ControlPersist=72h yying7@login.rockfish.jhu.edu   # by hand
    ./cluster.sh build && ./cluster.sh push && ./cluster.sh smoke
    ./cluster.sh status          # the smoke job's table, then
    ./cluster.sh submit
