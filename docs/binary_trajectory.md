# The binary trajectory (`trajectoryFormat`)

**Status:** implemented 2026-12-15 for `run_dynamics_flat`. Off by default; with it off every
output is byte-identical to before. The minimizer (`run_flat`) does not read the keys.
**Code:** `include/io/Trajectory_file.hpp`, `src/io/Trajectory_file.cpp`, the driver's
`BinaryTrajectory`; reader and converter `analysis/slimed_trajectory.py`.

## Why

On 2026-12-15 `~/slimed_runs` held 68 GB, nearly all of it text of the dynamics driver:

| files | size (GB) |
|---|---|
| `meshpoint<prefix>.csv` | 19.5 |
| `surfacepoint<prefix>.csv` | 19.4 |
| `EnergyForce.csv` (one row per *step*) | 15.3 |
| `run.log` | 3.2 |
| `<prefix>face_<n>.csv` | 2.9, in 213 000 files |
| `vertexforce`, `faceenergy` (`localOutput`) | 5.1 |
| `<prefix>proteins.csv` | 2.6 |
| `<prefix>EdgeFlips.csv` | 1.6 |

## Keys

| key | values | default | |
|---|---|---|---|
| `trajectoryFormat` | `csv`, `binary`, `both` | `csv` | `binary` writes `trajectory<prefix>.sltrj` in place of the files below |
| `trajectoryPrecision` | `single`, `double` | `single` | float32 has a relative error of 6e-8, the same as the eight digits of the text frames; `double` is exact |
| `trajectorySurfaceOutput` | `true`, `false` | `true` | whether the binary frames hold the limit surface beside the control points |

In the file: `meshpoint`, `surfacepoint`, `faceenergy` and `vertexforce<prefix>.csv`,
`<prefix>face_<n>.csv`, `<prefix>proteins.csv`, and every row of `EnergyForce.csv`. Frames are
written at `meshpointOutputInterval`, as before. Still text: the starting and final meshes, the
box, assembly, bead and lipid logs, `lipidface<prefix>.csv`, `<prefix>EdgeFlips.csv`, and what
the program prints.

**`trajectorySurfaceOutput = false`** about halves a run that is mostly membrane; the reader's
`surface(k)` then evaluates the limit positions of the control points. That is the stored surface
to 1e-6 nm on the free vertices of a clamped sheet. It is *not* the stored surface with periodic
images or the elastic box. The driver writes the surface as the Brownian step left it, before
the images are copied and the box is rescaled, so in the existing runs checked the two differ by a
median of 1e-4 to 3e-2 nm and by up to about 10 nm on single vertices. The evaluated one is the limit
surface of the frame's control points. Leave the key on where the stored one is wanted.

## Reading

```python
from slimed_trajectory import Trajectory
t = Trajectory("run_dir")
t.iterations                  # iteration of every frame
t.mesh(k), t.surface(k)       # (vertices, 3)
t.faces(k)                    # the triangles in force at frame k
t.proteins(k)                 # {"protein_position": ..., ...}, one row per subunit
t.array("mesh")               # every frame at once
t.energies()                  # every step
```

```bash
python analysis/slimed_trajectory.py info RUN
```

Scripts that read the CSV files work on an export of them, which is byte-identical to what the run
would have written when the file is in double precision:

```bash
python analysis/slimed_trajectory.py export RUN --out DIR
```

A run already written as CSV is converted with `pack`. It reads the result back and compares every
number with the text before it gives the file its name, and it deletes nothing:

```bash
python analysis/slimed_trajectory.py pack RUN
```

## Size and speed

Existing runs, packed in single precision with the surface (CSV size is that of the files replaced):

| run | CSV (MB) | `.sltrj` (MB) | ratio |
|---|---|---|---|
| fluid 400 nm tile, elastic box, 3761-subunit lattice, 704 frames (no `surfacepoint` on disk) | 290 | 73.0 | 4.0 |
| clamped sheet, 109-subunit lattice, 50 million steps (3.26 GB of `EnergyForce.csv`) | 3322 | 1002 | 3.3 |
| clamped lFace 10 sheet with lattice and `localOutput` | 525 | 162 | 3.2 |
| fluid sheet, bead, elastic box, `localOutput` | 153 | 45.8 | 3.3 |
| vesicle, 12 001 frames | 385 | 124 | 3.1 |
| the same with `--no-surface` (385 MB with the surface) | 200 | 64.5 | 3.1 |
| flat tile, elastic box, 2001 frames | 105 | 27.3 | 3.8 |
| 100 nm periodic sheet, 60 001 frames | 1574 | 198 | 8.0 |

What is left is mostly thermal noise in the last digits. Rounding the positions to 1.2e-4 nm before
storing them would gain another 5 % (lattice run) to 37 % (the 60 001-frame sheet), and is not done.
`gzip` on the two control-point files tried gives 2.2 (vesicle) and 4.5 (periodic sheet).
For anything larger the interval is the lever: `meshpointOutputInterval` for the frames;
`EnergyForce.csv` has one row per step whatever the interval.

Writing a frame on every one of 4000 steps of the 525-vertex sheet added 1.3 s to a 10.8 s run,
against 3.2 s for the text (one thread, M-series Mac, mean of two runs). Reading all control points
of the vesicle run takes 0.6 s against 1.5 s.

## The file

Little-endian. `"SLMTRAJ\n"`, u32 version (1), u32 `0x01020304`, then chunks, each

    u32 "SLCK" | u32 kind | i64 iteration | u64 payload bytes | u32 crc32(payload) | u32 crc32(header so far) | payload

The kind is 1 for metadata (`key = value` lines), 2 for a frame, 3 for energy rows. A payload is a
u32 count and that many named arrays with their type (`f` `d` `i` `b`), codec, shape and bytes, so
an array can be added without a new version. Arrays are stored component after component; codec 1
shuffles the bytes and compresses them with zlib. Without zlib at build time (CMake says which) the
file is written uncompressed, and reads the same.

| array | shape | |
|---|---|---|
| `mesh`, `surface` | vertices x 3 | nm |
| `faces` | faces x 3 | in the first frame, then only in a frame whose connectivity changed |
| `face_energy` | faces x 4 | `localOutput`: bending, mesh-term energy, mean curvature, area |
| `vertex_force` | vertices x 12 | `localOutput`: bending, area, mesh-term, bead force |
| `protein_monomer`, `_added_at`, `_vertex` | subunits x 1 | |
| `protein_position`, `_normal` | subunits x 3 | |
| `protein_face`, `_corners`, `_barycentric`, `_bound_point` | subunits x 1, 3, 3, 3 | surface bond only |
| `energy` | steps x 8 | the columns of `EnergyForce.csv`, named in the metadata |

**Stopped runs.** Chunks are appended whole and flushed, so a run in progress can be read, and a
killed one loses at most the chunk it was writing; the readers leave that out and refuse damage
anywhere else. A restart from a checkpoint cuts the file back to the recorded length and goes on,
as with the text files. At one thread the frames and energies are those of the uninterrupted run;
how the energy rows are divided into chunks is not. The format cannot be changed between a run and
its restart. If the disk fills up the run stops with an error, because what followed a half-written
chunk could not be read.

## Checks

- `tests/test_trajectory_file.cpp`: round trip, infinities and NaN, truncation, damage.
- `tests/test_run_drivers.cpp`: every number of a fluid run's text files against the binary one.
- `tests/test_dynamics_checkpoint.cpp`: six restarts, and a kill inside a frame, against the whole run.
- `analysis/test_slimed_trajectory.py`: pack and export.
- Four short runs at one thread (the fluid tile with lattice, box and flips; a bead with box and
  flips; a frozen periodic sheet; a fluid sheet with lipid flow), all with `localOutput`: the text
  output is byte-identical to that of the commit before this change, and so is the export of the
  double-precision binary run, in all 131 files.
