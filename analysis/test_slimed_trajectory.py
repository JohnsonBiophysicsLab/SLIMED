"""Self-tests for slimed_trajectory, on a small CSV run made up here.

Run with ``python analysis/test_slimed_trajectory.py``. Needs numpy, and
scipy for the one test of a file without the surface. That the driver's own
binary file exports to the driver's own CSV files is checked by running it
(docs/binary_trajectory.md); here it is the reader against the packer.
"""

import contextlib
import filecmp
import io
import os
import shutil
import sys
import tempfile

import numpy as np

import slimed_trajectory as st
from membrane_fluid_surface import Connectivity, limit_mask_matrix

FAILURES = []


def check(name, ok, detail=""):
    print(f"  {'PASS' if ok else 'FAIL'}  {name}{'  -- ' + detail if detail else ''}")
    if not ok:
        FAILURES.append(name)


def raises(error, function, *args, **kwargs):
    try:
        function(*args, **kwargs)
    except error:
        return True
    return False


N, EVERY, FRAMES = 7, 50, 4
FACES = np.array([[0, k, k % 6 + 1] for k in range(1, 7)])  # a hexagon: vertex 0 inside, 1..6 its rim


def write_run(directory):
    """Four frames of a hexagon, the faces listed anew in the third, the lattice growing."""
    rng = np.random.default_rng(1)
    path = lambda name: os.path.join(directory, name)
    angle = np.arange(6) * np.pi / 3
    flat = np.vstack([np.zeros(3), np.column_stack([200 * np.cos(angle), 200 * np.sin(angle), np.zeros(6)])])
    with open(path("input.params"), "w") as out:
        out.write("timeStep = 0.12   # us\nmeshpointOutputInterval = %d\n" % EVERY)
    np.savetxt(path("inputface.csv"), FACES, fmt="%d", delimiter=",")
    np.savetxt(path("inputface_0.csv"), FACES, fmt="%d", delimiter=",")
    np.savetxt(path("inputface_100.csv"), np.roll(FACES, 1, axis=1), fmt="%d", delimiter=",")
    limit = limit_mask_matrix(Connectivity(FACES, N))
    with open(path("meshpointinput.csv"), "w") as mesh, open(path("surfacepointinput.csv"), "w") as surface, \
            open(path("inputproteins.csv"), "w") as proteins:
        proteins.write("iteration,monomer,x,y,z,nx,ny,nz,vertex,added_at\n")
        for k in range(FRAMES):
            points = flat + rng.normal(size=(N, 3))
            mesh.write("".join("%.8g," % x for x in points.ravel()) + "\n")
            surface.write("".join("%.8g," % x for x in (limit @ points).ravel()) + "\n")
            for m in range(k + 1):
                proteins.write(("%d,%d," + "%.10g," * 6 + "%d,%d\n")
                               % (k * EVERY, 10 - m, *rng.normal(size=6), m % N, m * EVERY))
    with open(path("EnergyForce.csv"), "w") as out:
        out.write("E_Curvature, E_Area, E_Regularization, E_HarmonicBond, E_GagScaffolding, "
                  "E_IdealizedProteinLattice, E_Total ((pN.nm)), Mean Force (pN)\n")
        for _ in range((FRAMES - 1) * EVERY + 1):
            out.write(", ".join("%.6g" % x for x in rng.normal(size=8) * 1e3) + "\n")


def main():
    directory = tempfile.mkdtemp(prefix="slimed_trajectory_")
    run = os.path.join(directory, "run")
    os.mkdir(run)
    write_run(run)
    names = sorted(os.listdir(run))
    try:
        print("double precision: the CSV files come back byte for byte")
        exact, before, after = st.pack_csv(run, os.path.join(directory, "trajectoryinput.sltrj"), double=True)
        out = os.path.join(directory, "out")
        with st.Trajectory(exact) as t:
            written = st.export_csv(t, out)
            check("every file but the parameters and the starting faces",
                  sorted(written) == [n for n in names if n not in ("input.params", "inputface.csv")])
            check("byte for byte", all(filecmp.cmp(os.path.join(run, n), os.path.join(out, n), False)
                                       for n in written))
            check("an export does not overwrite", raises(FileExistsError, st.export_csv, t, out))
        check("the run directory is as it was", sorted(os.listdir(run)) == names)
        check("a pack does not overwrite", raises(FileExistsError, st.pack_csv, run, exact))

        print("single precision and the reader")
        single, _, _ = st.pack_csv(run)
        with st.Trajectory(run) as t:
            text = np.loadtxt(os.path.join(run, "meshpointinput.csv"), delimiter=",", usecols=range(3 * N))
            mesh = t.array("mesh")
            check("the control points to float32",
                  mesh.shape == (FRAMES, N, 3) and np.abs(mesh.reshape(FRAMES, -1) - text).max() < 2e-5)
            check("iterations", t.iterations.tolist() == [0, 50, 100, 150])
            check("faces are those of the last frame that has them",
                  [(t.faces(k) == FACES).all() for k in (0, 1, 2, 3, -1)] == [True, True, False, False, False]
                  and sorted(t.face_frames()) == [0, 100])
            check("the lattice grows", [len(t.proteins(k)["protein_monomer"]) for k in range(FRAMES)] == [1, 2, 3, 4])
            check("energies of every step", t.energies().shape == (151, 8))
            stored = t.surface(-1)
        os.remove(single)

        print("a file without the surface")
        single, _, _ = st.pack_csv(run, surface=False)
        with st.Trajectory(single) as t:
            check("not stored", "surface" not in t.frame(0))
            check("evaluated from the control points", np.abs(t.surface(-1) - stored).max() < 5e-5)

        print("a run that was killed, and a damaged file")
        with open(single, "rb") as handle:
            whole = handle.read()
        with open(single, "wb") as handle:
            handle.write(whole[:-10])
        with st.Trajectory(single) as t:
            check("the unfinished chunk is left out", t.truncated and len(t) == FRAMES and len(t.energies()) == 0)
        with open(single, "wb") as handle:
            handle.write(whole[:400] + bytes([whole[400] ^ 1]) + whole[401:])
        check("a changed byte is noticed",
              raises(ValueError, lambda: [st.Trajectory(single).frame(k) for k in range(FRAMES)]))
        os.remove(single)
        with open(os.path.join(run, "meshpointinput.csv"), "a") as out_file:
            out_file.write("1.0,2.0,")  # half a line
        st.pack_csv(run)
        with st.Trajectory(run) as t:
            check("half a line of text is not a frame", len(t) == FRAMES)

        with contextlib.redirect_stdout(io.StringIO()) as printed:
            st.main(["info", run])
        check("info", "4 frames" in printed.getvalue() and "151 rows" in printed.getvalue())
    finally:
        shutil.rmtree(directory)
    print("%d failure(s)" % len(FAILURES))
    return 1 if FAILURES else 0


if __name__ == "__main__":
    sys.exit(main())
