#!/usr/bin/env python3
"""Does a factorisation of an earlier lattice state precondition the implicit step of a later one?
(docs/integrator_options.md)

    ~/anaconda3/bin/python stale_preconditioner_test.py <run dir> [--lattice DIR] [--out table.md]

<run dir> is a SLIMED assembly run on the NERDSS lattice (inputproteins.csv: per frame the position
and the outward normal of every assembled subunit). The lattice of its last frame is rebuilt here:

  1. positions from the frame; each subunit's rotation from a Kabsch fit of its reference normal and
     bond directions onto the frame's (the frame does not store the spin about the normal);
  2. that guess relaxed by a few implicit Euler steps of the lattice alone (0.06 us each), which
     removes the error of the guess in the stiff modes and leaves the large, soft deformation the run
     produced. The energy after this is printed next to the run's own E_lattice.

Then the system of one implicit step at that state, A1 = I + dt S H1 S, is solved to 1e-4 with
conjugate gradients preconditioned by an exact sparse factor of

  - the reference state (the lattice as built, at rest), as is and turned into each subunit's frame;
  - the state `lag` implicit steps earlier in the relaxation, a thermal-size jiggle (0.02 nm and
    0.01 rad per subunit at gagKtheta 1000, scaled as 1/sqrt(gagKtheta)) having been added before
    each of those steps: a factor that is a few steps old.
"""

import argparse
import csv
import os
import sys

import numpy as np
import scipy.sparse.linalg as sla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lattice_system import Lattice, cg, rodrigues, scaling, system  # noqa: E402
from lattice_solver_study import corotate, rhs_smooth, rhs_white  # noqa: E402


def last_frame(path):
    frames = {}
    with open(os.path.join(path, "inputproteins.csv")) as handle:
        reader = csv.reader(handle)
        next(reader)
        for row in reader:
            frames.setdefault(int(row[0]), []).append((int(row[1]), [float(x) for x in row[2:8]]))
    it = max(frames)
    return it, frames[it]


def kabsch_rotations(lattice, active, com, normal):
    """Rotation of every active subunit from its reference normal and bond directions."""
    n = lattice.n
    mask = np.zeros(n, bool)
    mask[active] = True
    neighbours = [[] for _ in range(n)]
    for a, c in lattice.bonds:
        if mask[a] and mask[c]:
            neighbours[a].append(c)
            neighbours[c].append(a)
    rot = np.broadcast_to(np.eye(3), (n, 3, 3)).copy()
    for i in active:
        src = [3.0 * lattice.ref[i]]
        dst = [3.0 * normal[i]]
        for j in neighbours[i]:
            src.append(lattice.com[j] - lattice.com[i])
            dst.append(com[j] - com[i])
        src, dst = np.array(src), np.array(dst)
        U, _, Vt = np.linalg.svd(dst.T @ src)
        d = np.sign(np.linalg.det(U @ Vt))
        rot[i] = U @ np.diag([1.0, 1.0, d]) @ Vt
    return rot


def gradient(lattice, com, rot, k, active, h=1e-6):
    """Generalised force (translation, rotation vector) on the active subunits, by central differences
    of the bond energies; packed 6 per active subunit."""
    which = lattice.active_bonds(active)
    b = lattice.bonds[which]
    local = -np.ones(lattice.n, int)
    local[active] = np.arange(len(active))
    g = np.zeros((len(active), 6))
    for side in (0, 1):
        idx = b[:, side]
        for d in range(6):
            e = []
            for sign in (1.0, -1.0):
                # perturb a private copy per bond: evaluate bond energies with subunit `side` moved
                cc = com[b].copy()            # (m, 2, 3)
                rr = rot[b].copy()            # (m, 2, 3, 3)
                if d < 3:
                    cc[:, side, d] += sign * h
                else:
                    step = np.zeros((len(b), 3))
                    step[:, d - 3] = sign * h
                    rr[:, side] = np.einsum("ijk,ikl->ijl", rodrigues(step), rr[:, side])
                e.append(_bond_energy_pairs(lattice, cc, rr, k, which))
            np.add.at(g[:, d], local[idx], -(e[0] - e[1]) / (2 * h))
    return g.ravel()


def _bond_energy_pairs(lattice, cc, rr, k, which):
    """Bond energies with each bond's two subunits given explicitly (m, 2, ...)."""
    from lattice_system import _angle, _dihedral
    b = lattice.bonds[which]
    c1, c2 = cc[:, 0], cc[:, 1]
    i1 = c1 + np.einsum("ijk,ik->ij", rr[:, 0], lattice.local1[which])
    i2 = c2 + np.einsum("ijk,ik->ij", rr[:, 1], lattice.local2[which])
    r1 = c1 + np.einsum("ijk,ik->ij", rr[:, 0], lattice.ref[b[:, 0]])
    r2 = c2 + np.einsum("ijk,ik->ij", rr[:, 1], lattice.ref[b[:, 1]])
    rest = tuple(r[which] for r in lattice.rest)
    d_om = _dihedral(r1, c1, c2, r2) - rest[3]
    d_om = np.arctan2(np.sin(d_om), np.cos(d_om))
    return (0.5 * k["sigma"] * (np.linalg.norm(i2 - i1, axis=1) - rest[0]) ** 2
            + 0.5 * k["theta"] * ((_angle(i1, c1, i2) - rest[1]) ** 2 + (_angle(i2, c2, i1) - rest[2]) ** 2)
            + 0.5 * k["omega"] * d_om ** 2)


def implicit_step(lattice, com, rot, k, active, dt, cap=0.1):
    """One linearly implicit Euler step of the lattice alone (as relax_implicit, no membrane)."""
    n = len(active)
    H = lattice.hessian(com, rot, k, active)
    A, s = system(H, n, dt)
    G = gradient(lattice, com, rot, k, active)
    y = sla.spsolve(A.tocsc(), dt * s * G)
    delta = (s * y).reshape(n, 6)
    scale = min(1.0, cap / max(np.abs(delta[:, :3]).max(), 1e-300))
    delta *= scale
    com = com.copy()
    rot = rot.copy()
    com[active] += delta[:, :3]
    rot[active] = np.einsum("ijk,ikl->ijl", rodrigues(delta[:, 3:]), rot[active])
    return com, rot, A


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("--lattice", default=os.path.expanduser("~/slimed_runs/gag_nerdss/lattice_run044"))
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    lines = []

    def say(text=""):
        print(text, flush=True)
        lines.append(text)

    params = {}
    with open(os.path.join(args.run, "input.params")) as handle:
        for line in handle:
            if "=" in line and not line.startswith("#"):
                key, value = line.split("=", 1)
                params[key.strip()] = value.strip()
    k = dict(sigma=float(params["gagKsigma"]), theta=float(params["gagKtheta"]), omega=float(params["gagKomega"]))
    lattice = Lattice.load(args.lattice)
    it, frame = last_frame(args.run)
    active = np.array([m for m, _ in frame])
    com = lattice.com.copy()
    normal = lattice.ref.copy()
    for m, values in frame:
        com[m] = values[:3]
        normal[m] = values[3:]
    n = len(active)
    rng = np.random.default_rng(20261204)
    eye = np.broadcast_to(np.eye(3), (lattice.n, 3, 3)).copy()

    rot = kabsch_rotations(lattice, active, com, normal)
    turn = np.degrees(np.arccos(np.clip((np.trace(rot[active], axis1=1, axis2=2) - 1) / 2, -1, 1)))
    say(f"run {os.path.basename(os.path.normpath(args.run))}, frame at iteration {it}: {n} subunits, gagKtheta {k['theta']:g}; "
        f"subunits turned {turn.mean():.0f} deg on average from the reference (up to {turn.max():.0f})")
    say(f"lattice energy of the rebuilt guess: {lattice.energy(com, rot, k, active):.0f} pN nm")
    states = []
    for step in range(8):
        com, rot, _ = implicit_step(lattice, com, rot, k, active, 0.06)
        states.append((com, rot))
        say(f"  after {step + 1} implicit steps of 0.06 us: {lattice.energy(com, rot, k, active):.1f} pN nm")
    # a few more steps with a thermal-size jiggle before each: the state the system is solved at
    history = []
    # 0.02 nm and 0.01 rad at gagKtheta = 1000 (about 1.5 kT per subunit in the stiff bond
    # coordinates, more than a lattice without noise of its own carries), scaled to the same energy
    # at another stiffness.
    amplitude = np.sqrt(1000.0 / k["theta"])
    for step in range(4):
        com = com.copy()
        com[active] += 0.02 * amplitude * rng.standard_normal((n, 3))
        rot = rot.copy()
        rot[active] = np.einsum("ijk,ikl->ijl", rodrigues(0.01 * amplitude * rng.standard_normal((n, 3))), rot[active])
        com, rot, A_before = implicit_step(lattice, com, rot, k, active, 0.06)
        history.append((com, rot))
    say(f"state solved (four jiggled steps later): {lattice.energy(com, rot, k, active):.1f} pN nm")

    H_ref = lattice.hessian(lattice.com, eye, k, active)
    H_now = lattice.hessian(com, rot, k, active)
    say("\n| dt (us) | preconditioner | iterations (white / smooth force) |")
    say("|---|---|---|")
    for dt in (0.06, 0.24, 0.96):
        A1, _ = system(H_now, n, dt)
        bw, bs = rhs_white(n, rng), rhs_smooth(lattice, active)
        opts = dict(permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        lu_ref = sla.splu(system(H_ref, n, dt)[0].tocsc(), **opts)
        rot_a = rot[active]
        cases = [("none", None),
                 ("factor of the lattice as built, as is", lu_ref.solve),
                 ("factor of the lattice as built, turned into each subunit's frame",
                  lambda r: corotate(rot_a, lu_ref.solve(corotate(rot_a, r, transpose=True))))]
        for lag in (1, 3):
            c_old, r_old = history[-1 - lag]
            lu_old = sla.splu(system(lattice.hessian(c_old, r_old, k, active), n, dt)[0].tocsc(), **opts)
            cases.append((f"factor of the state {lag} jiggled step(s) earlier", lu_old.solve))
        for label, M in cases:
            _, it_w = cg(A1, bw, 1e-4, maxiter=2000, M=M)
            _, it_s = cg(A1, bs, 1e-4, maxiter=2000, M=M)
            say(f"| {dt:g} | {label} | {it_w} / {it_s} |")
    if args.out:
        with open(args.out, "w") as handle:
            handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
