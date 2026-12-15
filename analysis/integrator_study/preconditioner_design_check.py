#!/usr/bin/env python3
"""Design check for the C++ preconditioner of relax_implicit (docs/integrator_options.md, 4.1).

    ~/anaconda3/bin/python preconditioner_design_check.py <run dir> [--out table.md]

On the lattice of a run's last frame (rebuilt as in stale_preconditioner_test.py):

  1. is A = I + dt S H S positive definite with the full (symmetrised) bond Hessians, so that a
     Cholesky factorisation exists?  Smallest eigenvalue of the bond blocks and of A.
  2. conjugate-gradient iterations to 1e-4 when the factor is built from bond blocks whose
     negative eigenvalues are clipped to zero (always positive definite), at the same state and
     at a state three jiggled steps earlier.
"""

import argparse
import os
import sys

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lattice_system import Lattice, cg, rodrigues, system  # noqa: E402
from lattice_solver_study import rhs_smooth, rhs_white  # noqa: E402
from stale_preconditioner_test import implicit_step, kabsch_rotations, last_frame  # noqa: E402


def assemble(lattice, Hb, active, which):
    local = -np.ones(lattice.n, int)
    local[active] = np.arange(len(active))
    b = local[lattice.bonds[which]]
    dof = np.concatenate([6 * b[:, :1] + np.arange(6), 6 * b[:, 1:] + np.arange(6)], axis=1)
    rows = np.repeat(dof[:, :, None], 12, axis=2).ravel()
    cols = np.repeat(dof[:, None, :], 12, axis=1).ravel()
    n = 6 * len(active)
    return sp.csr_matrix((Hb.ravel(), (rows, cols)), shape=(n, n))


def clipped(Hb):
    Hs = 0.5 * (Hb + np.swapaxes(Hb, 1, 2))
    w, v = np.linalg.eigh(Hs)
    return np.einsum("bik,bk,bjk->bij", v, np.clip(w, 0.0, None), v), w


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
    rot = kabsch_rotations(lattice, active, com, normal)
    for _ in range(8):
        com, rot, _ = implicit_step(lattice, com, rot, k, active, 0.06)
    amplitude = np.sqrt(1000.0 / k["theta"])
    history = []
    for _ in range(4):
        com = com.copy()
        com[active] += 0.02 * amplitude * rng.standard_normal((n, 3))
        rot = rot.copy()
        rot[active] = np.einsum("ijk,ikl->ijl", rodrigues(0.01 * amplitude * rng.standard_normal((n, 3))), rot[active])
        com, rot, _ = implicit_step(lattice, com, rot, k, active, 0.06)
        history.append((com, rot))
    which = lattice.active_bonds(active)
    say(f"run {os.path.basename(os.path.normpath(args.run))}: {n} subunits, {len(which)} bonds, gagKtheta {k['theta']:g}, "
        f"lattice energy {lattice.energy(com, rot, k, active):.0f} pN nm")
    Hb = lattice.bond_hessians(com, rot, k, which)
    Hc, w = clipped(Hb)
    say(f"bond blocks: smallest eigenvalue {w.min():.3g}, largest {w.max():.3g}; "
        f"{(w.min(axis=1) < -1e-6 * w.max()).sum()} of {len(which)} blocks have a negative eigenvalue below -1e-6 of the largest")
    c_old, r_old = history[0]
    Hc_old, _ = clipped(lattice.bond_hessians(c_old, r_old, k, which))
    say("\n| dt (us) | smallest eigenvalue of A (full blocks) | Cholesky of A exists | CG none | clipped factor, same state | clipped factor, 3 steps earlier |")
    say("|---|---|---|---|---|---|")
    for dt in (0.06, 0.24, 0.96):
        H = assemble(lattice, 0.5 * (Hb + np.swapaxes(Hb, 1, 2)), active, which)
        A, _ = system(H, n, dt)
        lowest = np.linalg.eigvalsh(A.toarray())[0]
        try:
            np.linalg.cholesky(A.toarray())
            exists = "yes"
        except np.linalg.LinAlgError:
            exists = "NO"
        row = [f"{dt:g}", f"{lowest:.4f}", exists]
        bw, bs = rhs_white(n, rng), rhs_smooth(lattice, active)
        opts = dict(permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        for blocks in (None, Hc, Hc_old):
            M = None
            if blocks is not None:
                M = sla.splu(system(assemble(lattice, blocks, active, which), n, dt)[0].tocsc(), **opts).solve
            _, iw = cg(A, bw, 1e-4, maxiter=2000, M=M)
            _, is_ = cg(A, bs, 1e-4, maxiter=2000, M=M)
            row.append(f"{iw} / {is_}")
        say("| " + " | ".join(row) + " |")
    if args.out:
        with open(args.out, "w") as handle:
            handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
