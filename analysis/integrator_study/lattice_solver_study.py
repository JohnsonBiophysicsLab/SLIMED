#!/usr/bin/env python3
"""Conditioning of the implicit lattice system and what a preconditioner buys (docs/integrator_options.md).

    ~/anaconda3/bin/python lattice_solver_study.py [lattice dir] [--out results.md]

Four questions, all on the NERDSS lattice of the production runs (3761 subunits, 5178 bonds):

  A. How many conjugate-gradient iterations does (I + dt S H S) y = b take to the code's tolerance
     (1e-4 relative residual), against lattice size, gagKtheta and the time step?
  B. Where is its spectrum? (How many modes are stiff on the scale of the step, how slow the softest
     lattice modes are: what a rigid-body split or a quasi-static lattice would have to assume.)
  C. What do preconditioners do: block Jacobi, an incomplete factorisation, an exact sparse
     factorisation, and an exact factorisation of an *earlier* state (stale), with and without
     turning it into the subunits' current frames?
  D. What does a factorisation cost (fill, time) against a matrix-vector product?
"""

import argparse
import os
import sys
import time

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.sparse.csgraph import reverse_cuthill_mckee

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lattice_system import Lattice, cg, scaling, system  # noqa: E402

SEED = 626
TOL = 1e-4


def stiffness(k_theta):
    return dict(sigma=1000.0, theta=k_theta, omega=1000.0)


def rhs_white(n, rng):
    """The right-hand side of a step at rest: dt S G with G the membrane's (fluctuating) force on the
    centres and no torque. Only its direction matters for the count."""
    b = np.zeros(6 * n)
    for d in range(3):
        b[d::6] = rng.standard_normal(n)
    return b


def rhs_smooth(lattice, active):
    """A force that varies over the size of the lattice: the membrane pulling one side."""
    x = lattice.com[active]
    b = np.zeros(6 * len(active))
    b[2::6] = x[:, 0] / np.abs(x[:, 0]).max()
    b[0::6] = 0.3
    return b


def block_jacobi(A, n):
    blocks = np.empty((n, 6, 6))
    A = A.tobsr(blocksize=(6, 6))
    A.sort_indices()
    for i in range(n):
        lo, hi = A.indptr[i], A.indptr[i + 1]
        j = np.searchsorted(A.indices[lo:hi], i)
        blocks[i] = A.data[lo + j]
    inv = np.linalg.inv(blocks)
    return lambda r: np.einsum("ijk,ik->ij", inv, r.reshape(n, 6)).ravel()


def corotate(rot, r, transpose=False):
    """Turn every subunit's (force, torque) 3-vectors by its rotation (or back)."""
    v = r.reshape(-1, 2, 3)
    if transpose:
        return np.einsum("ikj,imk->imj", rot, v).ravel()
    return np.einsum("ijk,imk->imj", rot, v).ravel()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("lattice", nargs="?", default=os.path.expanduser("~/slimed_runs/gag_nerdss/lattice_run044"))
    ap.add_argument("--out", default=None)
    ap.add_argument("--parts", default="ABCD", help="which of the four parts to run")
    args = ap.parse_args()
    lines = []

    def say(text=""):
        print(text, flush=True)
        lines.append(text)

    lattice = Lattice.load(args.lattice)
    order = lattice.growth_order(SEED)
    eye = np.broadcast_to(np.eye(3), (lattice.n, 3, 3)).copy()
    rng = np.random.default_rng(20261204)
    say(f"lattice: {lattice.n} subunits, {len(lattice.bonds)} bonds; mobility 0.1 nm/(pN us), rotational 0.01 /(pN nm us)")

    # ---- A. iterations against size, stiffness and step --------------------------------
    say("\n## A. Conjugate-gradient iterations to 1e-4 (unpreconditioned, as the code)\n")
    say("| subunits | gagKtheta | dt (us) | cond(A) | CG, white force | CG, smooth force |")
    say("|---|---|---|---|---|---|")
    hessians = {}
    for k_theta in (1000.0, 10000.0):
        for n in (49, 375, 1500, 3761):
            active = order[:n]
            H = lattice.hessian(lattice.com, eye, stiffness(k_theta), active)
            hessians[(k_theta, n)] = H
            for dt in (0.06, 0.24, 0.96) if "A" in args.parts else ():
                A, _ = system(H, n, dt)
                lam_max = sla.eigsh(A, k=1, which="LA", return_eigenvectors=False, tol=1e-4)[0]
                _, it_w = cg(A, rhs_white(n, rng), TOL)
                _, it_s = cg(A, rhs_smooth(lattice, active), TOL)
                say(f"| {n} | {k_theta:g} | {dt:g} | {lam_max:.0f} | {it_w} | {it_s} |")

    # ---- B. the spectrum ---------------------------------------------------------------
    say("\n## B. Spectrum of the lattice's relaxation rates, S H S (per us)\n")
    say("| subunits | gagKtheta | largest rate | modes slower than 1/0.06 us | slower than 1/0.96 us | slowest 12 rates (per us) |")
    say("|---|---|---|---|---|---|")
    for k_theta in (1000.0, 10000.0) if "B" in args.parts else ():
        for n in (375, 1500):
            H = hessians[(k_theta, n)]
            s = scaling(n)
            K = (sp.diags(s) @ H @ sp.diags(s)).toarray()
            w = np.linalg.eigvalsh(0.5 * (K + K.T))
            say(f"| {n} | {k_theta:g} | {w[-1]:.0f} | {(w < 1 / 0.06).sum()} of {len(w)} | {(w < 1 / 0.96).sum()} | "
                + ", ".join(f"{x:.2g}" for x in w[:12]) + " |")

    # ---- C. preconditioners ------------------------------------------------------------
    say("\n## C. Preconditioned CG, the full lattice, to 1e-4\n")
    say("| gagKtheta | dt (us) | preconditioner | iterations (white / smooth) |")
    say("|---|---|---|---|")
    n = lattice.n
    active = order[:n]
    # The lattice as built, at rest. A deformed state taken from a run is in
    # stale_preconditioner_test.py.
    for k_theta in (1000.0, 10000.0) if "C" in args.parts else ():
        H0 = hessians[(k_theta, n)]
        for dt in (0.06, 0.96):
            A0, _ = system(H0, n, dt)
            bw, bs = rhs_white(n, rng), rhs_smooth(lattice, active)
            lu0 = sla.splu(A0.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                           options=dict(SymmetricMode=True))
            cases = [("none", None), ("block Jacobi (6 x 6)", block_jacobi(A0, n))]
            for drop in (1e-2, 1e-3):
                ilu0 = sla.spilu(A0.tocsc(), drop_tol=drop, fill_factor=10.0, permc_spec="MMD_AT_PLUS_A",
                                 diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
                cases.append((f"incomplete LU, drop {drop:g} ({ilu0.nnz / A0.nnz:.1f}x the non-zeros of A)", ilu0.solve))
            cases.append(("exact factor", lu0.solve))
            for label, M in cases:
                _, it_w = cg(A0, bw, TOL, maxiter=2000, M=M)
                _, it_s = cg(A0, bs, TOL, maxiter=2000, M=M)
                say(f"| {k_theta:g} | {dt:g} | {label} | {it_w} / {it_s} |")

    # ---- D. cost -----------------------------------------------------------------------
    say("\n## D. Cost of a factorisation against a product, the full lattice (scipy, one core)\n")
    if "D" not in args.parts:
        if args.out:
            with open(args.out, "w") as handle:
                handle.write("\n".join(lines) + "\n")
        return
    H0 = hessians[(10000.0, n)]
    A0, _ = system(H0, n, 0.06)
    say(f"A: {A0.shape[0]} unknowns, {A0.nnz} non-zeros ({A0.nnz / A0.shape[0]:.1f} per row)")
    bsr = A0.tobsr(blocksize=(6, 6))
    v = rng.standard_normal(A0.shape[0])
    t = time.perf_counter()
    for _ in range(200):
        bsr @ v
    t_mv = (time.perf_counter() - t) / 200
    say(f"product A v (6 x 6 block rows): {1e3 * t_mv:.3f} ms")
    for spec in ("MMD_AT_PLUS_A", "COLAMD", "NATURAL"):
        if spec == "NATURAL":
            # reverse Cuthill-McKee by hand, then no further permutation: a banded (envelope) factor
            perm = reverse_cuthill_mckee(A0.tocsr(), symmetric_mode=True)
            Ap = A0[perm][:, perm].tocsc()
            coo = Ap.tocoo()
            bandwidth = np.abs(coo.row - coo.col).max()
            label = f"reverse Cuthill-McKee, banded (half bandwidth {bandwidth})"
        else:
            Ap = A0.tocsc()
            label = {"MMD_AT_PLUS_A": "minimum degree", "COLAMD": "COLAMD"}[spec]
        t = time.perf_counter()
        lu = sla.splu(Ap, permc_spec=spec, diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        t_f = time.perf_counter() - t
        t = time.perf_counter()
        for _ in range(20):
            lu.solve(v)
        t_s = (time.perf_counter() - t) / 20
        say(f"sparse LU, {label}: factor {1e3 * t_f:.0f} ms, L+U {lu.L.nnz + lu.U.nnz} non-zeros "
            f"({(lu.L.nnz + lu.U.nnz) / A0.nnz:.1f}x A), solve {1e3 * t_s:.2f} ms = {t_s / t_mv:.1f} products")

    if args.out:
        with open(args.out, "w") as handle:
            handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
