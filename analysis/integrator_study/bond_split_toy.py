#!/usr/bin/env python3
"""Two-coordinate model of the membrane-lattice bond under the present split and three alternatives
(docs/integrator_options.md, section on the bond).

    ~/anaconda3/bin/python bond_split_toy.py [--out table.md]

u: the height of one membrane vertex, mobility m = D / kT, thermal noise sqrt(2 D dt);
v: the height of the n subunits bonded under it, moving together (mobility mu_p each), no noise of
   their own, as in ProteinAssembly.

    E = (kappa / 2) u^2 + (n k / 2) (u - v)^2 + (K_L / 2) v^2

kappa stands for the membrane's own restoring force on that vertex (slow), K_L for the lattice's
stiffness against moving this group relative to the rest (fast or slow). Everything is linear, so
the stationary covariance of each scheme is the solution of a discrete Lyapunov equation and its
stability the spectral radius of its one-step matrix: no sampling.

Schemes:
  present   membrane explicit; lattice implicit in K_L with the bond force held at the start of the
            step (what next_step() + relax_implicit() do): explicit Euler on the bond.
  LM        the same with Leimkuhler-Matthews noise, sqrt(D dt / 2) (R_n + R_n+1).
  substeps  the bond force on the membrane re-evaluated in s substeps with the lattice held (as
            meshForceSubsteps does for the walls, noise split), then the lattice implicit in K_L and
            in the bond.
  coupled   one linearly implicit trapezoidal step of bond and lattice together, the membrane's
            own force explicit; noise through the same solve.
"""

import argparse

import numpy as np
from scipy.linalg import solve_continuous_lyapunov, solve_discrete_lyapunov

KT = 4.17
D = 0.0625            # nm^2/us at lFace 20
M_U = D / KT          # nm/(pN us)
MU_P = 0.1            # nm/(pN us) per subunit
K_BOND = 4.5          # pN/nm per subunit


def model(n, kappa, K_L):
    """dx = -Mob Kmat x dt + noise; x = (u, v)."""
    Kmat = np.array([[kappa + n * K_BOND, -n * K_BOND], [-n * K_BOND, n * K_BOND + K_L]])
    Mob = np.diag([M_U, MU_P / n])
    return Kmat, Mob


def exact(n, kappa, K_L):
    Kmat, Mob = model(n, kappa, K_L)
    A = -Mob @ Kmat
    Q = np.diag([2 * D, 0.0])
    return solve_continuous_lyapunov(A, -Q)


def present(n, kappa, K_L, dt, lm=False):
    a = M_U * dt
    lat = 1.0 / (1.0 + MU_P / n * K_L * dt)
    A = np.array([[1 - a * (kappa + n * K_BOND), a * n * K_BOND],
                  [lat * MU_P * K_BOND * dt, lat * (1 - MU_P * K_BOND * dt)]])
    s = np.sqrt(2 * D * dt)
    if not lm:
        return A, np.array([[s], [0.0]])
    # state (u, v, R_n): u' = ... + s/2 (R_n + R_n+1)
    A3 = np.zeros((3, 3))
    A3[:2, :2] = A
    A3[0, 2] = s / 2
    B3 = np.array([[s / 2], [0.0], [1.0]])
    return A3, B3


def substeps(n, kappa, K_L, dt, s_count):
    h = dt / s_count
    a = M_U * h
    # one membrane substep, lattice held; kappa's force is taken once per step in the code (it is
    # part of the full evaluation), here spread evenly, which is the same linear map to O(h).
    Am = np.array([[1 - a * (kappa + n * K_BOND), a * n * K_BOND], [0.0, 1.0]])
    Bm = np.array([[np.sqrt(2 * D * h)], [0.0]])
    A = np.eye(2)
    cov_in = np.zeros((2, 2))
    for _ in range(s_count):
        A = Am @ A
        cov_in = Am @ cov_in @ Am.T + Bm @ Bm.T
    lat = 1.0 / (1.0 + MU_P * K_BOND * dt + MU_P / n * K_L * dt)
    Al = np.array([[1.0, 0.0], [lat * MU_P * K_BOND * dt, lat]])
    return Al @ A, Al @ cov_in @ Al.T


def coupled(n, kappa, K_L, dt):
    Kmat, Mob = model(n, kappa, K_L)
    Kimp = Kmat - np.diag([kappa, 0.0])
    Kexp = np.diag([kappa, 0.0])
    left = np.eye(2) + 0.5 * dt * Mob @ Kimp
    A = np.linalg.solve(left, np.eye(2) - 0.5 * dt * Mob @ Kimp - dt * Mob @ Kexp)
    B = np.linalg.solve(left, np.array([[np.sqrt(2 * D * dt)], [0.0]]))
    return A, B


def stationary(A, B_or_cov):
    if np.abs(np.linalg.eigvals(A)).max() >= 1.0:
        return None
    Q = B_or_cov @ B_or_cov.T if B_or_cov.shape[1] == 1 else B_or_cov
    return solve_discrete_lyapunov(A, Q)


def bond_var(P):
    return P[0, 0] - 2 * P[0, 1] + P[1, 1]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    lines = []
    cases = [("full coverage, stiff lattice", 24.5, 3.3, 50.0 * 24.5 / MU_P),
             ("full coverage, soft lattice mode", 24.5, 3.3, 0.05 * 24.5 / MU_P),
             ("lattice edge (n = 6), stiff", 6.0, 3.3, 50.0 * 6.0 / MU_P)]
    for label, n, kappa, K_L in cases:
        rate = K_BOND * (n * M_U + MU_P)
        P0 = exact(n, kappa, K_L)
        lines.append(f"\n**{label}**: n = {n:g} bonds per vertex, bond rate k (n D/kT + mu_p) = {rate:.2f} per us "
                     f"(explicit limit dt = {2 / rate:.2f} us); exact <(u-v)^2> = {bond_var(P0):.4f} nm^2, <u^2> = {P0[0, 0]:.3f} nm^2\n")
        lines.append("| dt (us) | bond rate x dt | present: <(u-v)^2> / exact | <u^2> / exact | LM noise | | "
                     "bond substeps (0.04 us) | | coupled trapezoidal | |")
        lines.append("|---|---|---|---|---|---|---|---|---|---|")
        for dt in (0.03, 0.06, 0.12, 0.24, 0.48, 0.96, 1.92, 3.84):
            row = [f"{dt:g}", f"{rate * dt:.2f}"]
            for name in ("present", "lm", "sub", "coupled"):
                if name == "present":
                    A, B = present(n, kappa, K_L, dt)
                    P = stationary(A, B)
                elif name == "lm":
                    A, B = present(n, kappa, K_L, dt, lm=True)
                    P = stationary(A, B)
                elif name == "sub":
                    A, cov = substeps(n, kappa, K_L, dt, max(1, int(np.ceil(dt / 0.04 - 1e-9))))
                    P = stationary(A, cov)
                else:
                    A, B = coupled(n, kappa, K_L, dt)
                    P = stationary(A, B)
                if P is None:
                    row += ["unstable", ""]
                else:
                    row += [f"{bond_var(P) / bond_var(P0):.3f}", f"{P[0, 0] / P0[0, 0]:.3f}"]
            lines.append("| " + " | ".join(row) + " |")
    text = "\n".join(lines)
    print(text)
    if args.out:
        with open(args.out, "w") as handle:
            handle.write(text + "\n")


if __name__ == "__main__":
    main()
