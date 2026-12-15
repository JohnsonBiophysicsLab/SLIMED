#!/usr/bin/env python3
"""Where Y and B of the flattenability model come from, recomputed and checked.

    python lattice_moduli_check.py <lattice folder or source.json> [--interface-distance 1.5]

Prints the numbers of docs/lattice_flattenability_theory.tex, appendices A and B:

  Y   2D Young modulus of the bond network as central springs (flattenability.network_modulus),
      for several sizes of the measured region, and the same procedure on a regular triangular
      lattice, whose moduli are known in closed form (K2D = sqrt3/2 k, mu = sqrt3/4 k,
      Y = 2 k / sqrt3, nu = 1/3).
  Y with the theta terms.  The bonded lattice of SLIMED is not a spring network: every subunit
      is a rigid body, the sigma spring joins two interfaces a distance d from the centres, and
      each bond has two theta angles (at each interface, between the own centre and the partner's
      interface).  In the plane that is a network of rigid subunits with a position and a
      rotation each; its linear response to the same affine boundary strains gives the moduli
      the lattice really has in plane.  Closed form for the regular lattice:
      mu = sqrt3/4 k_sigma + sqrt3/2 k_theta / sigma0^2, K2D unchanged, sigma0 = l - 2 d.
  B   bending rigidity against a uniform change of curvature, B = K_theta sum(l^2) / (8 A): the
      sum over the actual bonds, the bulk value (each triangle owns half of each of its edges),
      and the regular-lattice value sqrt3/4; and a direct check, from the definition of theta,
      that both theta of a bond on a sphere turn by l (c0 - c) / 2.
"""

import argparse
import os

import numpy as np
from scipy.spatial import Delaunay

import flattenability as F


def region(Q, T, frac):
    """Inner nodes, the triangles made of them, their area, and the share of every bond in them."""
    rho = np.hypot(Q[:, 0], Q[:, 1])
    inner = rho < frac * rho.max()
    tris = [t for t in T if inner[t].all()]
    area = sum(0.5 * abs((Q[t[1], 0] - Q[t[0], 0]) * (Q[t[2], 1] - Q[t[0], 1]) - (Q[t[1], 1] - Q[t[0], 1]) * (Q[t[2], 0] - Q[t[0], 0]))
               for t in tris)
    share = {}
    for t in tris:
        for m in range(3):
            key = tuple(sorted((int(t[m]), int(t[(m + 1) % 3]))))
            share[key] = share.get(key, 0) + 0.5
    return inner, len(tris), area, share


def moduli(Q, edges, T, k_sigma, k_theta, d, frac=0.72):
    """In-plane K2D, mu, Y, nu of rigid subunits (position and rotation) joined by sigma and theta
    terms; k_theta = 0 is the central-spring network.  Linear response at the flat rest state."""
    n, nb = len(Q), len(edges)
    i, j = edges[:, 0], edges[:, 1]
    v0 = Q[j] - Q[i]
    length = np.linalg.norm(v0, axis=1)
    u0 = v0 / length[:, None]
    sigma0 = length - 2 * d
    inner, _, area, share = region(Q, T, frac)
    weight = np.array([share.get(tuple(sorted((int(a), int(b)))), 0.0) for a, b in edges])

    def residuals(x):
        P, phi = x[:2 * n].reshape(-1, 2), x[2 * n:]

        def turned(angle):
            c, s = np.cos(angle), np.sin(angle)
            return np.c_[c * u0[:, 0] - s * u0[:, 1], s * u0[:, 0] + c * u0[:, 1]]
        arm_i, arm_j = turned(phi[i]), turned(phi[j])
        v = (P[j] - d * arm_j) - (P[i] + d * arm_i)            # interface to interface
        b1 = np.arctan2(arm_i[:, 0] * v[:, 1] - arm_i[:, 1] * v[:, 0], (arm_i * v).sum(1))     # pi - theta1, signed
        b2 = np.arctan2(arm_j[:, 0] * v[:, 1] - arm_j[:, 1] * v[:, 0], (arm_j * v).sum(1))
        return np.concatenate([np.sqrt(k_sigma) * (np.linalg.norm(v, axis=1) - sigma0), np.sqrt(k_theta) * b1, np.sqrt(k_theta) * b2])

    x0 = np.r_[Q.ravel(), np.zeros(n)]
    J = np.zeros((3 * nb, 3 * n))
    step = 1e-6
    for col in range(3 * n):
        dx = np.zeros(3 * n)
        dx[col] = step
        J[:, col] = (residuals(x0 + dx) - residuals(x0 - dx)) / (2 * step)
    fixed = np.r_[np.repeat(~inner, 2), np.zeros(n, dtype=bool)]      # outer positions; every rotation is free

    def density(strain):
        x = np.zeros(3 * n)
        x[:2 * n][fixed[:2 * n]] = (Q @ strain.T).ravel()[fixed[:2 * n]]
        x[~fixed] = np.linalg.lstsq(J[:, ~fixed], -J[:, fixed] @ x[fixed], rcond=1e-8)[0]
        r = J @ x
        return 0.5 * np.sum(weight * (r[:nb] ** 2 + r[nb:2 * nb] ** 2 + r[2 * nb:] ** 2)) / area

    k2d = density(np.array([[1.0, 0], [0, 1.0]])) / 2            # w = 2 K2D eps^2
    mu = density(np.array([[1.0, 0], [0, -1.0]])) / 2            # w = 2 mu eps^2
    mu_xy = density(np.array([[0, 1.0], [1.0, 0]])) / 2
    return k2d, mu, mu_xy, 4 * k2d * mu / (k2d + mu), (k2d - mu) / (k2d + mu)


def regular_disc(spacing, radius):
    pts = np.array([[spacing * (p + 0.5 * q), spacing * np.sqrt(3) / 2 * q] for p in range(-40, 41) for q in range(-40, 41)])
    pts = pts[np.hypot(pts[:, 0], pts[:, 1]) <= radius]
    tri = np.array([t for t in Delaunay(pts).simplices
                    if max(np.linalg.norm(pts[t[m]] - pts[t[(m + 1) % 3]]) for m in range(3)) < 1.01 * spacing])
    edges = np.array(sorted({tuple(sorted((int(t[m]), int(t[(m + 1) % 3])))) for t in tri for m in range(3)}))
    return pts, edges, tri


def theta_turn(length, d, c0, c):
    """pi - theta of a bond of arc length `length` between two subunits on a sphere of curvature c,
    their frames following the normal and their interfaces on the chord at curvature c0."""
    def ends(curv):
        half = 0.5 * length * curv
        x = np.array([[-np.sin(half), np.cos(half)], [np.sin(half), np.cos(half)]]) / curv          # (tangent, normal) plane
        tangent = np.array([[np.cos(half), np.sin(half)], [np.cos(half), -np.sin(half)]])
        return x, tangent, x * curv
    gamma0 = 0.5 * length * c0                                   # chord against the tangent plane at c0
    x, tangent, normal = ends(c)
    a_i = x[0] + d * (np.cos(gamma0) * tangent[0] - np.sin(gamma0) * normal[0])
    a_j = x[1] + d * (-np.cos(gamma0) * tangent[1] - np.sin(gamma0) * normal[1])
    p, q = x[0] - a_i, a_j - a_i
    return np.pi - np.arccos(p @ q / np.linalg.norm(p) / np.linalg.norm(q)), np.linalg.norm(q)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("lattice")
    p.add_argument("--interface-distance", type=float, default=1.5)
    a = p.parse_args()
    source = a.lattice if a.lattice.endswith(".json") else os.path.join(a.lattice, "source.json")
    lat = F.Lattice(source)
    edges, l0 = lat.edges_without([])
    d = a.interface_distance
    print(f"{len(lat.Q)} nodes, {len(edges)} bonds of {l0.min():.2f} to {l0.max():.2f} nm (mean {l0.mean():.3f}, rms {np.sqrt((l0 ** 2).mean()):.3f})")

    print("\nY of the central-spring network, per spring constant k (flattenability.network_modulus):", "%.4f, nu %.4f" % F.network_modulus(lat))
    print("  region  bonds  shared  triangles  area      K2D     mu   mu(xy)      Y     nu")
    for frac in (0.5, 0.6, 0.72, 0.85):
        inner, ntri, area, share = region(lat.Q, lat.T, frac)
        nfull = sum(1 for e in edges if inner[e[0]] and inner[e[1]])
        k2d, mu, mu_xy, young, nu = moduli(lat.Q, edges, lat.T, 1.0, 0.0, d, frac)
        print(f"  {frac:6.2f} {nfull:6d} {sum(share.values()):7.1f} {ntri:10d} {area:5.0f} {k2d:8.4f} {mu:6.4f} {mu_xy:8.4f} {young:6.4f} {nu:6.4f}")
    spacing = 5.2
    pts, e_reg, t_reg = regular_disc(spacing, lat.rim)
    k2d, mu, mu_xy, young, nu = moduli(pts, e_reg, t_reg, 1.0, 0.0, d)
    print(f"  regular lattice, {spacing} nm: K2D {k2d:.4f} mu {mu:.4f} Y {young:.4f} nu {nu:.4f}   exact {np.sqrt(3) / 2:.4f} {np.sqrt(3) / 4:.4f} {2 / np.sqrt(3):.4f} 0.3333")

    print(f"\nWith the theta terms, k_theta = k_sigma x 1 nm^2, interface distance {d} nm:")
    k2d, mu, mu_xy, young, nu = moduli(pts, e_reg, t_reg, 1.0, 1.0, d)
    print(f"  regular lattice: K2D {k2d:.4f} mu {mu:.4f} Y {young:.4f} nu {nu:.4f}   closed form mu {np.sqrt(3) / 4 + np.sqrt(3) / 2 / (spacing - 2 * d) ** 2:.4f}")
    for frac in (0.6, 0.72, 0.85):
        k2d, mu, mu_xy, young, nu = moduli(lat.Q, edges, lat.T, 1.0, 1.0, d, frac)
        print(f"  this lattice, region {frac}: K2D {k2d:.4f} mu {mu:.4f} (xy {mu_xy:.4f}) Y {young:.4f} nu {nu:.4f}")

    V = lat.V
    area_tri = sum(0.5 * np.linalg.norm(np.cross(V[t[1]] - V[t[0]], V[t[2]] - V[t[0]])) for t in lat.T)
    area_cap = 2 * np.pi * lat.R ** 2 * (1 - np.cos(lat.rim / lat.R))
    with open(source) as handle:
        import json
        meta = json.load(handle)["metadata"]
    area = meta["area_per_monomer"] * len(lat.Q) if "area_per_monomer" in meta else area_cap
    bulk = sum(0.5 * np.sum((V[t[m]] - V[t[(m + 1) % 3]]) ** 2) for t in lat.T for m in range(3))
    print(f"\nB / K_theta = sum(l^2) / (8 A):  sum(l^2) = {np.sum(l0 ** 2):.0f} nm^2, A = {area:.0f} nm^2 (triangles {area_tri:.0f})")
    print(f"  all bonds over the lattice area  {np.sum(l0 ** 2) / (8 * area):.4f}")
    print(f"  bulk (half an edge per triangle) {bulk / (8 * area_tri):.4f}")
    print(f"  regular triangular lattice       {np.sqrt(3) / 4:.4f}")
    c0 = 1.0 / lat.R
    print("  theta of one bond on a sphere, from its definition:  c/c0   pi - theta   l (c0 - c) / 2   sigma - sigma0")
    for x in (0.9, 0.5, 0.0001):
        turn, sigma = theta_turn(l0.mean(), d, c0, x * c0)
        print(f"  {x:53.4f} {turn:12.6f} {0.5 * l0.mean() * c0 * (1 - x):16.6f} {sigma - theta_turn(l0.mean(), d, c0, c0)[1]:16.2e}")


if __name__ == "__main__":
    main()
