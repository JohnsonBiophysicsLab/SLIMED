#!/usr/bin/env python3
"""The linear system of the implicit lattice step, on the NERDSS lattice (docs/integrator_options.md).

ProteinAssembly::relax_implicit() solves, once per time step,

    (I + dt S H S) y = dt S G,     S = sqrt(M),  M = diag(mobility x3, rotationalMobility x3) per subunit,
                                   H = Hessian of the lattice energy in (translation, rotation vector)

by unpreconditioned conjugate gradients, with H v from a directional difference of the forces. This
module rebuilds that system in numpy/scipy from the same energy (include/dynamics/Lattice_kernel.hpp,
idealized mode: sigma, theta1, theta2, omega per bond) so that its spectrum can be looked at and
other solvers tried without touching the C++.

    lattice = Lattice.load(dir)                       lattice_ref.json of nerdss_to_lattice.py
    order = lattice.growth_order(seed)                the "nearest" selection of the assembly
    H = lattice.hessian(poses, k, active)             sparse, 6 dof per active subunit
    A = system(H, n, dt, mobility, rotational)        I + dt S H S

The Hessian is assembled bond by bond from second central differences of the bond energy
(12 x 12 per bond, vectorised over the bonds); at the reference geometry it is exact up to the
differencing error, 1e-6 relative.
"""

import json
import os

import numpy as np
import scipy.sparse as sp

MOBILITY = 0.1        # nm / (pN us)
ROT_MOBILITY = 0.01   # 1 / (pN nm us)


def rodrigues(theta):
    """Rotation matrices of the rotation vectors theta (m, 3)."""
    angle = np.linalg.norm(theta, axis=1)
    safe = np.where(angle > 1e-300, angle, 1.0)
    axis = theta / safe[:, None]
    c, s = np.cos(angle), np.sin(angle)
    t = 1.0 - c
    x, y, z = axis[:, 0], axis[:, 1], axis[:, 2]
    R = np.empty((len(theta), 3, 3))
    R[:, 0, 0] = c + x * x * t
    R[:, 0, 1] = x * y * t - z * s
    R[:, 0, 2] = x * z * t + y * s
    R[:, 1, 0] = y * x * t + z * s
    R[:, 1, 1] = c + y * y * t
    R[:, 1, 2] = y * z * t - x * s
    R[:, 2, 0] = z * x * t - y * s
    R[:, 2, 1] = z * y * t + x * s
    R[:, 2, 2] = c + z * z * t
    R[angle <= 1e-300] = np.eye(3)
    return R


def _angle(apex, p, q):
    a, b = p - apex, q - apex
    return np.arctan2(np.linalg.norm(np.cross(a, b), axis=1), np.einsum("ij,ij->i", a, b))


def _dihedral(p1, p2, p3, p4):
    b1, b2, b3 = p2 - p1, p3 - p2, p4 - p3
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    m = np.cross(n1, b2)
    y = np.einsum("ij,ij->i", m, n2) / np.linalg.norm(b2, axis=1)
    return np.arctan2(y, np.einsum("ij,ij->i", n1, n2))


class Lattice:
    def __init__(self, com, bonds, local1, local2, ref):
        self.com = com            # (n, 3) reference centres
        self.bonds = bonds        # (m, 2) subunit indices
        self.local1 = local1      # (m, 3) interface of subunit 1 in its frame
        self.local2 = local2
        self.ref = ref            # (n, 3) reference vector (the sphere normal)
        self.n = len(com)
        eye = np.broadcast_to(np.eye(3), (self.n, 3, 3)).copy()
        self.rest = self.internal(com, eye)

    @classmethod
    def load(cls, directory):
        with open(os.path.join(directory, "lattice_ref.json")) as handle:
            data = json.load(handle)
        molecules = data["selected_complex"]["molecules"]
        ids = sorted(int(k) for k in molecules)
        index = {m: i for i, m in enumerate(ids)}
        com = np.array([molecules[str(m)]["com"] for m in ids])
        ref = np.zeros_like(com)
        bonds, l1, l2 = [], [], []
        for m in ids:
            for iface in molecules[str(m)]["interfaces"].values():
                ref[index[m]] = iface["sphere_normal"]
                j = iface.get("neighbor_molecule_index")
                if not iface.get("is_bound") or j is None or j <= m:
                    continue
                back = [f for f in molecules[str(j)]["interfaces"].values()
                        if f.get("is_bound") and f.get("neighbor_molecule_index") == m]
                if not back:
                    continue
                bonds.append((index[m], index[j]))
                l1.append(np.array(iface["coord"]) - com[index[m]])
                l2.append(np.array(back[0]["coord"]) - com[index[j]])
        return cls(com, np.array(bonds), np.array(l1), np.array(l2), ref)

    # -- geometry -----------------------------------------------------------------------
    def internal(self, com, rot, which=None):
        """sigma, theta1, theta2, omega of the bonds `which` (default all) at the poses (com, rot)."""
        b = self.bonds if which is None else self.bonds[which]
        l1 = self.local1 if which is None else self.local1[which]
        l2 = self.local2 if which is None else self.local2[which]
        a, c = b[:, 0], b[:, 1]
        c1, c2 = com[a], com[c]
        i1 = c1 + np.einsum("ijk,ik->ij", rot[a], l1)
        i2 = c2 + np.einsum("ijk,ik->ij", rot[c], l2)
        r1 = c1 + np.einsum("ijk,ik->ij", rot[a], self.ref[a])
        r2 = c2 + np.einsum("ijk,ik->ij", rot[c], self.ref[c])
        return (np.linalg.norm(i2 - i1, axis=1), _angle(i1, c1, i2), _angle(i2, c2, i1),
                _dihedral(r1, c1, c2, r2))

    def bond_energy(self, com, rot, k, which=None):
        sigma, t1, t2, om = self.internal(com, rot, which)
        rest = self.rest if which is None else tuple(r[which] for r in self.rest)
        d_om = om - rest[3]
        d_om = np.arctan2(np.sin(d_om), np.cos(d_om))
        return (0.5 * k["sigma"] * (sigma - rest[0]) ** 2
                + 0.5 * k["theta"] * ((t1 - rest[1]) ** 2 + (t2 - rest[2]) ** 2)
                + 0.5 * k["omega"] * d_om ** 2)

    def energy(self, com, rot, k, active=None):
        which = self.active_bonds(active)
        return self.bond_energy(com, rot, k, which).sum()

    def active_bonds(self, active):
        if active is None:
            return np.arange(len(self.bonds))
        mask = np.zeros(self.n, bool)
        mask[active] = True
        return np.nonzero(mask[self.bonds[:, 0]] & mask[self.bonds[:, 1]])[0]

    # -- Hessian ------------------------------------------------------------------------
    def bond_hessians(self, com, rot, k, which, h=1e-4):
        """(m, 12, 12) Hessians of the bond energies in (x1, rotvec1, x2, rotvec2)."""
        b = self.bonds[which]
        m = len(b)
        # A private copy of the two subunits of every bond, so one call perturbs all bonds at once.
        base_c = np.stack([com[b[:, 0]], com[b[:, 1]]], axis=1)           # (m, 2, 3)
        base_r = np.stack([rot[b[:, 0]], rot[b[:, 1]]], axis=1)           # (m, 2, 3, 3)
        l1, l2 = self.local1[which], self.local2[which]
        ref1, ref2 = self.ref[b[:, 0]], self.ref[b[:, 1]]
        rest = tuple(r[which] for r in self.rest)

        def energy(u):
            c1 = base_c[:, 0] + u[:, 0:3]
            c2 = base_c[:, 1] + u[:, 6:9]
            R1 = np.einsum("ijk,ikl->ijl", rodrigues(u[:, 3:6]), base_r[:, 0])
            R2 = np.einsum("ijk,ikl->ijl", rodrigues(u[:, 9:12]), base_r[:, 1])
            i1 = c1 + np.einsum("ijk,ik->ij", R1, l1)
            i2 = c2 + np.einsum("ijk,ik->ij", R2, l2)
            r1 = c1 + np.einsum("ijk,ik->ij", R1, ref1)
            r2 = c2 + np.einsum("ijk,ik->ij", R2, ref2)
            d_om = _dihedral(r1, c1, c2, r2) - rest[3]
            d_om = np.arctan2(np.sin(d_om), np.cos(d_om))
            return (0.5 * k["sigma"] * (np.linalg.norm(i2 - i1, axis=1) - rest[0]) ** 2
                    + 0.5 * k["theta"] * ((_angle(i1, c1, i2) - rest[1]) ** 2 + (_angle(i2, c2, i1) - rest[2]) ** 2)
                    + 0.5 * k["omega"] * d_om ** 2)

        H = np.zeros((m, 12, 12))
        u = np.zeros((m, 12))
        e0 = energy(u)
        for p in range(12):
            u[:] = 0.0
            u[:, p] = h
            ep = energy(u)
            u[:, p] = -h
            em = energy(u)
            H[:, p, p] = (ep - 2.0 * e0 + em) / h ** 2
            for q in range(p + 1, 12):
                vals = []
                for sp_, sq_ in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                    u[:] = 0.0
                    u[:, p] = sp_ * h
                    u[:, q] = sq_ * h
                    vals.append(energy(u))
                H[:, p, q] = H[:, q, p] = (vals[0] - vals[1] - vals[2] + vals[3]) / (4.0 * h ** 2)
        return H

    def hessian(self, com, rot, k, active=None, h=1e-4):
        """Sparse Hessian over the active subunits (6 dof each, in the order of `active`)."""
        if active is None:
            active = np.arange(self.n)
        which = self.active_bonds(active)
        local = -np.ones(self.n, int)
        local[active] = np.arange(len(active))
        Hb = self.bond_hessians(com, rot, k, which, h)
        b = local[self.bonds[which]]
        dof = np.concatenate([6 * b[:, :1] + np.arange(6), 6 * b[:, 1:] + np.arange(6)], axis=1)   # (m, 12)
        rows = np.repeat(dof[:, :, None], 12, axis=2).ravel()
        cols = np.repeat(dof[:, None, :], 12, axis=1).ravel()
        n = 6 * len(active)
        return sp.csr_matrix((Hb.ravel(), (rows, cols)), shape=(n, n))

    # -- growth -------------------------------------------------------------------------
    def growth_order(self, seed):
        """The order ProteinAssembly adds subunits with proteinAssemblySelection = nearest:
        the frontier subunit nearest the cluster's centroid (reference coordinates here)."""
        adjacency = [[] for _ in range(self.n)]
        for a, c in self.bonds:
            adjacency[a].append(c)
            adjacency[c].append(a)
        active = np.zeros(self.n, bool)
        frontier = np.zeros(self.n, bool)
        order = [seed]
        active[seed] = True
        frontier[adjacency[seed]] = True
        total = self.com[seed].copy()
        while True:
            cand = np.nonzero(frontier)[0]
            if len(cand) == 0:
                break
            centroid = total / len(order)
            pick = cand[np.argmin(np.linalg.norm(self.com[cand] - centroid, axis=1))]
            order.append(pick)
            active[pick] = True
            frontier[pick] = False
            total += self.com[pick]
            for j in adjacency[pick]:
                if not active[j]:
                    frontier[j] = True
        return np.array(order)


def scaling(n, mobility=MOBILITY, rotational=ROT_MOBILITY):
    s = np.empty(6 * n)
    s[0::6] = s[1::6] = s[2::6] = np.sqrt(mobility)
    s[3::6] = s[4::6] = s[5::6] = np.sqrt(rotational)
    return s


def system(H, n, dt, mobility=MOBILITY, rotational=ROT_MOBILITY):
    """A = I + dt S H S, and S."""
    s = scaling(n, mobility, rotational)
    S = sp.diags(s)
    A = sp.identity(6 * n, format="csr") + dt * (S @ H @ S)
    return A.tocsr(), s


def cg(A, b, tol=1e-4, maxiter=5000, M=None):
    """Conjugate gradients from zero to |r| <= tol |b|, as relax_implicit() stops. Returns x, iterations."""
    x = np.zeros_like(b)
    r = b.copy()
    z = M(r) if M is not None else r
    p = z.copy()
    rz = r @ z
    bnorm = np.linalg.norm(b)
    for it in range(1, maxiter + 1):
        Ap = A @ p
        alpha = rz / (p @ Ap)
        x += alpha * p
        r -= alpha * Ap
        if np.linalg.norm(r) <= tol * bnorm:
            return x, it
        z = M(r) if M is not None else r
        rz_new = r @ z
        p = z + (rz_new / rz) * p
        rz = rz_new
    return x, maxiter
