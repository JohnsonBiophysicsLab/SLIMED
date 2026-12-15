#!/usr/bin/env python3
"""Flattenability (Gaussian-curvature rigidity) of an intact or cracked lattice cap.

Three independent routes to the same number, the "Gaussian compliance" Psi (nm^6) of the
lattice footprint, defined by

    E_stretch(c) = (Y / 2) (c0^2 - c^2)^2 Psi          (cap of curvature c0 forced to curvature c)
    B_eff        = B + Y Psi c0^2 / A                  (effective bending rigidity near c0)

1. network     the bond network itself (central springs, rest length = the curved lattice's
               bond length) minimised on a sphere of curvature c, c = 0 being the plane.
2. plate       the continuum result.  For a sheet whose reference metric has Gaussian curvature
               K = c0^2 and which is flattened, the Airy stress function obeys
               lap^2 chi = -Y K with chi = d_n chi = 0 on every free edge (rim and cracks), and
               chi = a + b x + c y on the edge of every enclosed hole.  That is the deflection of
               a clamped plate under uniform load, with every hole a rigid plug free to lift and
               tilt:  Psi = integral of psi,  lap^2 psi = 1.  Disc: pi a^6 / 192 (the classic
               pi Y a^6 / 384 R^4); strip: w^5 / 720 per unit length.
3. estimators  from the distance d(x) to the nearest free edge (no solve):
               disc of the largest inscribed circle, strip integral along the medial axis,
               and the skeleton-free  Psi ~ integral of d^4 / 11.

    python flattenability.py <cracked.json> [--figure out.png] [--family]
"""

import argparse
import json
import sys

import numpy as np
from scipy import ndimage, optimize, sparse
from scipy.sparse.linalg import splu


# ----------------------------------------------------------------------------- lattice

class Lattice:
    def __init__(self, path):
        with open(path) as handle:
            data = json.load(handle)
        meta = data["metadata"]
        self.R = float(meta["sphere_radius"])
        centre = np.array(meta["sphere_center"], dtype=float)
        axis = np.array(meta["cap_axis"], dtype=float)
        axis /= np.linalg.norm(axis)
        self.V = np.array(data["mesh"]["vertices"], dtype=float) - centre
        self.T = np.array(data["mesh"]["triangles"], dtype=int)
        crack = meta.get("crack", {})
        self.given_broken = [tuple(sorted(e)) for e in crack.get("broken_edges", [])]
        self.newly_broken = [tuple(sorted(e)) for e in crack.get("newly_broken_edges", [])]
        edges = set(tuple(sorted(e)) for e in data["mesh"]["edges"]) | set(self.given_broken)
        self.all_edges = np.array(sorted(edges), dtype=int)       # the healed lattice
        # Azimuthal-equidistant (geodesic polar) chart about the cap axis: radial lengths true.
        e1 = np.cross(axis, [1.0, 0.0, 0.0])
        e1 /= np.linalg.norm(e1)
        e1 = np.cross(e1, axis)           # close to +x
        e2 = np.cross(axis, e1)
        x, y, z = self.V @ e1, self.V @ e2, self.V @ axis
        theta = np.arctan2(np.hypot(x, y), z)
        phi = np.arctan2(y, x)
        self.Q = self.R * theta[:, None] * np.c_[np.cos(phi), np.sin(phi)]
        self.X = np.c_[x, y, z - self.R]
        self.rim = self.R * theta.max()
        self.l0_all = np.linalg.norm(self.V[self.all_edges[:, 0]] - self.V[self.all_edges[:, 1]], axis=1)

    def edges_without(self, broken):
        broken = set(tuple(sorted(e)) for e in broken)
        keep = np.array([tuple(e) not in broken for e in self.all_edges])
        return self.all_edges[keep], self.l0_all[keep]

    def crossing(self, polyline):
        """Bonds (of the healed lattice) that a polyline in the chart crosses."""
        P = np.asarray(polyline, dtype=float)
        out = []
        for a, b in self.all_edges:
            p, q = self.Q[a], self.Q[b]
            for s, t in zip(P[:-1], P[1:]):
                if _segments_cross(p, q, s, t):
                    out.append((int(a), int(b)))
                    break
        return out

    def intact_triangles(self, broken):
        broken = set(tuple(sorted(e)) for e in broken)
        keep = []
        for tri in self.T:
            es = [tuple(sorted((tri[i], tri[(i + 1) % 3]))) for i in range(3)]
            keep.append(not any(e in broken for e in es))
        return self.T[np.array(keep)]


def _segments_cross(p, q, s, t):
    def orient(a, b, c):
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    d1, d2 = orient(s, t, p), orient(s, t, q)
    d3, d4 = orient(p, q, s), orient(p, q, t)
    return (d1 * d2 < 0) and (d3 * d4 < 0)


# ----------------------------------------------------------------------------- 1. network

def sphere_map(q, c):
    """Chart point (geodesic polar about the apex) -> point on the sphere of curvature c
    through the origin; c = 0 is the plane.  Returns positions and the 3x2 Jacobians."""
    rho = np.hypot(q[:, 0], q[:, 1])
    rho_safe = np.where(rho > 1e-12, rho, 1.0)
    if c * rho.max() < 1e-9:
        s = np.ones_like(rho)
        ds = np.zeros_like(rho)
        z = -0.5 * c * rho ** 2
        dz = -c * rho
    else:
        cr = c * rho_safe
        s = np.where(rho > 1e-12, np.sin(cr) / cr, 1.0)
        ds = np.where(rho > 1e-12, (np.cos(cr) - s) / rho_safe, 0.0)
        z = (np.cos(c * rho) - 1.0) / c
        dz = -np.sin(c * rho)
    X = np.c_[s[:, None] * q, z]
    unit = q / rho_safe[:, None]
    J = np.zeros((len(q), 3, 2))
    J[:, 0, 0] = s + ds * q[:, 0] * unit[:, 0]
    J[:, 0, 1] = ds * q[:, 0] * unit[:, 1]
    J[:, 1, 0] = ds * q[:, 1] * unit[:, 0]
    J[:, 1, 1] = s + ds * q[:, 1] * unit[:, 1]
    J[:, 2, 0] = dz * unit[:, 0]
    J[:, 2, 1] = dz * unit[:, 1]
    return X, J


def network_energy(q_flat, edges, l0, c):
    q = q_flat.reshape(-1, 2)
    X, J = sphere_map(q, c)
    d = X[edges[:, 0]] - X[edges[:, 1]]
    L = np.linalg.norm(d, axis=1)
    e = 0.5 * np.sum((L - l0) ** 2)
    f = ((L - l0) / L)[:, None] * d
    g3 = np.zeros_like(X)
    np.add.at(g3, edges[:, 0], f)
    np.add.at(g3, edges[:, 1], -f)
    g = np.einsum("nij,ni->nj", J, g3)
    return e, g.ravel()


def flatten_network(lat, broken, c=0.0, q0=None):
    """Minimum of sum (l - l0)^2 / 2 (per unit spring constant, nm^2) with every node on the
    sphere of curvature c.  Returns energy, chart coordinates, bond strains, edges."""
    edges, l0 = lat.edges_without(broken)
    q0 = lat.Q if q0 is None else q0
    res = optimize.minimize(network_energy, q0.ravel(), args=(edges, l0, c), jac=True, method="L-BFGS-B",
                            options=dict(maxiter=200000, maxfun=400000, ftol=1e-16, gtol=1e-9, maxcor=40))
    q = res.x.reshape(-1, 2)
    X, _ = sphere_map(q, c)
    L = np.linalg.norm(X[edges[:, 0]] - X[edges[:, 1]], axis=1)
    return res.fun, q, (L - l0) / l0, edges


def network_modulus(lat, broken=()):
    """2D Young modulus and Poisson ratio of the (flat, stress-free) network per unit spring
    constant: boundary nodes displaced affinely, interior relaxed, for dilation and pure shear.

    The energy density is taken over the triangles whose three nodes are interior.  A bond on
    the edge of that region belongs to it by half (its other triangle is outside), so each bond
    is weighted by the number of the region's triangles it borders, over two.  Counting those
    bonds in full, as this function did until 2026-12-03, overstates the moduli by the ratio of
    bonds to shared bonds: 1.290 k instead of 1.189 k here, and 1.256 k instead of the exact
    2 k / sqrt(3) = 1.1547 k on a regular triangular lattice of the same size, which the
    weighted sum reproduces to four digits."""
    edges, _ = lat.edges_without(broken)
    Q = lat.Q
    n = len(Q)
    d = Q[edges[:, 0]] - Q[edges[:, 1]]
    u = d / np.linalg.norm(d, axis=1)[:, None]
    rows, cols, vals = [], [], []
    for (a, b), t in zip(edges, u):
        k = np.outer(t, t)
        for i, j, sgn in ((a, a, 1), (b, b, 1), (a, b, -1), (b, a, -1)):
            for p in range(2):
                for r in range(2):
                    rows.append(2 * i + p); cols.append(2 * j + r); vals.append(sgn * k[p, r])
    K = sparse.csr_matrix((vals, (rows, cols)), shape=(2 * n, 2 * n))
    rho = np.hypot(Q[:, 0], Q[:, 1])
    inner = rho < 0.72 * rho.max()          # measure in the interior, away from the ragged rim
    bnd = ~inner
    ib = np.flatnonzero(np.repeat(bnd, 2)); ii = np.flatnonzero(np.repeat(inner, 2))
    lu = splu(sparse.csc_matrix(K[ii][:, ii]))
    tris = [t for t in lat.T if inner[t].all()]
    area = sum(0.5 * abs(np.cross(Q[t[1]] - Q[t[0]], Q[t[2]] - Q[t[0]])) for t in tris)
    share = {}
    for t in tris:
        for i in range(3):
            key = tuple(sorted((int(t[i]), int(t[(i + 1) % 3]))))
            share[key] = share.get(key, 0) + 0.5
    weight = np.array([share.get(tuple(sorted((int(a), int(b)))), 0.0) for a, b in edges])

    def energy(strain):
        U = Q @ strain.T
        x = np.zeros(2 * n)
        x[ib] = U.ravel()[ib]
        x[ii] = lu.solve(-(K[ii][:, ib] @ x[ib]))
        dU = x.reshape(-1, 2)[edges[:, 0]] - x.reshape(-1, 2)[edges[:, 1]]
        return 0.5 * np.sum(weight * np.einsum("ij,ij->i", dU, u) ** 2) / area

    eps = 1.0
    w_dil = energy(np.array([[eps, 0], [0, eps]]))          # = 2 K2D eps^2
    w_shr = energy(np.array([[eps, 0], [0, -eps]]))         # = 2 mu eps^2
    k2d, mu = w_dil / 2.0, w_shr / 2.0
    return 4 * k2d * mu / (k2d + mu), (k2d - mu) / (k2d + mu)


# ----------------------------------------------------------------------------- 2. plate analogue

EDGE_OFFSET = 1.4   # nm, see rasterize()


REFERENCE_GRID = 0.125   # nm, see rasterize()


def _fill_pinholes(mask, h):
    # Rasterisation pinholes (a few cells on a shared edge) are material, not holes: a plug
    # needs enough cells to define its plane, and a real crack gap is a triangle (> 8 nm^2) wide.
    lab, nlab = ndimage.label(~mask)
    sizes = ndimage.sum(~mask, lab, index=np.arange(1, nlab + 1))
    for i, size in enumerate(sizes, start=1):
        if size * h * h < 4.0:
            mask[lab == i] = True
    return mask


def rasterize(lat, broken, h=0.25, margin=4.0, edge_offset=None):
    """Material mask in the chart: the union of the triangles that kept all three bonds, grown
    by edge_offset.  A boundary row of bonds stands for material on both of its sides, so the
    lattice's mechanical edge lies outside its outermost nodes; with the edge on the nodes the
    plate result is 1.4 (intact) to 2.5 times too soft against the network.  EDGE_OFFSET is
    calibrated on this lattice against the network, not derived (docs/protein_assembly.md 12.2).

    The footprint is drawn and grown on a grid of REFERENCE_GRID or finer and then sampled at h,
    so that every h sees the same shape.  Growing on the grid h itself rounds the offset to that
    grid, differently for the two grids of plate_richardson(), whose extrapolation doubles the
    difference: until 2026-12-03 that made the result jump by 5 to 10 % between offsets 0.05 nm
    apart."""
    edge_offset = EDGE_OFFSET if edge_offset is None else edge_offset
    half = lat.rim + margin
    n = int(np.ceil(2 * half / h)) + 1
    sub = max(1, int(round(h / REFERENCE_GRID)))
    hr = h / sub
    xr = -half + hr * np.arange((n - 1) * sub + 1)
    fine = np.zeros((len(xr), len(xr)), dtype=bool)
    for tri in lat.intact_triangles(broken):
        p = lat.Q[tri]
        lo = np.floor((p.min(axis=0) + half) / hr).astype(int)
        hi = np.ceil((p.max(axis=0) + half) / hr).astype(int) + 1
        gx, gy = np.meshgrid(xr[lo[0]:hi[0]], xr[lo[1]:hi[1]], indexing="ij")
        det = (p[1, 0] - p[0, 0]) * (p[2, 1] - p[0, 1]) - (p[2, 0] - p[0, 0]) * (p[1, 1] - p[0, 1])
        l1 = ((gx - p[0, 0]) * (p[2, 1] - p[0, 1]) - (p[2, 0] - p[0, 0]) * (gy - p[0, 1])) / det
        l2 = ((p[1, 0] - p[0, 0]) * (gy - p[0, 1]) - (gx - p[0, 0]) * (p[1, 1] - p[0, 1])) / det
        inside = (l1 >= -1e-9) & (l2 >= -1e-9) & (l1 + l2 <= 1 + 1e-9)
        fine[lo[0]:hi[0], lo[1]:hi[1]] |= inside
    if edge_offset > 0:
        fine = ndimage.distance_transform_edt(~fine) * hr <= edge_offset
    fine = _fill_pinholes(fine, hr)
    mask = _fill_pinholes(fine[::sub, ::sub].copy(), h)
    return mask, xr[::sub], h


def holes_of(mask):
    """Labels of the enclosed non-material regions (0 = material or exterior)."""
    lab, n = ndimage.label(~mask)
    border = set(np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
    out = np.zeros_like(lab)
    k = 0
    for i in range(1, n + 1):
        if i in border:
            continue
        k += 1
        out[lab == i] = k
    return out, k


def plate_solve(mask, xs, h, float_holes=True):
    """psi with lap^2 psi = 1 on the mask, clamped on the exterior, each hole a rigid plug
    (psi = a + b x + c y there, loaded like the material) when float_holes, else clamped too.
    Returns Psi = integral of psi over material and holes, and the field."""
    n = mask.shape[0]
    hole, nh = holes_of(mask)
    if not float_holes:
        hole[:] = 0
        nh = 0
    idx = -np.ones(mask.shape, dtype=int)
    nm = int(mask.sum())
    idx[mask] = np.arange(nm)
    ndof = nm + 3 * nh
    gx, gy = np.meshgrid(xs, xs, indexing="ij")
    rows, cols, vals = [], [], []
    flat = np.arange(n * n).reshape(n, n)
    rows.append(flat[mask]); cols.append(idx[mask]); vals.append(np.ones(nm))
    for k in range(1, nh + 1):
        sel = hole == k
        x0, y0 = gx[sel].mean(), gy[sel].mean()
        for j, col in enumerate((np.ones(sel.sum()), gx[sel] - x0, gy[sel] - y0)):
            rows.append(flat[sel]); cols.append(np.full(sel.sum(), nm + 3 * (k - 1) + j)); vals.append(col)
    Tm = sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n * n, ndof))
    one = sparse.diags([1.0, -2.0, 1.0], [-1, 0, 1], shape=(n, n)) / h ** 2
    eye = sparse.identity(n)
    Lap = sparse.kron(one, eye) + sparse.kron(eye, one)
    LT = (Lap @ Tm).tocsc()
    A = (LT.T @ LT) * h ** 2
    load = ((mask | (hole > 0)).ravel().astype(float)) * h ** 2
    rhs = Tm.T @ load
    u = splu(A.tocsc()).solve(rhs)
    psi = (Tm @ u).reshape(n, n)
    return float(load @ psi.ravel()), psi, hole


# ----------------------------------------------------------------------------- 3. estimators

def estimators(mask, h):
    """Width-based estimates of Psi from the distance to the nearest free edge."""
    from skimage.morphology import medial_axis
    d = ndimage.distance_transform_edt(mask) * h
    area = mask.sum() * h ** 2
    w_max = 2.0 * d.max()
    psi_disc = np.pi * w_max ** 6 / 12288.0                 # disc of the largest inscribed circle
    psi_area = area * w_max ** 4 / 3072.0                   # every bit of area as stiff as that disc
    psi_d4 = np.sum(d ** 4) * h ** 2
    skel = medial_axis(mask)
    w = 2.0 * d[skel]
    # Skeleton length per pixel ~ h * 1.12 (mix of axial and diagonal steps); spurs carry small w.
    psi_strip = np.sum(w ** 5) * 1.12 * h / 720.0
    return dict(area=area, w_max=w_max, psi_disc=psi_disc, psi_area=psi_area, psi_d4_9=psi_d4 / 9.0,
                psi_d4_11=psi_d4 / 11.0, psi_d4_12p8=psi_d4 / 12.8, psi_strip=psi_strip + psi_disc,
                d=d, skeleton=skel)


# ----------------------------------------------------------------------------- crack families

def polyline_points(lat, broken):
    mids = np.array([(lat.Q[a] + lat.Q[b]) / 2 for a, b in broken])
    return mids


def ordered_from_rim(lat, broken):
    """The given crack's bonds ordered from the rim inward (by chart radius of the bond centre
    along the crack: the crack is monotone in y, so sort on that)."""
    mids = polyline_points(lat, broken)
    order = np.argsort(mids[:, 1])
    return [broken[i] for i in order]


def radial_cuts(lat, n, r_in, phase=0.3):
    out = set()
    for k in range(n):
        a = phase + 2 * np.pi * k / n
        u = np.array([np.cos(a), np.sin(a)])
        out |= set(lat.crossing([u * r_in, u * (lat.rim + 5)]))
    return sorted(out)


def arc_cuts(lat, radius, n_lig, lig_angle, phase=0.3, steps=200):
    """A circular crack of the given chart radius, interrupted by n_lig ligaments each
    lig_angle (rad) wide."""
    out = set()
    span = 2 * np.pi / n_lig - lig_angle
    for k in range(n_lig):
        a0 = phase + 2 * np.pi * k / n_lig + lig_angle / 2
        ang = np.linspace(a0, a0 + span, steps)
        out |= set(lat.crossing(np.c_[radius * np.cos(ang), radius * np.sin(ang)]))
    return sorted(out)


def family(lat):
    g = ordered_from_rim(lat, lat.given_broken)
    R = lat.rim
    cases = [("intact", [])]
    cases.append(("given crack (16 broken, to rim)", g))
    for heal in (1, 2, 3, 5, 8, 12):
        cases.append((f"given crack, {heal} rim bonds healed", g[heal:]))
    for n in (1, 2, 3, 4, 6):
        cases.append((f"{n} radial cut(s) r>6 to rim", radial_cuts(lat, n, 6.0)))
    cases.append(("1 radial cut centre to rim", lat.crossing([[0.1, 0.05], [R + 5, 0.3]])))
    cases.append(("chord x=0 (two halves)", lat.crossing([[0.2, -R - 5], [0.2, R + 5]])))
    cases.append(("chord x=12", lat.crossing([[12.1, -R - 5], [12.1, R + 5]])))
    cases.append(("internal slit, half-length 8", lat.crossing([[-8, 0.3], [8, 0.3]])))
    cases.append(("internal slit, half-length 16", lat.crossing([[-16, 0.3], [16, 0.3]])))
    cases.append(("internal slit, half-length 24", lat.crossing([[-24, 0.3], [24, 0.3]])))
    for nl, la in ((1, 0.5), (2, 0.5), (4, 0.4), (4, 0.8)):
        cases.append((f"ring crack r=17, {nl} ligament(s) of {la:g} rad", arc_cuts(lat, 17.0, nl, la)))
    return cases


def components(n, edges):
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for a, b in edges:
        parent[find(a)] = find(b)
    return len(set(find(i) for i in range(n)))


# ----------------------------------------------------------------------------- driver

def plate_richardson(lat, broken, h, float_holes=True):
    """The embedded clamped edge sits ~0.7 h outside the mask, an O(h) error in Psi (3.6 % on
    a 30 nm disc at h = 0.25, 18 % on a 6 nm ring); 2 Psi(h) - Psi(2h) removes it (within 1 % of
    the exact disc pi a^6 / 192 and annulus pi (b^2 - a^2)^3 / 192)."""
    coarse = plate_solve(*rasterize(lat, broken, 2 * h), float_holes)[0]
    mask, xs, h = rasterize(lat, broken, h)
    fine, psi, hole = plate_solve(mask, xs, h, float_holes)
    return 2 * fine - coarse, psi, hole, mask, xs


def analyse(lat, name, broken, Y, h=0.25):
    e_flat, q, strain, edges = flatten_network(lat, broken, 0.0)
    psi_net = 2.0 * lat.R ** 4 * e_flat / Y
    psi_plate, psi, hole, mask, xs = plate_richardson(lat, broken, h, True)
    psi_clamped = plate_richardson(lat, broken, h, False)[0] if hole.max() > 0 else psi_plate
    est = estimators(mask, h)
    return dict(name=name, broken=len(broken), pieces=components(len(lat.Q), edges), holes=int(hole.max()),
                e_flat=e_flat, psi_net=psi_net, psi_plate=psi_plate, psi_clamped=psi_clamped,
                strain_max=strain.max(), strain_min=strain.min(), q=q, strain=strain, edges=edges,
                mask=mask, xs=xs, psi=psi, hole=hole, **est)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("json")
    p.add_argument("--h", type=float, default=0.25)
    p.add_argument("--family", action="store_true")
    a = p.parse_args()
    lat = Lattice(a.json)
    Y, nu = network_modulus(lat)
    print(f"{len(lat.Q)} monomers, {len(lat.all_edges)} bonds when healed, R = {lat.R:g} nm, chart rim radius {lat.rim:.2f} nm")
    print(f"network modulus: Y = {Y:.3f} k, nu = {nu:.3f} (regular triangular: 1.155 k, 0.333)")
    cases = family(lat) if a.family else [("intact", []), ("given crack, 3 rim bonds healed", ordered_from_rim(lat, lat.given_broken)[3:]),
                                          ("given crack (to rim)", lat.given_broken)]
    print(f"{'case':44s} brk pcs hol  E_flat/k  Psi_net  Psi_plate (holes clamped)  disc(Wmax)  A*W^4/3072  d4/11   strip   Wmax  strain max/min")
    rows = []
    for name, broken in cases:
        r = analyse(lat, name, broken, Y, a.h)
        rows.append(r)
        print(f"{name:44s} {r['broken']:3d} {r['pieces']:3d} {r['holes']:3d} {r['e_flat']:9.4f} {r['psi_net']:9.3e} {r['psi_plate']:9.3e} "
              f"({r['psi_clamped']:9.3e}) {r['psi_disc']:9.3e} {r['psi_area']:9.3e} {r['psi_d4_11']:9.3e} {r['psi_strip']:9.3e} "
              f"{r['w_max']:5.1f} {r['strain_max']:+.3f}/{r['strain_min']:+.3f}")
    return rows


if __name__ == "__main__":
    main()
