#!/usr/bin/env python3
"""Survey NERDSS Gag PDB frames: the largest complex of each, its fitted sphere and how much of
the sphere it covers.

    python pdb_survey.py <pdb> [<pdb> ...]

A molecule is a residue (gag or pol) with sites COM, mem, hom, hx1, hx2, ref. Two molecules are
bound when their hom sites are within HOM_CUT (the dimer, sigma 2.21 nm) or an hx1 of one is
within HEX_CUT of an hx2 of the other (the hexamer contact, sigma 0.42 nm); the PDB gives
coordinates to 0.1 nm, so the cutoffs carry that slack.
"""
import sys
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

HOM_CUT = 2.21 + 0.35
HEX_CUT = 0.42 + 0.35


def read_pdb(path):
    """-> names (n,), sites dict name -> (n,3) in nm."""
    sites = {}
    kinds = {}
    with open(path) as handle:
        for line in handle:
            if not line.startswith("ATOM"):
                continue
            f = line.split()
            site, kind, res = f[2], f[3], int(f[4])
            sites.setdefault(site, {})[res] = (float(f[5]), float(f[6]), float(f[7]))
            kinds[res] = kind
    ids = sorted(kinds)
    out = {s: np.array([sites[s][i] for i in ids]) for s in sites}
    return np.array([kinds[i] for i in ids]), out


def bonds(sites):
    """-> (m,2) molecule index pairs, kind array ('hom' | 'hex')."""
    pairs, kind = [], []
    tree = cKDTree(sites["hom"])
    for i, j in tree.query_pairs(HOM_CUT):
        pairs.append((i, j)); kind.append("hom")
    t2 = cKDTree(sites["hx2"])
    for i, js in enumerate(t2.query_ball_point(sites["hx1"], HEX_CUT)):
        for j in js:
            if j != i:
                pairs.append((min(i, j), max(i, j))); kind.append("hex")
    return np.array(pairs), np.array(kind)


def fit_sphere(x):
    A = np.c_[2 * x, np.ones(len(x))]
    sol, *_ = np.linalg.lstsq(A, (x ** 2).sum(1), rcond=None)
    c = sol[:3]
    return c, np.sqrt(sol[3] + c @ c)


def largest(n, pairs):
    g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n))
    _, lab = connected_components(g, directed=False)
    sizes = np.bincount(lab)
    return lab == sizes.argmax(), np.sort(sizes)[::-1]


def describe(path):
    kinds, sites = read_pdb(path)
    pairs, kind = bonds(sites)
    keep, sizes = largest(len(kinds), pairs)
    x = sites["COM"][keep]
    c, R = fit_sphere(x)
    r = np.linalg.norm(x - c, axis=1)
    u = (x - c) / r[:, None]
    # coverage: fraction of equal-area cells of the sphere (Fibonacci points) with a monomer within 1.5 spacings
    N = 4000
    k = np.arange(N) + 0.5
    phi = np.arccos(1 - 2 * k / N); th = np.pi * (1 + 5 ** 0.5) * k
    grid = np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    d, _ = cKDTree(u).query(grid)
    covered = d * R < 4.0
    hole_axis = -grid[~covered].mean(0) if (~covered).any() else np.array([0, 0, 1.0])
    hole_axis /= np.linalg.norm(hole_axis)
    mem = sites["mem"][keep] - x
    outward = (mem * u).sum(1) / np.linalg.norm(mem, axis=1)
    idx = np.where(keep)[0]
    inside = np.isin(pairs[:, 0], idx) & np.isin(pairs[:, 1], idx)
    deg = np.bincount(np.r_[pairs[inside, 0], pairs[inside, 1]], minlength=len(kinds))[keep]
    nn, _ = cKDTree(x).query(x, k=2)
    return dict(path=path, n=int(keep.sum()), gag=int((kinds[keep] == "gag").sum()), sizes=sizes[:4], R=R,
                rms=float(np.sqrt(((r - R) ** 2).mean())), coverage=float(covered.mean()),
                outward=float(outward.mean()), deg=np.bincount(deg, minlength=5)[:6],
                nn=(float(nn[:, 1].min()), float(np.median(nn[:, 1])), float(nn[:, 1].max())),
                hom=int((kind[inside] == "hom").sum()), hex=int((kind[inside] == "hex").sum()),
                area=float(covered.mean() * 4 * np.pi * R * R))


if __name__ == "__main__":
    for p in sys.argv[1:]:
        d = describe(p)
        print(f"{p.split('/')[-1]}: n={d['n']} (gag {d['gag']}) next={list(d['sizes'][1:])} R={d['R']:.1f} rms={d['rms']:.2f} "
              f"cover={d['coverage']:.3f} area={d['area']:.0f} mem.out={d['outward']:.2f} deg={list(d['deg'])} "
              f"nn(min/med/max)={d['nn'][0]:.2f}/{d['nn'][1]:.2f}/{d['nn'][2]:.2f} hom={d['hom']} hex={d['hex']}")
