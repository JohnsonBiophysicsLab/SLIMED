#!/usr/bin/env python3
"""Turn the last frame of a NERDSS Gag run into what a SLIMED protein-assembly run needs.

    python nerdss_to_lattice.py <restart.dat> <pdb of the same iteration> <out dir>
                                [--interface-distance 0.9] [--seed-opposite-hole | --seed N]

The NERDSS restart file of the same iteration as the PDB carries what the PDB does not: the
coordinates at full precision (the PDB rounds to 0.1 nm) and, per molecule, which molecule each
bound interface is bound to. The PDB is read only to check that the two are the same frame
(every COM within the PDB's rounding, after the half-box shift).

Out, for the largest complex (the monomers and small fragments of the frame are dropped; SLIMED
refuses a lattice that is not connected):

  lattice.csv        x,y,z of every subunit COM (gag and pol alike), sphere centre at the origin
                     (scaffoldingFileName)
  lattice_ref.json   the reference topology for idealizedProteinLatticeFileName: one interface
                     per NERDSS bond, `--interface-distance` from the COM along the COM-COM line
                     (the construction of the in-memory lattice builder and of
                     analysis/cracked_lattice/prepare_lattice.py), each carrying the fitted
                     sphere's outward normal as "sphere_normal" (the subunit's reference vector).
                     The bonds are NERDSS's own, so the holes and seams of the lattice stay open;
                     a distance cutoff cannot find them (dimer partners sit 5.1 nm apart, hexamer
                     neighbours 2.6 nm).
  edges.csv          i,j,kind of every bond (kind: hom = dimer, hex = hexamer contact)
  lattice_info.json  counts, the fitted sphere, the coverage, the seed monomer

Seed: the subunit opposite the largest hole of the lattice (the default), so the growth, which
goes outward from the seed, ends at the hole.
"""

import argparse
import json
import os

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

IFACE = {0: "mem", 1: "hom", 2: "hx1", 3: "hx2", 4: "ref"}


def read_restart(path):
    """-> list of dict(index, type, com (3,), partners [(own iface rel index, partner mol, partner iface rel index)])."""
    with open(path, errors="replace") as handle:
        lines = handle.read().split("\n")
    start = next(i for i, l in enumerate(lines) if l.startswith("#All Molecules"))
    count = int(lines[start + 1].split()[0])
    p = start + 2
    mols = []
    for _ in range(count):
        head = lines[p].split()
        index, mol_type = int(head[0]), int(head[3])
        com = np.array(lines[p + 2].split(), dtype=float)
        n_iface = int(lines[p + 6].split()[0])
        p += 7
        partners = []
        for _k in range(n_iface):
            f = lines[p].split()
            rel, bound = int(f[1]), int(f[-1])
            p += 2  # header, coordinate
            if bound:
                g = lines[p].split()
                partners.append((rel, int(g[0]), int(g[1])))
                p += 1
        p += 6  # six trailing lists, one line each
        mols.append(dict(index=index, type=mol_type, com=com, partners=partners))
    # One more line follows the last molecule (the list of emptied molecule slots) before the complexes.
    assert lines[p + 1].startswith("#All Complexes"), f"restart layout not as expected near line {p + 1}: {lines[p][:60]!r}"
    assert [m["index"] for m in mols] == list(range(count)), "molecule records out of step"
    return mols


def read_pdb_com(path):
    out = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("ATOM") and line.split()[2] == "COM":
                f = line.split()
                out[int(f[4])] = (f[3], np.array(f[5:8], dtype=float))
    return out


def fit_sphere(x):
    A = np.c_[2 * x, np.ones(len(x))]
    sol, *_ = np.linalg.lstsq(A, (x ** 2).sum(1), rcond=None)
    c = sol[:3]
    return c, float(np.sqrt(sol[3] + c @ c))


def coverage(u, R, reach=4.0, N=20000):
    """Fraction of the sphere within `reach` nm of a subunit, and the unit vector to the largest hole."""
    k = np.arange(N) + 0.5
    phi = np.arccos(1 - 2 * k / N)
    th = np.pi * (1 + 5 ** 0.5) * k
    grid = np.c_[np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)]
    d, _ = cKDTree(u).query(grid)
    bare = d * R >= reach
    if not bare.any():
        return 1.0, None, 0.0
    # largest hole: connected bare grid points (neighbours within 1.6 grid spacings)
    pts = grid[bare]
    spacing = np.sqrt(4 * np.pi / N)
    pairs = np.array(sorted(cKDTree(pts).query_pairs(1.6 * spacing)))
    if len(pairs):
        g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(pts), len(pts)))
        _, lab = connected_components(g, directed=False)
    else:
        lab = np.arange(len(pts))
    big = np.bincount(lab).argmax()
    axis = pts[lab == big].mean(0)
    axis /= np.linalg.norm(axis)
    return float(1 - bare.mean()), axis, float((lab == big).sum() / N * 4 * np.pi * R * R)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("restart")
    ap.add_argument("pdb")
    ap.add_argument("out")
    ap.add_argument("--interface-distance", type=float, default=0.9)
    ap.add_argument("--seed", type=int, default=None, help="lattice index of the seed (default: opposite the largest hole)")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    mols = [m for m in read_restart(args.restart) if m["type"] != 0]      # drop the implicit lipid
    by_index = {m["index"]: m for m in mols}

    # same frame as the PDB?
    pdb = read_pdb_com(args.pdb)
    box = None
    with open(args.pdb) as handle:
        for line in handle:
            if line.startswith("CRYST1"):
                box = float(line[6:].split()[0])
                break
    assert len(pdb) == len(mols), f"PDB has {len(pdb)} molecules, restart {len(mols)}"
    worst = max(np.abs(by_index[i]["com"] + box / 2 - xyz).max() for i, (_kind, xyz) in pdb.items())
    assert worst < 0.051, f"restart and PDB are not the same frame (largest COM difference {worst:.3f} nm)"

    # bonds, each once
    bonds = {}
    for m in mols:
        for rel, partner, prel in m["partners"]:
            if partner not in by_index:
                continue  # bound to the implicit lipid
            a, b = sorted((m["index"], partner))
            bonds[(a, b, min(rel, prel), max(rel, prel))] = "hom" if rel == 1 and prel == 1 else "hex"
    ids = sorted(by_index)
    pos = {i: k for k, i in enumerate(ids)}
    pairs = np.array([(pos[a], pos[b]) for a, b, *_ in bonds])
    g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(ids), len(ids)))
    _, lab = connected_components(g, directed=False)
    sizes = np.bincount(lab)
    keep = lab == sizes.argmax()
    members = [i for i, k in zip(ids, keep) if k]
    new = {i: k for k, i in enumerate(members)}

    x = np.array([by_index[i]["com"] for i in members])
    centre, R = fit_sphere(x)
    x = x - centre
    r = np.linalg.norm(x, axis=1)
    u = x / r[:, None]
    cover, hole, hole_area = coverage(u, R)
    if args.seed is not None:
        seed = args.seed
    elif hole is None:
        seed = int(np.argmax(u[:, 2]))
    else:
        seed = int(np.argmax(u @ (-hole)))

    edges = sorted({(new[a], new[b], kind) for (a, b, _r, _p), kind in bonds.items() if a in new and b in new})
    pair_set = {}
    for i, j, kind in edges:
        pair_set.setdefault((i, j), kind)  # two bonds between the same pair count once
    degree = np.zeros(len(members), dtype=int)
    molecules = {str(k): {"mol_index": k, "com": [float(v) for v in x[k]], "interfaces": {}} for k in range(len(members))}
    bound_states = []
    lengths = []
    for (i, j), kind in sorted(pair_set.items()):
        d = x[j] - x[i]
        L = float(np.linalg.norm(d))
        lengths.append((kind, L))
        assert L > 2 * args.interface_distance, f"bond {i}-{j} is {L:.2f} nm, shorter than two interface distances"
        for a, b, sign in ((i, j, 1.0), (j, i, -1.0)):
            name = f"to_{b}"
            mol = molecules[str(a)]
            mol["interfaces"][name] = {
                "name": name,
                "iface_index": int(degree[a]),
                "coord": [float(v) for v in x[a] + sign * d / L * args.interface_distance],
                "is_bound": True,
                "neighbor_molecule_index": b,
                "sphere_normal": [float(v) for v in u[a]],
            }
            degree[a] += 1
        bound_states.append({
            "mol1": {"molecule_index": i, "interface_name": f"to_{j}", "interface_index": int(molecules[str(i)]["interfaces"][f"to_{j}"]["iface_index"])},
            "mol2": {"molecule_index": j, "interface_name": f"to_{i}", "interface_index": int(molecules[str(j)]["interfaces"][f"to_{i}"]["iface_index"])},
        })

    np.savetxt(os.path.join(args.out, "lattice.csv"), x, delimiter=",", header="x,y,z", comments="", fmt="%.12g")
    with open(os.path.join(args.out, "edges.csv"), "w") as handle:
        handle.write("i,j,kind\n")
        for (i, j), kind in sorted(pair_set.items()):
            handle.write(f"{i},{j},{kind}\n")
    ref = {
        "metadata": {"source": [os.path.abspath(args.restart), os.path.abspath(args.pdb)],
                     "sphere_center": [0.0, 0.0, 0.0], "sphere_radius": R,
                     "interface_distance": args.interface_distance},
        "selected_complex": {"molecules": molecules, "bound_states": bound_states},
    }
    with open(os.path.join(args.out, "lattice_ref.json"), "w") as handle:
        handle.write(json.dumps(ref, indent=2) + "\n")

    kinds = np.array([by_index[i]["type"] for i in members])
    L = np.array([l for _k, l in lengths])
    is_hom = np.array([k == "hom" for k, _l in lengths])
    polar = np.degrees(np.arccos(np.clip(u @ u[seed], -1, 1)))
    info = dict(
        subunits=len(members), gag=int((kinds == 1).sum()), pol=int((kinds == 2).sum()),
        dropped=[int(s) for s in np.sort(sizes)[::-1][1:] if s > 1], dropped_monomers=int((sizes == 1).sum()),
        bonds=len(pair_set), dimer_bonds=int(is_hom.sum()), hexamer_bonds=int((~is_hom).sum()),
        dimer_length=[float(L[is_hom].min()), float(np.median(L[is_hom])), float(L[is_hom].max())],
        hexamer_length=[float(L[~is_hom].min()), float(np.median(L[~is_hom])), float(L[~is_hom].max())],
        degree_histogram=[int(v) for v in np.bincount(degree)],
        sphere_radius=R, radial_rms=float(np.sqrt(((r - R) ** 2).mean())),
        coverage=cover, largest_hole_area_nm2=hole_area, seed=seed,
        polar_angle_from_seed_max=float(polar.max()),
        pdb_restart_max_difference_nm=float(worst), interface_distance=args.interface_distance,
    )
    with open(os.path.join(args.out, "lattice_info.json"), "w") as handle:
        handle.write(json.dumps(info, indent=2) + "\n")
    print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
