#!/usr/bin/env python3
"""A flat lattice of N subunits with the bond network of the NERDSS Gag lattice, as a lattice of
its own: lattice.csv, lattice_ref.json, edges.csv, lattice_info.json (the files of
analysis/nerdss_lattice/nerdss_to_lattice.py).

    ~/anaconda3/bin/python timing_flat_lattice.py <out dir> N

For timing only. A cap of the NERDSS sphere can be grown quickly to a few hundred subunits; beyond
that the membrane cannot follow and the run leaves any state a production step is paid in. A flat
lattice under the flat sheet is at rest at any size: every subunit sits one bond length below the
membrane, the lattice is unstrained, and the membrane's thermal motion drives it through the bond
as it does in a production run.

Hexamers on a triangular lattice of spacing 10.3 nm, six subunits each on a ring of radius 2.6 nm,
subunit k facing the neighbouring hexamer in direction 60 k degrees: two bonds of 2.6 nm inside the
ring ("hex") and one of 5.1 nm to the facing subunit of that neighbour ("hom"), the lengths and the
degree (3) of the NERDSS lattice; 15.3 nm^2 a subunit against 14.0 there. The N subunits are the
ones a run would have: the one nearest the origin, then, N - 1 times, the bonded neighbour nearest
the cluster's centroid (proteinAssemblySelection = nearest).
"""

import json
import math
import os
import sys

import numpy as np

RING = 2.6
DIMER = 5.1
SPACING = 2 * RING + DIMER
INTERFACE = 0.9


def main():
    out, n_cap = sys.argv[1], int(sys.argv[2])
    os.makedirs(out, exist_ok=True)
    area = math.sqrt(3.0) / 2.0 * SPACING ** 2 / 6.0
    reach = math.sqrt(n_cap * area / math.pi) + 3 * SPACING
    cells = int(reach / (SPACING * math.sqrt(3.0) / 2.0)) + 2
    index = {}
    x = []
    for a in range(-cells, cells + 1):
        for b in range(-cells, cells + 1):
            centre = np.array([SPACING * (a + 0.5 * b), SPACING * math.sqrt(3.0) / 2.0 * b, 0.0])
            if np.linalg.norm(centre) > reach:
                continue
            for k in range(6):
                angle = math.radians(60.0 * k)
                index[(a, b, k)] = len(x)
                x.append(centre + RING * np.array([math.cos(angle), math.sin(angle), 0.0]))
    x = np.array(x)
    step = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]  # the hexamer in direction 60 k degrees
    bonds = {}
    for (a, b, k), i in index.items():
        j = index[(a, b, (k + 1) % 6)]
        bonds[(min(i, j), max(i, j))] = "hex"
        other = (a + step[k][0], b + step[k][1], (k + 3) % 6)
        if other in index:
            j = index[other]
            bonds[(min(i, j), max(i, j))] = "hom"
    neighbours = [[] for _ in range(len(x))]
    for i, j in bonds:
        neighbours[i].append(j)
        neighbours[j].append(i)

    seed = int(np.argmin(np.linalg.norm(x, axis=1)))
    inside = np.zeros(len(x), dtype=bool)
    inside[seed] = True
    frontier = set(neighbours[seed])
    total = x[seed].copy()
    count = 1
    while count < n_cap:
        candidates = np.fromiter(frontier, dtype=int)
        pick = int(candidates[np.argmin(np.linalg.norm(x[candidates] - total / count, axis=1))])
        inside[pick] = True
        frontier.discard(pick)
        frontier.update(j for j in neighbours[pick] if not inside[j])
        total += x[pick]
        count += 1
    old = np.flatnonzero(inside)
    new = {int(o): k for k, o in enumerate(old)}
    x = x[old]
    pairs = sorted((new[i], new[j], kind) for (i, j), kind in bonds.items() if i in new and j in new)

    molecules = {str(k): {"mol_index": k, "com": [float(v) for v in x[k]], "interfaces": {}} for k in range(n_cap)}
    states = []
    for i, j, _kind in pairs:
        d = x[j] - x[i]
        length = float(np.linalg.norm(d))
        for a, b, sign in ((i, j, 1.0), (j, i, -1.0)):
            faces = molecules[str(a)]["interfaces"]
            faces[f"to_{b}"] = {
                "name": f"to_{b}", "iface_index": len(faces),
                "coord": [float(v) for v in x[a] + sign * d / length * INTERFACE],
                "is_bound": True, "neighbor_molecule_index": b, "sphere_normal": [0.0, 0.0, 1.0],
            }
        states.append({
            "mol1": {"molecule_index": i, "interface_name": f"to_{j}",
                     "interface_index": molecules[str(i)]["interfaces"][f"to_{j}"]["iface_index"]},
            "mol2": {"molecule_index": j, "interface_name": f"to_{i}",
                     "interface_index": molecules[str(j)]["interfaces"][f"to_{i}"]["iface_index"]},
        })
    with open(os.path.join(out, "lattice_ref.json"), "w") as handle:
        handle.write(json.dumps({"metadata": {"source": ["timing_flat_lattice.py"], "flat": True,
                                              "interface_distance": INTERFACE},
                                 "selected_complex": {"molecules": molecules, "bound_states": states}}, indent=2) + "\n")
    np.savetxt(os.path.join(out, "lattice.csv"), x, delimiter=",", header="x,y,z", comments="", fmt="%.12g")
    with open(os.path.join(out, "edges.csv"), "w") as handle:
        handle.write("i,j,kind\n")
        for i, j, kind in pairs:
            handle.write(f"{i},{j},{kind}\n")
    degree = np.bincount([len(m["interfaces"]) for m in molecules.values()])
    info = dict(subunits=n_cap, bonds=len(pairs), degree_histogram=[int(v) for v in degree], flat=True,
                sphere_radius=0.0, coverage=0.0, seed=new[seed], radius=float(np.linalg.norm(x[:, :2], axis=1).max()),
                interface_distance=INTERFACE)
    with open(os.path.join(out, "lattice_info.json"), "w") as handle:
        handle.write(json.dumps(info, indent=2) + "\n")
    print(f"{out}: flat, {n_cap} subunits, {len(pairs)} bonds, seed {new[seed]}, radius {info['radius']:.1f} nm, "
          f"degrees {info['degree_histogram']}")


if __name__ == "__main__":
    main()
