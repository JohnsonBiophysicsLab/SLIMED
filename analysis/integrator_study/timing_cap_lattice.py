#!/usr/bin/env python3
"""A cap of N subunits cut from a NERDSS lattice (analysis/nerdss_lattice/nerdss_to_lattice.py), as
a lattice of its own: lattice.csv, lattice_ref.json, edges.csv, lattice_info.json.

    ~/anaconda3/bin/python timing_cap_lattice.py <lattice dir> <out dir> N

The dynamics driver has no cap on the subunit count and no restart, so a step can only be timed at
a given lattice size by giving the run a lattice of that size: it is grown quickly and then held.
The cap is the set the run itself would have at N subunits: the seed of the full lattice, then,
N - 1 times, the subunit bonded to the cluster that is nearest the cluster's centroid
(proteinAssemblySelection = nearest), here in the reference geometry. Subunits keep their order and
are renumbered 0 to N - 1; a bond is kept when both its ends are in the cap. With N at or above the
size of the lattice the files are copied as they are.
"""

import json
import os
import shutil
import sys

import numpy as np


def main():
    src, out, n_cap = sys.argv[1], sys.argv[2], int(sys.argv[3])
    os.makedirs(out, exist_ok=True)
    info = json.load(open(os.path.join(src, "lattice_info.json")))
    if n_cap >= info["subunits"]:
        for name in ("lattice.csv", "lattice_ref.json", "edges.csv", "lattice_info.json"):
            shutil.copy(os.path.join(src, name), os.path.join(out, name))
        print(f"{out}: the whole lattice, {info['subunits']} subunits")
        return
    x = np.loadtxt(os.path.join(src, "lattice.csv"), delimiter=",", skiprows=1)
    ref = json.load(open(os.path.join(src, "lattice_ref.json")))
    molecules = ref["selected_complex"]["molecules"]
    neighbours = [[] for _ in range(len(x))]
    for state in ref["selected_complex"]["bound_states"]:
        i, j = state["mol1"]["molecule_index"], state["mol2"]["molecule_index"]
        neighbours[i].append(j)
        neighbours[j].append(i)

    seed = info["seed"]
    inside = np.zeros(len(x), dtype=bool)
    inside[seed] = True
    frontier = set(neighbours[seed])
    total = x[seed].copy()
    count = 1
    while count < n_cap:
        if not frontier:
            raise SystemExit(f"the cluster of the seed has only {count} subunits")
        candidates = np.fromiter(frontier, dtype=int)
        d = np.linalg.norm(x[candidates] - total / count, axis=1)
        pick = int(candidates[np.argmin(d)])
        inside[pick] = True
        frontier.discard(pick)
        frontier.update(j for j in neighbours[pick] if not inside[j])
        total += x[pick]
        count += 1

    old = np.flatnonzero(inside)
    new = {int(o): k for k, o in enumerate(old)}
    cap_molecules = {}
    for o in old:
        mol = molecules[str(int(o))]
        interfaces = {}
        for name, face in mol["interfaces"].items():
            if int(face["neighbor_molecule_index"]) not in new:
                continue
            face = dict(face)
            face["iface_index"] = len(interfaces)
            face["neighbor_molecule_index"] = new[int(face["neighbor_molecule_index"])]
            interfaces[name] = face  # the name is a label; it keeps the full lattice's index
        cap_molecules[str(new[int(o)])] = {"mol_index": new[int(o)], "com": mol["com"], "interfaces": interfaces}
    states = []
    edges = []
    for state in ref["selected_complex"]["bound_states"]:
        i, j = state["mol1"]["molecule_index"], state["mol2"]["molecule_index"]
        if i not in new or j not in new:
            continue
        a, b = new[i], new[j]
        name1, name2 = state["mol1"]["interface_name"], state["mol2"]["interface_name"]
        states.append({
            "mol1": {"molecule_index": a, "interface_name": name1,
                     "interface_index": cap_molecules[str(a)]["interfaces"][name1]["iface_index"]},
            "mol2": {"molecule_index": b, "interface_name": name2,
                     "interface_index": cap_molecules[str(b)]["interfaces"][name2]["iface_index"]},
        })
        edges.append((a, b))
    metadata = dict(ref["metadata"])
    metadata["cap_of"] = {"lattice": os.path.abspath(src), "subunits": n_cap, "seed_in_full_lattice": seed}
    with open(os.path.join(out, "lattice_ref.json"), "w") as handle:
        handle.write(json.dumps({"metadata": metadata,
                                 "selected_complex": {"molecules": cap_molecules, "bound_states": states}},
                                indent=2) + "\n")
    np.savetxt(os.path.join(out, "lattice.csv"), x[old], delimiter=",", header="x,y,z", comments="", fmt="%.12g")
    kinds = {}
    with open(os.path.join(src, "edges.csv")) as handle:
        next(handle)
        for line in handle:
            i, j, kind = line.strip().split(",")
            kinds[(int(i), int(j))] = kind
    back = {k: int(o) for o, k in new.items()}
    with open(os.path.join(out, "edges.csv"), "w") as handle:
        handle.write("i,j,kind\n")
        for a, b in sorted(edges):
            i, j = back[a], back[b]
            handle.write(f"{a},{b},{kinds.get((i, j), kinds.get((j, i), 'hex'))}\n")
    u = x[old] / np.linalg.norm(x[old], axis=1)[:, None]
    polar = np.degrees(np.arccos(np.clip(u @ u[new[seed]], -1, 1)))
    degree = np.bincount([len(m["interfaces"]) for m in cap_molecules.values()])
    cap_info = dict(
        subunits=n_cap, bonds=len(states), degree_histogram=[int(v) for v in degree],
        sphere_radius=info["sphere_radius"], coverage=info["coverage"] * n_cap / info["subunits"],
        seed=new[seed], polar_angle_from_seed_max=float(polar.max()),
        interface_distance=info["interface_distance"], cap_of=info["subunits"],
    )
    with open(os.path.join(out, "lattice_info.json"), "w") as handle:
        handle.write(json.dumps(cap_info, indent=2) + "\n")
    print(f"{out}: {n_cap} subunits, {len(states)} bonds, seed {new[seed]}, polar angle up to {polar.max():.1f} deg")


if __name__ == "__main__":
    main()
