#!/usr/bin/env python3
"""Turn a cracked cap-mesh JSON (mesh + selected_complex, as written by
analysis/cap_mesh_to_binding_json.py and then cracked) into what a SLIMED
protein-assembly run needs:

    python prepare_lattice.py <cracked.json> <out dir>

  <out dir>/lattice.csv        x,y,z of every monomer COM, in molecule order
                               (scaffoldingFileName)
  <out dir>/lattice_ref.json   the reference topology for
                               idealizedProteinLatticeFileName: only the bound
                               interfaces survive as bound states, so the
                               crack's broken bonds stay broken (a distance
                               cutoff would re-close them), and every
                               interface carries the fitted sphere's outward
                               normal as "sphere_normal", which the parser
                               takes as the subunit's reference vector (omega)
                               exactly as the in-memory lattice builder does.
  <out dir>/edges.csv          i,j of every intact bond, for the plots.

The reference JSON is laid out line by line the way
parse_reference_state_file() (src/energy_force/Scaffolding_points.cpp) reads
it: "com": [ and "coord": [ followed by one coordinate per line, bound states
as mol1/mol2 blocks of molecule_index, interface_name, interface_index.
"""

import json
import os
import sys

import numpy as np


def main():
    src, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    with open(src) as handle:
        data = json.load(handle)
    meta = data["metadata"]
    centre = np.array(meta["sphere_center"], dtype=float)
    molecules = data["selected_complex"]["molecules"]
    ids = sorted(int(k) for k in molecules)
    assert ids == list(range(len(ids))), "molecule ids must be 0..n-1"

    coms = np.array([molecules[str(i)]["com"] for i in ids], dtype=float)
    np.savetxt(os.path.join(out, "lattice.csv"), coms, delimiter=",", header="x,y,z", comments="", fmt="%.12g")

    ref_molecules = {}
    edges = set()
    for i in ids:
        mol = molecules[str(i)]
        normal = coms[i] - centre
        normal /= np.linalg.norm(normal)
        interfaces = {}
        for name, iface in mol["interfaces"].items():
            if not iface.get("is_bound", True):
                continue
            j = int(iface["neighbor_molecule_index"])
            edges.add((min(i, j), max(i, j)))
            interfaces[name] = {
                "name": name,
                "iface_index": int(iface["iface_index"]),
                "coord": [float(v) for v in iface["coord"]],
                "is_bound": True,
                "neighbor_molecule_index": j,
                "sphere_normal": [float(v) for v in normal],
            }
        ref_molecules[str(i)] = {"mol_index": i, "com": [float(v) for v in mol["com"]], "interfaces": interfaces}

    bound_states = []
    for state in data["selected_complex"]["bound_states"]:
        a, b = state["mol1"], state["mol2"]
        ia, ib = int(a["molecule_index"]), int(b["molecule_index"])
        if (min(ia, ib), max(ia, ib)) not in edges:
            continue
        bound_states.append({
            "mol1": {"molecule_index": ia, "interface_name": a["interface_name"], "interface_index": int(a["interface_index"])},
            "mol2": {"molecule_index": ib, "interface_name": b["interface_name"], "interface_index": int(b["interface_index"])},
        })

    ref = {
        "metadata": {"source": os.path.abspath(src), "broken_edges": meta.get("crack", {}).get("broken_edges", []),
                     "sphere_center": [float(v) for v in centre], "sphere_radius": float(meta["sphere_radius"])},
        "selected_complex": {"molecules": ref_molecules, "bound_states": bound_states},
    }
    with open(os.path.join(out, "lattice_ref.json"), "w") as handle:
        handle.write(json.dumps(ref, indent=2) + "\n")
    edge_array = np.array(sorted(edges), dtype=int)
    np.savetxt(os.path.join(out, "edges.csv"), edge_array, delimiter=",", header="i,j", comments="", fmt="%d")

    mesh_edges = set((min(a, b), max(a, b)) for a, b in data["mesh"]["edges"])
    broken = set((min(a, b), max(a, b)) for a, b in meta.get("crack", {}).get("broken_edges", []))
    print(f"{len(ids)} monomers, {len(edges)} intact bonds ({len(bound_states)} bound-state entries), "
          f"{len(broken)} broken; bonds == mesh edges: {edges == mesh_edges}; broken among bonds: {len(edges & broken)}")
    print(f"apex monomer (max z): {int(np.argmax(coms[:, 2]))}; z range {coms[:, 2].min():.2f}..{coms[:, 2].max():.2f}")


if __name__ == "__main__":
    main()
