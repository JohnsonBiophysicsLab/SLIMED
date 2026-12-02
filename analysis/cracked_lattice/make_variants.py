#!/usr/bin/env python3
"""Topological variants of a cracked cap-mesh JSON, for the flattenability comparison.

    python make_variants.py <cracked.json> <out dir>

Writes <out dir>/<variant>/source.json for

  intact    every broken bond re-bound (the healed cap)
  partial   only the "newly_broken_edges" re-bound: the crack as it was before it was
            extended to the rim, i.e. a crack that stops inside the lattice and leaves a
            ligament of intact bonds between its tip and the rim (a closed loop)
  cracked   the file as it is

and runs prepare_lattice.py on each, so every <variant>/ holds lattice.csv, lattice_ref.json
and edges.csv.  Positions and interfaces are never touched; only is_bound and the bound
states change, exactly what the crack tool did in the other direction.
"""

import copy
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def rebind(data, edges_to_heal):
    out = copy.deepcopy(data)
    molecules = out["selected_complex"]["molecules"]
    states = out["selected_complex"]["bound_states"]
    heal = set((min(a, b), max(a, b)) for a, b in edges_to_heal)
    for i, j in sorted(heal):
        for a, b in ((i, j), (j, i)):
            fa = molecules[str(a)]["interfaces"][f"to_{b}"]
            fb = molecules[str(b)]["interfaces"][f"to_{a}"]
            fa["is_bound"] = True
            states.append({
                "mol1": {"molecule_index": a, "interface_name": f"to_{b}", "interface_index": int(fa["iface_index"])},
                "mol2": {"molecule_index": b, "interface_name": f"to_{a}", "interface_index": int(fb["iface_index"])},
            })
    crack = out["metadata"]["crack"]
    crack["broken_edges"] = [e for e in crack["broken_edges"] if (min(e), max(e)) not in heal]
    crack["broken_edge_count"] = len(crack["broken_edges"])
    out["mesh"]["edges"] = sorted(set(tuple(sorted(e)) for e in out["mesh"]["edges"]) | heal)
    out["metadata"]["edge_count"] = len(out["mesh"]["edges"])
    return out


def main():
    src, out_dir = sys.argv[1], sys.argv[2]
    with open(src) as handle:
        data = json.load(handle)
    crack = data["metadata"]["crack"]
    variants = {
        "intact": crack["broken_edges"],
        "partial": crack.get("newly_broken_edges", []),
        "cracked": [],
    }
    for name, heal in variants.items():
        d = os.path.join(out_dir, name)
        os.makedirs(d, exist_ok=True)
        path = os.path.join(d, "source.json")
        with open(path, "w") as handle:
            json.dump(rebind(data, heal), handle, indent=2)
        print(f"== {name}: {len(heal)} bonds re-bound")
        subprocess.run([sys.executable, os.path.join(HERE, "prepare_lattice.py"), path, d], check=True)


if __name__ == "__main__":
    main()
