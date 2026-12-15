#!/usr/bin/env python3
"""Lattices and run folders of the flattenability sample (docs/protein_assembly.md 12.5).

    python make_sample.py <cracked.json> <out dir> [--total-us 6000]

Three axes around the cracked 156-mer, every run the lFace 15 run of make_run.py:

  stiffness    intact / partial / cracked (make_variants.py) at gagK* = 30, 100, 300, 1000
  crack state  at K = 100, on the full cap:
                 short8      only the 8 innermost crack bonds broken (a crack half as long,
                             still inside the lattice)
                 tie1        the crack with ONE bond left across its mouth at the rim
                 two_cracks  the crack plus a radial cut on the opposite side, both to the rim
                 radial3     three radial cuts from r = 6 nm to the rim (three leaflets on a hub)
                 slit16      an internal slit through the centre, half-length 16 nm
  cap size     the same lattice trimmed to an arc radius of 20, 24 and 28 nm (the full cap is
               32.35 nm), intact and with the crack (which then still ends on the new rim),
               at K = 100 and 300

<out dir>/lattices/<name>/ gets source.json (the cap-mesh JSON of that lattice, molecules
renumbered), then prepare_lattice.py's lattice.csv, lattice_ref.json and edges.csv;
<out dir>/runs/<name>_K<K>/input.params; <out dir>/manifest.csv lists every run with its
axis.  The three K = 100 runs of the stiffness axis are expected in <out dir>/K1e2_* (they
were made first) and are listed there, not remade.  Positions and interfaces are never
changed: a variant only keeps a subset of the monomers and changes which bonds are bound.
"""

import argparse
import copy
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flattenability as F  # noqa: E402


def write_lattice(data, keep, broken, path, area_per_monomer):
    """The cap-mesh JSON restricted to the monomers `keep` (old ids), with `broken` (old ids)
    unbound and every other bond of the healed lattice bound."""
    keep = sorted(int(i) for i in keep)
    new = {old: i for i, old in enumerate(keep)}
    healed = set(tuple(sorted(e)) for e in data["mesh"]["edges"]) | set(tuple(sorted(e)) for e in data["metadata"]["crack"]["broken_edges"])
    healed = set(e for e in healed if e[0] in new and e[1] in new)
    broken = set(tuple(sorted(e)) for e in broken) & healed
    bound = healed - broken
    src = data["selected_complex"]["molecules"]
    molecules = {}
    for old in keep:
        mol = copy.deepcopy(src[str(old)])
        mol["mol_index"] = new[old]
        interfaces = {}
        for iface in mol["interfaces"].values():
            j = int(iface["neighbor_molecule_index"])
            if j not in new:
                continue
            iface["name"] = f"to_{new[j]}"
            iface["neighbor_molecule_index"] = new[j]
            iface["is_bound"] = tuple(sorted((old, j))) in bound
            interfaces[iface["name"]] = iface
        mol["interfaces"] = interfaces
        molecules[str(new[old])] = mol
    states = []
    for a, b in sorted(bound):
        for p, q in ((a, b), (b, a)):
            fp = molecules[str(new[p])]["interfaces"][f"to_{new[q]}"]
            fq = molecules[str(new[q])]["interfaces"][f"to_{new[p]}"]
            states.append({
                "mol1": {"molecule_index": new[p], "interface_name": fp["name"], "interface_index": int(fp["iface_index"])},
                "mol2": {"molecule_index": new[q], "interface_name": fq["name"], "interface_index": int(fq["iface_index"])},
            })
    mesh = data["mesh"]
    out = {
        "metadata": dict(data["metadata"]),
        "mesh": {
            "vertices": [mesh["vertices"][i] for i in keep],
            "projected_vertices": [mesh["projected_vertices"][i] for i in keep],
            "triangles": [[new[v] for v in t] for t in mesh["triangles"] if all(v in new for v in t)],
            "edges": sorted([new[a], new[b]] for a, b in bound),
        },
        "selected_complex": {"complex_index": data["selected_complex"].get("complex_index", 0), "size": len(keep),
                             "member_molecule_indices": list(range(len(keep))), "molecules": molecules, "bound_states": states},
    }
    meta = out["metadata"]
    meta["vertex_count"], meta["triangle_count"], meta["edge_count"] = len(keep), len(out["mesh"]["triangles"]), len(bound)
    meta["area_per_monomer"] = area_per_monomer
    meta["parent_ids"] = keep
    meta["crack"] = {"description": "make_sample.py variant of " + data["metadata"]["crack"].get("description", ""),
                     "broken_edges": sorted([new[a], new[b]] for a, b in broken), "broken_edge_count": len(broken),
                     "newly_broken_edges": []}
    with open(path, "w") as handle:
        json.dump(out, handle, indent=2)
    return new, len(bound), len(broken)


def trim(lat, radius, bonds):
    """Monomers within the chart radius, pruned until every one keeps two of `bonds`."""
    rho = np.hypot(lat.Q[:, 0], lat.Q[:, 1])
    keep = set(np.flatnonzero(rho <= radius).tolist())
    while True:
        degree = {i: 0 for i in keep}
        for a, b in bonds:
            if a in keep and b in keep:
                degree[a] += 1
                degree[b] += 1
        drop = [i for i, d in degree.items() if d < 2]
        if not drop:
            return keep
        keep -= set(drop)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("json")
    p.add_argument("out")
    p.add_argument("--total-us", type=float, default=6000.0)
    p.add_argument("--frame-us", type=float, default=30.0)
    a = p.parse_args()
    with open(a.json) as handle:
        data = json.load(handle)
    lat = F.Lattice(a.json)
    n = len(lat.Q)
    full = set(range(n))
    area_per_monomer = 2 * np.pi * lat.R ** 2 * (1 - np.cos(lat.rim / lat.R)) / n
    crack = F.ordered_from_rim(lat, lat.given_broken)          # rim -> inner tip
    apex = int(np.argmin(np.hypot(lat.Q[:, 0], lat.Q[:, 1])))
    healed = [tuple(e) for e in lat.all_edges]
    opposite = np.arctan2(*(-np.mean([lat.Q[e[0]] for e in crack[:3]], axis=0))[::-1])
    u = np.array([np.cos(opposite), np.sin(opposite)])

    lattices = {     # name: (monomers kept, broken bonds, axis, note)
        "short8": (full, crack[8:], "crack", "the 8 innermost crack bonds"),
        "tie1": (full, crack[1:], "crack", "one bond left across the crack mouth"),
        "two_cracks": (full, crack + lat.crossing([u * 6.0, u * (lat.rim + 5)]), "crack", "the crack and an opposite radial cut"),
        "radial3": (full, F.radial_cuts(lat, 3, 6.0), "crack", "three radial cuts from r = 6 nm"),
        "slit16": (full, lat.crossing([[-16, 0.3], [16, 0.3]]), "crack", "internal slit, half-length 16 nm"),
    }
    for radius in (20, 24, 28):
        keep = trim(lat, radius, [e for e in healed if e not in set(crack)])
        lattices[f"a{radius}_intact"] = (keep, [], "size", f"trimmed to {radius} nm of arc")
        lattices[f"a{radius}_cracked"] = (keep, crack, "size", f"trimmed to {radius} nm of arc, with the crack")

    runs = []     # (run dir, lattice, K, axis)
    for variant in ("intact", "partial", "cracked"):
        runs.append((os.path.join(a.out, f"K1e2_{variant}"), variant, 100.0, "stiffness"))
        for K in (30.0, 300.0, 1000.0):
            runs.append((os.path.join(a.out, "runs", f"{variant}_K{K:g}"), variant, K, "stiffness"))
    info = {v: (n, {"intact": 0, "partial": 13, "cracked": 16}[v], lat.rim, "make_variants.py") for v in ("intact", "partial", "cracked")}
    seeds = {v: apex for v in info}
    for name, (keep, broken, axis, note) in lattices.items():
        d = os.path.join(a.out, "lattices", name)
        os.makedirs(d, exist_ok=True)
        new, n_bound, n_broken = write_lattice(data, keep, broken, os.path.join(d, "source.json"), area_per_monomer)
        subprocess.run([sys.executable, os.path.join(HERE, "prepare_lattice.py"), os.path.join(d, "source.json"), d],
                       check=True, stdout=subprocess.DEVNULL)
        sub = F.Lattice(os.path.join(d, "source.json"))
        pieces = F.components(len(sub.Q), sub.edges_without(sub.given_broken)[0])
        assert pieces == 1, f"{name}: {pieces} pieces"
        info[name] = (len(keep), n_broken, sub.rim, note)
        seeds[name] = new[apex]
        print(f"{name:14s} {len(keep):4d} monomers, {n_bound} bonds, {n_broken} broken, rim {sub.rim:.1f} nm; {note}")
        for K in ((100.0,) if axis == "crack" else (100.0, 300.0)):
            runs.append((os.path.join(a.out, "runs", f"{name}_K{K:g}"), name, K, axis))

    for run, lattice, K, axis in runs:
        if os.path.exists(os.path.join(run, "input.params")):
            continue
        subprocess.run([sys.executable, os.path.join(HERE, "make_run.py"), os.path.join(a.out, "lattices", lattice), run,
                        "--K", f"{K:g}", "--total-us", f"{a.total_us:g}", "--frame-us", f"{a.frame_us:g}",
                        "--seed-monomer", str(seeds[lattice])], check=True, stdout=subprocess.DEVNULL)
    with open(os.path.join(a.out, "manifest.csv"), "w") as handle:
        handle.write("run,lattice,K,axis,monomers,broken,rim_nm,note\n")
        for run, lattice, K, axis in runs:
            m, b, rim, note = info[lattice]
            handle.write(f"{os.path.relpath(run, a.out)},{lattice},{K:g},{axis},{m},{b},{rim:.2f},\"{note}\"\n")
    print(f"{len(runs)} runs listed in {os.path.join(a.out, 'manifest.csv')}")


if __name__ == "__main__":
    main()
