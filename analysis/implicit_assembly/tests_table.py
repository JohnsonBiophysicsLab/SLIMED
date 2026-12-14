#!/usr/bin/env python3
"""The dt ladder: stability and accuracy of the step per lFace, from the tests' reduced.npz.

    python tests_table.py <tests root> [--out table.md]

For every test run (t_L<lFace>_dt<dt>_K<K>[_n<substeps>]): the tail means of bud height, E_bend,
E_bond, lattice lift, mesh health, finiteness and throughput, and the relative difference of bud
height and E_bend against the run at dt / 4 on the same mesh (same seed, same physical time).
"accurate" = both within 5 %; "stable" = finite energies, lattice intact (109 monomers, largest
nearest-neighbour distance < 1.5 x spacing), run finished.
"""

import argparse
import glob
import json
import os
import re

import numpy as np

SPACING = 4.21  # nm, the 109-mer's nearest-neighbour spacing


def load(root):
    out = []
    for path in sorted(glob.glob(os.path.join(root, "[tz]_*", "reduced.npz"))):
        s = json.loads(str(np.load(path, allow_pickle=True)["summary"]))
        m = re.match(r"([tz])_L(\d+)_dt([\d.]+)_K(\d+)(?:_n(\d+))?", s["run"])
        s["T"], s["L"], s["dt_name"], s["K"], s["n_tag"] = m.group(1), float(m.group(2)), float(m.group(3)), float(m.group(4)), m.group(5)
        out.append(s)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root")
    parser.add_argument("--out", default=None)
    args = parser.parse_args()
    runs = load(args.root)
    by_key = {(r["T"], r["L"], r["dt_name"], r["n_tag"]): r for r in runs}
    lines = ["| T | lFace | dt (us) | substeps | finished | finite | 109 assembled | nn_max (nm) | bud (nm) | "
             "d bud vs dt/4 | E_bend (kT) | d E_bend vs dt/4 | E_bond (kT) | lift (nm) | min alt / lFace | "
             "edges / lFace | CG/step | steps/s (Mac, 1 thread, shared) | verdict |",
             "|" + "---|" * 19]
    for r in sorted(runs, key=lambda r: (r["T"], r["L"], r["dt_name"], r["n_tag"] or "")):
        ref = by_key.get((r["T"], r["L"], r["dt_name"] / 4.0, None))
        stable = (r["finite"] and r["finished"] and r["assembled_log"] == 109 and r["nn_max"][0] < 1.5 * SPACING)

        def rel(key):
            if ref is None or not np.isfinite(r[key][0]) or not np.isfinite(ref[key][0]) or ref[key][0] == 0:
                return None
            return (r[key][0] - ref[key][0]) / abs(ref[key][0])
        d_bud, d_bend = rel("bud"), rel("E_bend_kT")
        accurate = None if d_bud is None else (abs(d_bud) <= 0.05 and abs(d_bend) <= 0.05)
        verdict = ("unstable" if not stable else
                   "stable, no dt/4 reference" if accurate is None else
                   "stable, accurate" if accurate else "stable, inaccurate")
        fmt = lambda v, d=2: "nan" if v is None or not np.isfinite(v) else f"{v:.{d}f}"
        pct = lambda v: "--" if v is None else f"{100 * v:+.1f} %"
        lines.append(
            f"| {'T=1' if r['T'] == 't' else 'T->0'} | {r['L']:g} | {r['dt_name']:g} | {r['substeps']} | {'yes' if r['finished'] else 'NO'} | "
            f"{'yes' if r['finite'] else 'NO'} | {r['assembled_log']} | {fmt(r['nn_max'][0])} | "
            f"{fmt(r['bud'][0])} ± {fmt(r['bud'][1])} | {pct(d_bud)} | {fmt(r['E_bend_kT'][0], 0)} ± {fmt(r['E_bend_kT'][1], 0)} | "
            f"{pct(d_bend)} | {fmt(r['E_bond_kT'][0], 1)} | {fmt(r['lift'][0])} | {fmt(r['min_altitude_over_lface'])} | "
            f"{fmt(r['edge_min_over_lface'])}-{fmt(r['edge_max_over_lface'])} | {fmt(r['cg'][0], 0)} | "
            f"{fmt(r['steps_per_s'], 1)} | {verdict} |")
    text = "\n".join(lines)
    print(text)
    if args.out:
        with open(args.out, "w") as handle:
            handle.write(text + "\n")


if __name__ == "__main__":
    main()
