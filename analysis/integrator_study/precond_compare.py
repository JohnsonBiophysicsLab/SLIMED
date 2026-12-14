#!/usr/bin/env python3
"""The implicit lattice solve with and without its preconditioner (docs/integrator_options.md
section 9, docs/protein_assembly.md section 13).

    ~/anaconda3/bin/python precond_compare.py <root> [--ladder <ladder root>] [--window-us 960] [--out table.md]

<root> holds pairs of runs <name>_none and <name>_factor[...], the same input with
proteinAssemblyImplicitPreconditioner = none and = factor. Per run: wall time, mean
conjugate-gradient count per step over the whole run and over the window, the solver's counters
from the end of run.log (factor builds, solves stopped on negative curvature, solves stopped at the
iteration ceiling, steps cut at the cap), and the energies over the window as reduce_ladder.py
takes them. With --ladder, the _none run is also compared with the run of the same name made by
the binary of before the preconditioner: its assembly log must be the same file.
"""

import argparse
import filecmp
import os
import re

from reduce_ladder import read_run


def counters(path):
    log = open(os.path.join(path, "run.log"), errors="replace").read()
    out = {"builds": float("nan"), "soft": float("nan"), "ceiling": float("nan")}
    m = re.search(r"Implicit lattice solve: preconditioner (\w+), built (\d+) times, (\d+) solves stopped on (?:soft|negative) "
                  r"curvature; (\d+) solves stopped at", log)
    if m:
        out.update(builds=int(m.group(2)), soft=int(m.group(3)), ceiling=int(m.group(4)))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root")
    ap.add_argument("--ladder", default=None)
    ap.add_argument("--window-us", type=float, default=960.0)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    runs = {}
    for name in sorted(os.listdir(args.root)):
        path = os.path.join(args.root, name)
        if not os.path.exists(os.path.join(path, "time.txt")):
            continue
        m = re.match(r"(.*)_(none.*|factor.*)$", name)
        if not m:
            continue
        r = read_run(path)
        r.update(counters(path))
        r["variant"] = m.group(2)
        runs.setdefault(m.group(1), []).append(r)
    lines = ["| run | solver | sound | wall (s) | CG / step, whole run | CG / step, window | factor builds | negative-curvature stops | "
             "ceiling stops | steps at the cap | E_bend (pN nm) | E_bond | E_lattice | max bond stretch (nm) | "
             "lattice radius (nm) | same as the old binary |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for base in sorted(runs):
        members = sorted(runs[base], key=lambda r: (r["variant"] != "none", r["variant"]))
        for r in members:
            late = r["t"] > args.window_us
            whole = r["solver_iterations_mean"][1:].mean() if len(r["t"]) > 1 else float("nan")
            window = r["solver_iterations_mean"][late].mean() if late.any() else float("nan")
            stretch = r["max_bond_stretch"][late].max() if late.any() else float("nan")
            same = ""
            if args.ladder and r["variant"] == "none":
                old = os.path.join(args.ladder, base, "inputassembly.csv")
                if os.path.exists(old):
                    same = "yes" if filecmp.cmp(old, os.path.join(args.root, r["name"], "inputassembly.csv"),
                                                shallow=False) else "NO"
            lines.append(
                f"| {base} | {r['variant']} | {'yes' if r['finite'] else 'NO'} | {r['wall']:.0f} | {whole:.1f} | "
                f"{window:.1f} | {r['builds']:.0f} | {r['soft']:.0f} | {r['ceiling']:.0f} | {100 * r['capped']:.1f} % | "
                f"{r['E_bend']:.0f} ± {r['E_bend_sd']:.0f} | {r['E_bond_step']:.1f} | {r['E_lat_step']:.1f} | "
                f"{stretch:.2f} | {r['radius']:.2f} | {same} |")
    text = "\n".join(lines)
    print(text)
    if args.out:
        with open(args.out, "w") as handle:
            handle.write(text + "\n")


if __name__ == "__main__":
    main()
