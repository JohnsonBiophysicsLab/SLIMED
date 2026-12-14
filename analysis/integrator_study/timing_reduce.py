#!/usr/bin/env python3
"""Cost of a step at production scale, old lattice solve against new (docs/integrator_options.md
section 9.6): the table of the runs written by timing_make_runs.py and run by timing_job.sh.

    ~/anaconda3/bin/python timing_reduce.py <root>/runs [--window 3000] [--out table.md]

Per case and lattice size, for <case>_N<N>_old and _new:
  ms / step, hold     wall time per step over the last --window iterations, where the lattice is
                      complete and nothing is added (from timing.txt, the 2 s heartbeat)
  ms / step, growth   the same over the growth, between the first and the last subunit; one subunit
                      is added every proteinAssemblyAddInterval iterations there, so every addition
                      (new foot points for all, a new factor) is paid that often
  CG / step           conjugate-gradient iterations of the lattice solve per step over the window
  builds              factors built over the run (one per addition, plus the refreshes)
  cut                 share of all steps cut at proteinAssemblyImplicitMaxStep
  E_bond, E_lattice   means over the window (pN nm); stretch = the largest bond stretch there (nm)
A run that stopped early is reported up to where it got ("reached"), with the hold column empty.
"""

import argparse
import csv
import os
import re

import numpy as np


def read(path):
    out = {"name": os.path.basename(path)}
    params = {}
    with open(os.path.join(path, "input.params")) as handle:
        for line in handle:
            if "=" in line and not line.startswith("#"):
                key, value = line.split("=", 1)
                params[key.strip()] = value.strip()
    out["steps"] = int(params["maxIterations"])
    out["add"] = int(params["proteinAssemblyAddInterval"])
    beats = []
    with open(os.path.join(path, "timing.txt")) as handle:
        for line in handle:
            stamp, rest = line.split()
            beats.append((float(stamp), int(rest.split(",")[0])))
    out["beats"] = np.array(beats)
    time_txt = open(os.path.join(path, "time.txt")).read() if os.path.exists(os.path.join(path, "time.txt")) else ""
    m = re.search(r"exit (\d+) after (\d+) s on (\S+), (\d+) threads, load (\S+) -> (\S+),", time_txt)
    out["exit"], out["wall"], out["host"], out["threads"] = (int(m.group(1)), int(m.group(2)), m.group(3), int(m.group(4))) if m else (-1, float("nan"), "?", 0)
    out["load"] = f"{m.group(5)} -> {m.group(6)}" if m else "?"
    log = open(os.path.join(path, "run.log"), errors="replace").read()
    m = re.search(r"Implicit lattice step: (\d+) of (\d+) steps stopped", log)
    out["cut"] = int(m.group(1)) / int(m.group(2)) if m else float("nan")
    m = re.search(r"preconditioner (\w+), built (\d+) times, (\d+) solves stopped on negative curvature; (\d+) solves stopped at", log)
    out["builds"], out["negative"], out["ceiling"] = (int(m.group(2)), int(m.group(3)), int(m.group(4))) if m else (float("nan"),) * 3
    rows = list(csv.DictReader(open(os.path.join(path, "inputassembly.csv"))))
    rows = [r for r in rows if r.get("solver_iterations_mean") not in (None, "")]
    it = np.array([int(r["iteration"]) for r in rows])
    out["iteration"] = it
    for key in ("active", "E_bond", "E_lattice", "max_bond_stretch", "solver_iterations_mean"):
        out[key] = np.array([float(r[key]) for r in rows])
    out["reached"] = int(it[-1])
    out["subunits"] = int(out["active"][-1])
    out["finished"] = out["reached"] >= out["steps"] and out["exit"] == 0 and np.isfinite(out["E_lattice"][-1])
    return out


def rate(beats, lo, hi):
    """ms per step between the first heartbeat at or after iteration lo and the last at or before hi."""
    sel = beats[(beats[:, 1] >= lo) & (beats[:, 1] <= hi)]
    if len(sel) < 2 or sel[-1, 1] == sel[0, 1]:
        return float("nan")
    return 1000.0 * (sel[-1, 0] - sel[0, 0]) / (sel[-1, 1] - sel[0, 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root")
    ap.add_argument("--window", type=int, default=3000)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    cases = {}
    for name in sorted(os.listdir(args.root)):
        m = re.match(r"(.*)_N(\d+)_(old|new)$", name)
        path = os.path.join(args.root, name)
        if not m or not os.path.exists(os.path.join(path, "timing.txt")) or not os.path.exists(os.path.join(path, "inputassembly.csv")):
            continue
        try:
            r = read(path)
        except Exception as error:  # noqa: BLE001
            print(f"{name}: {error}")
            continue
        cases.setdefault((m.group(1), int(m.group(2))), {})[m.group(3)] = r
    lines = ["| case | subunits | solve | finished | reached (iteration, subunits) | ms / step, hold | ms / step, growth | CG / step | "
             "builds | cut | negative-curvature stops | ceiling stops | E_bond | E_lattice | stretch (nm) | host, threads, load |",
             "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    summary = ["| case | subunits | old, ms / step | new, ms / step | old / new | old / new, growth |", "|---|---|---|---|---|---|"]
    for (case, n) in sorted(cases):
        hold, growth = {}, {}
        for variant in ("old", "new"):
            r = cases[(case, n)].get(variant)
            if r is None:
                continue
            w0 = r["steps"] - args.window
            hold[variant] = rate(r["beats"], w0, r["steps"]) if r["finished"] else float("nan")
            grown = min(r["reached"], n * r["add"])
            growth[variant] = rate(r["beats"], r["add"], grown)
            late = r["iteration"] > w0 if r["finished"] else r["iteration"] > r["reached"] - 200
            lines.append(
                f"| {case} | {n} | {variant} | {'yes' if r['finished'] else 'NO'} | {r['reached']}, {r['subunits']} | "
                f"{hold[variant]:.1f} | {growth[variant]:.1f} | {r['solver_iterations_mean'][late].mean():.1f} | "
                f"{r['builds']:.0f} | {100 * r['cut']:.1f} % | {r['negative']:.0f} | {r['ceiling']:.0f} | "
                f"{r['E_bond'][late].mean():.0f} | {r['E_lattice'][late].mean():.0f} | {r['max_bond_stretch'][late].max():.2f} | "
                f"{r['host']}, {r['threads']}, {r['load']} |")
        if "old" in hold and "new" in hold:
            summary.append(f"| {case} | {n} | {hold['old']:.1f} | {hold['new']:.1f} | {hold['old'] / hold['new']:.2f} | "
                           f"{growth['old'] / growth['new']:.2f} |")
    text = "\n".join(lines) + "\n\n" + "\n".join(summary)
    print(text)
    if args.out:
        with open(args.out, "w") as handle:
            handle.write(text + "\n")


if __name__ == "__main__":
    main()
