#!/usr/bin/env python3
"""Table of the time-step ladder written by make_ladder.py (docs/integrator_options.md).

    ~/anaconda3/bin/python reduce_ladder.py <ladder root> [--out table.md]

Per run: whether it finished sound (every step written, energies finite, no bond stretched beyond
STRETCH_FAIL_NM), the wall time, the share of implicit lattice steps cut at
proteinAssemblyImplicitMaxStep, the mean conjugate-gradient count, and over the last third of the
run (t > 960 us, the lattice at 500 to 750 subunits) the bending, bond and lattice energies, the
largest bond stretch and the fitted radius of the lattice. The T -> 0 runs ("z_") follow one
deterministic trajectory, so their columns are differences from the smallest step of the same set.
"""

import argparse
import csv
import os
import re

import numpy as np

WINDOW_US = 960.0
STRETCH_FAIL_NM = 5.0   # the bond is 9 nm long and thermal stretches are 1.5 to 3 nm: beyond this a run has failed


def read_run(path):
    out = {"name": os.path.basename(path)}
    params = {}
    with open(os.path.join(path, "input.params")) as handle:
        for line in handle:
            if "=" in line and not line.startswith("#"):
                key, value = line.split("=", 1)
                params[key.strip()] = value.strip()
    dt = float(params["timeStep"])
    out["dt"] = dt
    out["substeps"] = int(params["meshForceSubsteps"])
    out["cap"] = float(params["proteinAssemblyImplicitMaxStep"])
    out["steps"] = int(params["maxIterations"])
    try:
        with open(os.path.join(path, "time.txt")) as handle:
            out["wall"] = float(re.search(r"after (\d+) s", handle.read()).group(1))
    except (OSError, AttributeError):
        out["wall"] = float("nan")
    log = open(os.path.join(path, "run.log"), errors="replace").read() if os.path.exists(os.path.join(path, "run.log")) else ""
    m = re.search(r"Implicit lattice step: (\d+) of (\d+) steps stopped", log)
    out["capped"] = int(m.group(1)) / int(m.group(2)) if m else float("nan")
    m = re.search(r"Protein assembly: (\d+) of", log)
    out["assembled"] = int(m.group(1)) if m else -1
    # the assembly log: one row per frame
    rows = list(csv.DictReader(open(os.path.join(path, "inputassembly.csv"))))
    t = np.array([int(r["iteration"]) * dt for r in rows])
    get = lambda key: np.array([float(r[key]) for r in rows])  # noqa: E731
    out["t"] = t
    for key in ("active", "E_bond", "E_lattice", "centroid_z", "max_bond_stretch", "solver_iterations_mean"):
        out[key] = get(key)
    # the energies, one row per step (the first two lines are the header and the start)
    energy = np.genfromtxt(os.path.join(path, "EnergyForce.csv"), delimiter=",", skip_header=1, invalid_raise=False)
    energy = energy[np.all(np.isfinite(energy), axis=1)] if energy.ndim == 2 else energy.reshape(1, -1)
    out["energy_rows"] = len(energy)
    out["finite"] = bool(len(energy) >= out["steps"] and abs(energy[-1, 6]) < 1e7 and "nan" not in log[-3000:].lower()
                         and np.nanmax(out["max_bond_stretch"]) <= STRETCH_FAIL_NM)
    te = np.arange(len(energy)) * dt
    late = te > WINDOW_US
    out["E_bend"] = energy[late, 0].mean() if late.any() else float("nan")
    out["E_bend_sd"] = energy[late, 0].std() if late.any() else float("nan")
    out["E_bond_step"] = energy[late, 3].mean() if late.any() else float("nan")
    out["E_lat_step"] = energy[late, 5].mean() if late.any() else float("nan")
    out["E_bend_end"] = energy[-1, 0]
    # the lattice at the last frame: fitted sphere
    try:
        last = {}
        with open(os.path.join(path, "inputproteins.csv")) as handle:
            reader = csv.reader(handle)
            next(reader)
            for row in reader:
                last.setdefault(int(row[0]), []).append((float(row[2]), float(row[3]), float(row[4])))
        pts = np.array(last[max(last)])
        A = np.c_[2 * pts, np.ones(len(pts))]
        sol = np.linalg.lstsq(A, (pts ** 2).sum(1), rcond=None)[0]
        out["radius"] = float(np.sqrt(sol[3] + (sol[:3] ** 2).sum()))
    except Exception:  # noqa: BLE001
        out["radius"] = float("nan")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("root")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    runs = []
    for name in sorted(os.listdir(args.root)):
        if os.path.exists(os.path.join(args.root, name, "time.txt")):
            try:
                runs.append(read_run(os.path.join(args.root, name)))
            except Exception as error:  # noqa: BLE001
                print(f"{name}: {error}")
    lines = []

    def group(r):
        return re.sub(r"_dt[0-9.]+", "", r["name"])

    groups = {}
    for r in runs:
        groups.setdefault(group(r), []).append(r)
    # the capv groups borrow the fixed-cap runs at dt <= 0.06 as their reference
    for g, members in groups.items():
        if g.endswith("_capv"):
            members.extend(x for x in groups.get(g[:-5], []) if x["dt"] <= 0.06)
    lines.append("| set | dt (us) | wall substeps | cap (nm) | sound | subunits | wall (s) | wall s per ms | steps cut at the cap | CG / step, last frames | "
                 "E_bend (pN nm) | E_bond | E_lattice | max bond stretch (nm) | lattice radius (nm) |")
    lines.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for g in sorted(groups):
        members = sorted(groups[g], key=lambda r: r["dt"])
        ref = members[0]
        cold = g.startswith("z_")
        for r in members:
            late = r["t"] > WINDOW_US
            cgs = r["solver_iterations_mean"][late].mean() if late.any() else float("nan")
            stretch = r["max_bond_stretch"][late].max() if late.any() else float("nan")
            if cold and r is not ref:
                def rel(key):
                    return f"{100 * (r[key] / ref[key] - 1):+.1f} %"
                e = f"{rel('E_bend')} | {rel('E_bond_step')} | {rel('E_lat_step')}"
            else:
                e = f"{r['E_bend']:.0f} ± {r['E_bend_sd']:.0f} | {r['E_bond_step']:.0f} | {r['E_lat_step']:.0f}"
            sim_ms = r["steps"] * r["dt"] / 1000.0
            lines.append(f"| {g} | {r['dt']:g} | {r['substeps']} | {r['cap']:.3g} | {'yes' if r['finite'] else 'NO'} | {r['assembled']} | "
                         f"{r['wall']:.0f} | {r['wall'] / sim_ms:.0f} | {100 * r['capped']:.0f} % | {cgs:.0f} | {e} | {stretch:.2f} | {r['radius']:.1f} |")
    text = "\n".join(lines)
    print(text)
    if args.out:
        with open(args.out, "w") as handle:
            handle.write(text + "\n")


if __name__ == "__main__":
    main()
