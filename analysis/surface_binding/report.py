#!/usr/bin/env python3
"""Table and figures of the surface-binding benchmark.

    python report.py <benchmark root> [--reference <implicit_assembly/production_long>] [--out <dir>]
                     [--window 10000,20000] [--skip-reduce]

Reduces every run under <benchmark root> with analysis/implicit_assembly/reduce.py (reduced.npz;
works on a run in progress), then for each run and over the time window (default 10-20 ms, the
second half of the benchmark; a shorter run uses its own second half and says so) reports

  cap     height of the limit surface over the lattice centre above its own rim, nm (the converged
          observable of the implicit-assembly campaign)
  bud, rim  the two it is the difference of, above the far field
  E_bond, E_lattice, E_bend, in kT
  sites   distinct membrane points the 109 monomers are bonded to, and the most monomers on one
  bond    bond length (rest 9 nm) and its tilt against the monomer's own normal
  radius  radius of the sphere fitted through the monomers (50 nm as built), and the sagitta
  steps/s

and, where --reference is given, the same numbers over the same window for the campaign's
vertex-bound lFace 10 and 20 runs. Writes <out>/benchmark_table.md, <out>/benchmark_series.png
(cap and E_bond against time), <out>/binding_sites.png (top view of the last frame: every monomer,
its bond and the point it ends on, vertex against surface) and <out>/benchmark.json.
"""

import argparse
import glob
import json
import os
import subprocess
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from protein_assembly_limit_surface import read_frames, read_params, read_proteins  # noqa: E402

KT = 4.17
# Categorical slots of the reference palette (dataviz skill), by entity: the binding rule.
BLUE, ORANGE, GREEN, VIOLET = "#2a78d6", "#eb6834", "#1baf7a", "#8a5fd0"
INK, INK2, GRID, SURFACE = "#0b0b0b", "#52514e", "#e6e5e1", "#fcfcfb"

LABELS = {
    "vertex_K1000": "vertex bond, K 1000",
    "surface_K100": "surface bond, K 100",
    "surface_K1000": "surface bond, K 1000",
    "surface_K10000": "surface bond, K 10000",
    "surface_K1000_res1": "surface bond, 1 interval per edge, K 1000",
    "surface_K1000_res4": "surface bond, 4 intervals per edge, K 1000",
    "surface_K1000_flip": "surface bond, edge flips, K 1000",
    "vertex_K1000_flip": "vertex bond, edge flips, K 1000",
}
ORDER = list(LABELS)


def style():
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "axes.edgecolor": GRID,
        "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
        "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False,
        "axes.spines.right": False, "font.size": 10, "legend.frameon": False,
    })


def sphere_fit(points):
    """Algebraic least-squares sphere through the points: centre and radius."""
    A = np.c_[2.0 * points, np.ones(len(points))]
    b = (points ** 2).sum(axis=1)
    solution, *_ = np.linalg.lstsq(A, b, rcond=None)
    centre = solution[:3]
    return centre, float(np.sqrt(solution[3] + centre @ centre))


def binding_statistics(directory, window, prefix="input"):
    """Per-frame bond geometry over the window, from the protein and mesh trajectories."""
    params = read_params(os.path.join(directory, "input.params"))
    dt = float(params["timeStep"])
    interval = int(params["meshpointOutputInterval"])
    columns, data = read_proteins(os.path.join(directory, f"{prefix}proteins.csv"))
    surface = "bound_x" in columns
    frames = None if surface else read_frames(os.path.join(directory, f"meshpoint{prefix}.csv"))
    iterations = np.unique(data[:, columns["iteration"]])
    out = {k: [] for k in ("sites", "max_share", "bond", "bond_std", "tilt", "radius", "sagitta")}
    last = None
    for it in iterations:
        t = it * dt
        if t < window[0] or t > window[1]:
            continue
        rows = data[data[:, columns["iteration"]] == it]
        if len(rows) < 109:
            continue
        p = rows[:, [columns["x"], columns["y"], columns["z"]]]
        normal = rows[:, [columns["nx"], columns["ny"], columns["nz"]]]
        if surface:
            bound = rows[:, [columns["bound_x"], columns["bound_y"], columns["bound_z"]]]
            keys = np.round(bound, 6)
        else:
            k = int(round(it / interval))
            if k >= len(frames):
                continue
            vertex = rows[:, columns["vertex"]].astype(int)
            bound = frames[k][vertex]
            keys = vertex.reshape(-1, 1)
        _, counts = np.unique(keys, axis=0, return_counts=True)
        vector = bound - p
        length = np.linalg.norm(vector, axis=1)
        cosine = np.clip((vector * normal).sum(axis=1) / length, -1.0, 1.0)
        _, radius = sphere_fit(p)
        out["sites"].append(len(counts))
        out["max_share"].append(counts.max())
        out["bond"].append(length.mean())
        out["bond_std"].append(length.std())
        out["tilt"].append(np.degrees(np.arccos(cosine)).mean())
        out["radius"].append(radius)
        out["sagitta"].append(p[:, 2].max() - p[:, 2].min())
        last = dict(p=p, bound=bound, t=t)
    return {k: (float(np.mean(v)), float(np.std(v))) if v else (np.nan, np.nan) for k, v in out.items()}, last


def reduced(directory, window):
    z = np.load(os.path.join(directory, "reduced.npz"), allow_pickle=True)
    summary = json.loads(str(z["summary"]))
    t = z["t"]
    mask = (t >= window[0]) & (t <= window[1])
    cap = z["bud"] - z["rim"]

    def stat(v):
        v = v[mask]
        v = v[np.isfinite(v)]
        return (float(v.mean()), float(v.std())) if v.size else (np.nan, np.nan)

    E_bend = z["E_bend"]
    interval = int(z["frame_interval"])
    tb = np.arange(len(E_bend)) * interval * summary["dt"]
    mb = (tb >= window[0]) & (tb <= window[1])
    return {
        "t_end": float(t[-1]), "cap": stat(cap), "bud": stat(z["bud"]), "rim": stat(z["rim"]),
        "lift": stat(z["lift"]), "E_bond": tuple(x / KT for x in stat(z["E_bond"])),
        "E_lattice": tuple(x / KT for x in stat(z["E_lattice"])),
        "E_bend": (float(E_bend[mb].mean() / KT), float(E_bend[mb].std() / KT)) if mb.any() else (np.nan, np.nan),
        "steps_per_s": summary["steps_per_s"], "finite": summary["finite"], "complete": summary["complete"],
        "active": summary["active_last"], "min_alt": summary["min_altitude_over_lface"],
        "series": {"t": t, "cap": cap, "E_bond": z["E_bond"] / KT, "bud": z["bud"]},
    }


def pm(value, digits=2):
    mean, std = value
    return "n/a" if not np.isfinite(mean) else f"{mean:.{digits}f} ± {std:.{digits}f}"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root")
    parser.add_argument("--reference", default=None)
    parser.add_argument("--out", default=None)
    parser.add_argument("--window", default="10000,20000")
    parser.add_argument("--skip-reduce", action="store_true")
    args = parser.parse_args()
    out = args.out or args.root
    os.makedirs(out, exist_ok=True)
    window = tuple(float(v) for v in args.window.split(","))

    rows = []
    lasts = {}
    for name in ORDER:
        directory = os.path.join(args.root, name)
        if not os.path.exists(os.path.join(directory, "inputassembly.csv")):
            continue
        if not args.skip_reduce:
            subprocess.run([sys.executable, os.path.join(HERE, "..", "implicit_assembly", "reduce.py"), directory],
                           check=True, stdout=subprocess.DEVNULL)
        probe = reduced(directory, (0.0, 1e12))
        own = window if probe["t_end"] >= 0.75 * window[1] else (0.5 * probe["t_end"], probe["t_end"])
        r = reduced(directory, own)
        r["name"], r["label"], r["window"], r["lFace"] = name, LABELS[name], own, 20
        r["binding"], lasts[name] = binding_statistics(directory, own)
        rows.append(r)

    if args.reference:
        for lface in (10, 20):
            paths = [os.path.join(args.reference, f"L{lface}", f"p_L{lface}_K1000{tag}", "reduced.npz") for tag in ("", "_s2")]
            for path in [q for q in paths if os.path.exists(q)]:
                directory = os.path.dirname(path)
                r = reduced(directory, window)
                r["name"] = os.path.basename(directory)
                seed = " (seed 2)" if r["name"].endswith("_s2") else ""
                r["label"] = f"campaign, vertex bond, lFace {lface}, K 1000{seed}"
                r["window"], r["lFace"] = window, lface
                r["binding"], _ = binding_statistics(directory, window)
                rows.append(r)

    header = ["run", "lFace", "window (ms)", "cap above rim (nm)", "bud above far field (nm)", "rim (nm)",
              "E_bond (kT)", "E_lattice (kT)", "E_bend (kT)", "binding sites of 109", "most monomers on one site",
              "bond length (nm)", "bond tilt (deg)", "lattice sphere radius (nm)", "lattice sagitta (nm)",
              "steps/s", "assembled", "finite"]
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for r in rows:
        b = r["binding"]
        lines.append("| " + " | ".join([
            r["label"], f"{r['lFace']}", f"{r['window'][0] / 1000:g}-{r['window'][1] / 1000:g}", pm(r["cap"]), pm(r["bud"]),
            pm(r["rim"]), pm(r["E_bond"], 1), pm(r["E_lattice"], 1), pm(r["E_bend"], 0),
            f"{b['sites'][0]:.1f}", f"{b['max_share'][0]:.1f}", f"{b['bond'][0]:.2f} ± {b['bond_std'][0]:.2f}",
            f"{b['tilt'][0]:.1f}", pm(b["radius"], 1), pm(b["sagitta"]),
            "n/a" if not np.isfinite(r["steps_per_s"]) else f"{r['steps_per_s']:.0f}",
            f"{r['active']} of 109", "yes" if r["finite"] else "NO"]) + " |")
    with open(os.path.join(out, "benchmark_table.md"), "w") as handle:
        handle.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    with open(os.path.join(out, "benchmark.json"), "w") as handle:
        json.dump([{k: v for k, v in r.items() if k != "series"} for r in rows], handle, indent=1, default=float)

    # ---- cap height and bond energy against time: the two binding rules and the fine-mesh reference
    style()
    byname = {r["name"]: r for r in rows}
    shown = [("vertex_K1000", ORANGE, "vertex bond, lFace 20"), ("surface_K1000", BLUE, "surface bond, lFace 20")]
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.8))
    for ax, key, ylabel in ((axes[0], "cap", "cap above its own rim (nm)"), (axes[1], "E_bond", "bond energy (kT)")):
        reference = [r for r in rows if r["lFace"] == 10]
        for i, r in enumerate(reference):
            S = r["series"]
            keep = S["t"] <= window[1]
            ax.plot(S["t"][keep] / 1000.0, S[key][keep], color=INK2, lw=0.9, alpha=0.55,
                    label="vertex bond, lFace 10 (campaign, 2 seeds)" if i == 0 else None)
        for name, colour, label in shown:
            if name in byname:
                S = byname[name]["series"]
                ax.plot(S["t"] / 1000.0, S[key], color=colour, lw=1.4, label=label)
        ax.set_xlabel("time (ms)")
        ax.set_ylabel(ylabel)
    # The geometric expectation: a membrane one bond length outside the 50 nm lattice is a
    # sphere of radius 59 nm, whose sagitta over the lattice's 23.3 nm radius is 4.8 nm.
    expected = 59.0 - np.sqrt(59.0 ** 2 - 23.3 ** 2)
    axes[0].axhline(expected, color=INK2, lw=0.8, ls=(0, (4, 3)))
    axes[0].annotate("59 nm sphere", xy=(-0.6, expected), xytext=(0, 4),
                     textcoords="offset points", fontsize=7.5, color=INK2)
    axes[0].legend(loc="lower right", fontsize=8)
    fig.suptitle("109-mer on a 300 nm sheet, K 1000: a 20 nm mesh with the bond on the vertex and on the surface",
                 x=0.01, ha="left", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "benchmark_series.png"), dpi=160)

    # ---- where the bonds end: top view of the last frame
    pair = [(n, c) for n, c in (("vertex_K1000", ORANGE), ("surface_K1000", BLUE)) if lasts.get(n)]
    if pair:
        fig, axes = plt.subplots(1, len(pair), figsize=(4.9 * len(pair), 4.9), squeeze=False)
        for ax, (name, colour) in zip(axes[0], pair):
            last = lasts[name]
            p, bound = last["p"], last["bound"]
            centre = p[:, :2].mean(axis=0)
            for a, b in zip(p, bound):
                ax.plot([a[0] - centre[0], b[0] - centre[0]], [a[1] - centre[1], b[1] - centre[1]],
                        color=colour, lw=0.7, alpha=0.6)
            ax.scatter(p[:, 0] - centre[0], p[:, 1] - centre[1], s=14, color=INK2, zorder=3, label="monomer")
            sites = np.unique(np.round(bound, 6), axis=0)
            ax.scatter(sites[:, 0] - centre[0], sites[:, 1] - centre[1], s=34, facecolor=SURFACE, edgecolor=colour,
                       linewidth=1.6, zorder=4, label="point of the membrane it is bonded to")
            ax.set_aspect("equal")
            ax.set_xlim(-36, 36)
            ax.set_ylim(-36, 36)
            ax.set_xlabel("x (nm)")
            ax.set_ylabel("y (nm)")
            ax.set_title(f"{LABELS[name].split(',')[0]}: {len(sites)} binding sites for 109 monomers",
                         loc="left", fontsize=10)
        axes[0, 0].legend(loc="lower left", fontsize=8)
        fig.suptitle(f"Top view at {lasts[pair[0][0]]['t'] / 1000:.0f} ms, lFace 20 nm", x=0.01, ha="left", fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(out, "binding_sites.png"), dpi=160)
    return 0


if __name__ == "__main__":
    sys.exit(main())
