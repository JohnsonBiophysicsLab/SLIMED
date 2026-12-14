#!/usr/bin/env python3
"""Is the surface bond independent of the mesh? lFace 10 against lFace 20, both bindings.

    python mesh_report.py <surface_binding root> <implicit_assembly/production_long> [--out <dir>]
                          [--window 10000,20000] [--skip-reduce]

<surface_binding root> holds benchmark/ (lFace 20, make_runs.py --set benchmark) and mesh/
(lFace 10 with the surface bond and the second lFace 20 seed, --set mesh). The vertex-bond
partners are the campaign's production_long runs. Every run is the same 109-mer on the 300 nm
clamped sheet; the columns are those of report.py, over the same window (default 10-20 ms).

Writes <out>/mesh_table.md, <out>/mesh.json, <out>/mesh_cap_vs_stiffness.png (cap above rim and
bond energy against lattice stiffness, one line per mesh and binding), <out>/mesh_series.png
(cap above rim against time at K 1000, every seed) and, with --profile (a minute or two),
<out>/mesh_profile.png and mesh_profile.md: the time-averaged drop of the limit surface below its
apex against the distance from the lattice axis for the four K 1000 runs, with the 59 nm sphere a
membrane one bond length outside the 50 nm lattice would be, and for the surface-bound runs the
drop of the outer foot points (rho > 19 nm) below the inner ones (rho < 6 nm), which samples the
same 109 points of the membrane on either mesh.
"""

import argparse
import json
import os
import subprocess
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from protein_assembly_limit_surface import AssemblyLimitRun  # noqa: E402
from report import (BLUE, GRID, INK, INK2, ORANGE, SURFACE, binding_statistics, pm, reduced,  # noqa: E402,F401
                    style)

STIFFNESSES = (100, 1000, 10000)


def catalogue(root, reference):
    """(binding, lFace, K, seed) -> run directory."""
    runs = {}
    for K in STIFFNESSES:
        runs[("surface", 20, K, 1)] = os.path.join(root, "benchmark", f"surface_K{K}")
        runs[("surface", 10, K, 1)] = os.path.join(root, "mesh", f"L10_surface_K{K}")
        for lface in (10, 20):
            runs[("vertex", lface, K, 1)] = os.path.join(reference, f"L{lface}", f"p_L{lface}_K{K}")
    runs[("surface", 20, 1000, 2)] = os.path.join(root, "mesh", "L20_surface_K1000_s2")
    runs[("surface", 10, 1000, 2)] = os.path.join(root, "mesh", "L10_surface_K1000_s2")
    for lface in (10, 20):
        runs[("vertex", lface, 1000, 2)] = os.path.join(reference, f"L{lface}", f"p_L{lface}_K1000_s2")
    return runs


def radial_profile(directory, lface, window, edges, stride=5):
    """Mean over the window of (apex - limit surface height) in rings about the lattice axis, and
    for a surface-bound run the drop of the outer foot points below the inner ones, per frame."""
    run = AssemblyLimitRun(directory, "input", depth=3 if lface >= 15 else 2)
    pc = run.protein_columns
    t = run.frame_iterations * run.dt
    frames = [k for k in range(run.n_frames) if window[0] <= t[k] <= window[1]][::stride]
    profile, foot = [], []
    for k in frames:
        rows = run.proteins_at(k)
        p = rows[:, [pc["x"], pc["y"], pc["z"]]]
        centre = p.mean(axis=0)
        limit = run.limit_points(k)
        rho = np.hypot(limit[:, 0] - centre[0], limit[:, 1] - centre[1])
        ring = np.digitize(rho, edges) - 1
        apex = limit[rho < 5.0, 2].mean()
        profile.append([apex - limit[ring == b, 2].mean() if (ring == b).any() else np.nan
                        for b in range(len(edges) - 1)])
        if "bound_x" in pc:
            bound = rows[:, [pc["bound_x"], pc["bound_y"], pc["bound_z"]]]
            brho = np.hypot(bound[:, 0] - centre[0], bound[:, 1] - centre[1])
            foot.append((bound[brho < 6.0, 2].mean() - bound[brho > 19.0, 2].mean(), brho.max(),
                         brho[brho < 6.0].mean(), np.sqrt((brho[brho > 19.0] ** 2).mean())))
    return np.nanmean(np.array(profile), axis=0), (np.array(foot) if foot else None), len(frames)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root")
    parser.add_argument("reference")
    parser.add_argument("--out", default=None)
    parser.add_argument("--window", default="10000,20000")
    parser.add_argument("--skip-reduce", action="store_true")
    parser.add_argument("--profile", action="store_true")
    args = parser.parse_args()
    out = args.out or args.root
    os.makedirs(out, exist_ok=True)
    window = tuple(float(v) for v in args.window.split(","))

    rows = {}
    for key, directory in catalogue(args.root, args.reference).items():
        if not os.path.exists(os.path.join(directory, "inputassembly.csv")):
            continue
        fresh = os.path.join(args.root, "") in os.path.join(directory, "")
        if fresh and not args.skip_reduce:
            subprocess.run([sys.executable, os.path.join(HERE, "..", "implicit_assembly", "reduce.py"), directory],
                           check=True, stdout=subprocess.DEVNULL)
        if not os.path.exists(os.path.join(directory, "reduced.npz")):
            continue
        probe = reduced(directory, (0.0, 1e12))
        own = window if probe["t_end"] >= 0.999 * window[1] else (0.5 * probe["t_end"], probe["t_end"])
        r = reduced(directory, own)
        r["binding_rule"], r["lFace"], r["K"], r["seed"] = key
        r["window"], r["directory"] = own, directory
        r["binding"], _ = binding_statistics(directory, own)
        rows[key] = r

    order = sorted(rows, key=lambda k: (k[2], k[1], k[0] != "vertex", k[3]))
    header = ["K", "lFace", "bond", "seed", "window (ms)", "cap above rim (nm)", "bud above far field (nm)",
              "E_bond (kT)", "E_lattice (kT)", "E_bend (kT)", "binding sites of 109", "most monomers on one site",
              "bond length (nm)", "bond tilt (deg)", "lattice sphere radius (nm)", "steps/s", "assembled", "finite"]
    lines = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    for key in order:
        r, b = rows[key], rows[key]["binding"]
        lines.append("| " + " | ".join([
            f"{r['K']}", f"{r['lFace']}", r["binding_rule"], f"{r['seed']}",
            f"{r['window'][0] / 1000:g}-{r['window'][1] / 1000:g}", pm(r["cap"]), pm(r["bud"]),
            pm(r["E_bond"], 1), pm(r["E_lattice"], 1), pm(r["E_bend"], 0),
            f"{b['sites'][0]:.1f}", f"{b['max_share'][0]:.1f}", f"{b['bond'][0]:.2f} ± {b['bond_std'][0]:.2f}",
            f"{b['tilt'][0]:.1f}", pm(b["radius"], 1),
            "n/a" if not np.isfinite(r["steps_per_s"]) else f"{r['steps_per_s']:.0f}",
            f"{r['active']} of 109", "yes" if r["finite"] else "NO"]) + " |")
    with open(os.path.join(out, "mesh_table.md"), "w") as handle:
        handle.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    with open(os.path.join(out, "mesh.json"), "w") as handle:
        json.dump([{k: v for k, v in rows[key].items() if k != "series"} for key in order], handle, indent=1,
                  default=float)

    # Colour is the binding rule (the entity); the mesh is the line style and the marker fill.
    style()
    colour = {"vertex": ORANGE, "surface": BLUE}
    dash = {10: "-", 20: (0, (5, 3))}
    expected = 59.0 - np.sqrt(59.0 ** 2 - 23.3 ** 2)

    # ---- cap height and bond energy against stiffness
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 4.0))
    for ax, quantity, ylabel in ((axes[0], "cap", "cap above its own rim (nm)"),
                                 (axes[1], "E_bond", "bond energy (kT)")):
        for rule in ("vertex", "surface"):
            for lface in (10, 20):
                ks = [K for K in STIFFNESSES if (rule, lface, K, 1) in rows]
                if not ks:
                    continue
                mean = [rows[(rule, lface, K, 1)][quantity][0] for K in ks]
                std = [rows[(rule, lface, K, 1)][quantity][1] for K in ks]
                ax.errorbar(ks, mean, yerr=std, color=colour[rule], ls=dash[lface], lw=2.0, marker="o", ms=8,
                            mfc=colour[rule] if lface == 10 else SURFACE, mec=colour[rule], mew=1.6,
                            elinewidth=1.0, capsize=0, label=f"{rule} bond, lFace {lface}")
                second = rows.get((rule, lface, 1000, 2))
                if second:
                    ax.plot([1000 * 1.18], [second[quantity][0]], ls="none", marker="D", ms=6,
                            mfc=colour[rule] if lface == 10 else SURFACE, mec=colour[rule], mew=1.4)
        ax.set_xscale("log")
        ax.set_xticks(STIFFNESSES)
        ax.set_xticklabels([f"{K:g}" for K in STIFFNESSES])
        ax.minorticks_off()
        ax.set_xlim(60, 17000)
        ax.set_xlabel("lattice stiffness K")
        ax.set_ylabel(ylabel)
    axes[0].axhline(expected, color=INK2, lw=0.8, ls=(0, (2, 2)))
    axes[0].annotate("59 nm sphere", xy=(62, expected), xytext=(0, 4), textcoords="offset points",
                     fontsize=7.5, color=INK2)
    axes[1].set_ylim(bottom=0)
    axes[0].legend(loc="lower right", fontsize=8)
    fig.suptitle("109-mer on a 300 nm sheet, 10-20 ms: two meshes, two binding rules "
                 "(bars: std over frames; diamonds: second seed)", x=0.01, ha="left", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "mesh_cap_vs_stiffness.png"), dpi=160)

    # ---- cap height against time at K 1000, every seed
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.8), sharey=True)
    for ax, rule in zip(axes, ("vertex", "surface")):
        for lface in (20, 10):
            for seed in (1, 2):
                r = rows.get((rule, lface, 1000, seed))
                if not r:
                    continue
                S = r["series"]
                keep = S["t"] <= window[1]
                ax.plot(S["t"][keep] / 1000.0, S["cap"][keep], color=colour[rule], lw=1.1,
                        alpha=1.0 if lface == 10 else 0.45,
                        label=f"lFace {lface} (2 seeds)" if seed == 1 else None)
        ax.axhline(expected, color=INK2, lw=0.8, ls=(0, (2, 2)))
        ax.set_xlabel("time (ms)")
        ax.set_title(f"{rule} bond", loc="left", fontsize=10)
        ax.legend(loc="lower right", fontsize=8)
    axes[0].set_ylabel("cap above its own rim (nm)")
    axes[0].annotate("59 nm sphere", xy=(0.0, expected), xytext=(0, 4), textcoords="offset points",
                     fontsize=7.5, color=INK2)
    fig.suptitle("K 1000: cap height against time on the two meshes", x=0.01, ha="left", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "mesh_series.png"), dpi=160)

    # ---- the membrane's profile under and around the lattice
    if args.profile:
        edges = np.arange(0.0, 62.5, 2.5)
        mid = 0.5 * (edges[1:] + edges[:-1])
        sphere = 59.0 - np.sqrt(np.clip(59.0 ** 2 - mid ** 2, 0.0, None))
        fig, ax = plt.subplots(figsize=(6.4, 4.2))
        notes = ["| run | frames | drop of the outer foot points below the inner (nm) | the same on a 59 nm sphere (nm) "
                 "| outermost foot point (nm from the axis) |", "|---|---|---|---|---|"]
        table = {"rho": mid, "sphere 59 nm": sphere}
        edge = None
        for rule in ("vertex", "surface"):
            for lface in (10, 20):
                for K in STIFFNESSES:
                    r = rows.get((rule, lface, K, 1))
                    if not r or (K != 1000 and rule == "vertex"):
                        continue
                    profile, foot, count = radial_profile(r["directory"], lface, window, edges)
                    if foot is not None:
                        on_sphere = (np.sqrt(59.0 ** 2 - foot[:, 2].mean() ** 2)
                                     - np.sqrt(59.0 ** 2 - foot[:, 3].mean() ** 2))
                        notes.append(f"| {rule} bond, lFace {lface}, K {K} | {count} | {foot[:, 0].mean():.2f} ± "
                                     f"{foot[:, 0].std():.2f} | {on_sphere:.2f} | {foot[:, 1].mean():.1f} |")
                        edge = foot[:, 1].mean() if K == 1000 else edge
                    if K != 1000:
                        continue
                    table[f"{rule} bond, lFace {lface}"] = profile
                    ax.plot(mid, -profile, color=colour[rule], ls=dash[lface], lw=2.0,
                            label=f"{rule} bond, lFace {lface}")
        inside = mid < 45.0
        ax.plot(mid[inside], -sphere[inside], color=INK2, lw=0.9, ls=(0, (2, 2)), label="59 nm sphere")
        if edge:
            ax.axvline(edge, color=GRID, lw=1.0)
            ax.annotate("outermost bond", xy=(edge, -9.6), xytext=(4, 0), textcoords="offset points",
                        fontsize=7.5, color=INK2)
        ax.set_xlim(0, 60)
        ax.set_ylim(-10, 0.4)
        ax.set_xlabel("distance from the lattice axis (nm)")
        ax.set_ylabel("limit surface below its apex (nm)")
        ax.legend(loc="lower left", fontsize=8)
        ax.set_title("K 1000, mean over 10-20 ms: the membrane under and around the lattice", loc="left",
                     fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(out, "mesh_profile.png"), dpi=160)
        names = list(table)
        lines = ["| " + " | ".join(names) + " |", "|" + "---|" * len(names)]
        lines += ["| " + " | ".join(f"{table[n][j]:.2f}" for n in names) + " |" for j in range(len(mid))]
        with open(os.path.join(out, "mesh_profile.md"), "w") as handle:
            handle.write("\n".join(notes) + "\n\n" + "\n".join(lines) + "\n")
        print("\n".join(notes))
    return 0


if __name__ == "__main__":
    sys.exit(main())
