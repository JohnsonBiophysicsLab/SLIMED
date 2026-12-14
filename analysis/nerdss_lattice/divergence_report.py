#!/usr/bin/env python3
"""How a NERDSS-lattice run ended: one figure of six panels.

    python divergence_report.py <run directory> [--output figure.png] [--crossed-ms 110]

<run directory> is a local copy made by `cluster.sh frames`, plus, for the lower row,
    EnergyForce_tail.csv   the header and the last rows of the run's EnergyForce.csv (one row a step)
    inputvertex_final.csv  the vertices as the driver wrote them when it stopped
Top row, over the whole run: the bond and lattice energies (inputassembly.csv), the share of
bonds turned more than 90 degrees from their subunit's own normal, the radius of the sphere fitted
to the lattice. Bottom row, the end: the energy terms over the last logged steps, the mesh in the
last saved frame and the mesh as the driver left it, both seen along y.
"""

import argparse
import csv
import os

import numpy as np

BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
INK, SECONDARY, MUTED, GRID, AXIS, SURFACE = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"


def read_param(path, key, cast=float):
    for line in open(path):
        parts = line.split("=")
        if len(parts) == 2 and parts[0].strip() == key:
            return cast(parts[1].strip())
    raise KeyError(key)


def fitted_radius(points):
    a = np.c_[2 * points, np.ones(len(points))]
    sol = np.linalg.lstsq(a, (points ** 2).sum(1), rcond=None)[0]
    return float(np.sqrt(sol[3] + sol[:3] @ sol[:3]))


def per_frame(run):
    """iteration -> (subunits, share of bonds past 90 degrees, fitted lattice radius)."""
    out, rows, current = {}, [], None

    def close():
        if current is None or len(rows) < 30:
            return
        a = np.array(rows)
        m, n, b = a[:, 0:3], a[:, 3:6], a[:, 6:9]
        d = b - m
        cos = (d * n).sum(1) / np.linalg.norm(d, axis=1)
        out[current] = (len(a), float((cos < 0).mean()), fitted_radius(m))

    with open(os.path.join(run, "inputproteins.csv")) as handle:
        reader = csv.reader(handle)
        header = next(reader)
        col = {name: i for i, name in enumerate(header)}
        pick = [col[c] for c in ("x", "y", "z", "nx", "ny", "nz", "bound_x", "bound_y", "bound_z")]
        for row in reader:
            if len(row) != len(header):
                continue
            it = int(row[0])
            if it != current:
                close()
                rows, current = [], it
            rows.append([float(row[i]) for i in pick])
        close()
    return out


def wireframe(ax, points, faces, color, lw):
    from matplotlib.collections import LineCollection
    edges = np.r_[faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [2, 0]]]
    edges = np.unique(np.sort(edges, axis=1), axis=0)
    segs = np.stack([points[edges[:, 0]][:, [0, 2]], points[edges[:, 1]][:, [0, 2]]], axis=1)
    ax.add_collection(LineCollection(segs, colors=color, linewidths=lw))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run")
    ap.add_argument("--output", default=None)
    ap.add_argument("--crossed-ms", type=float, default=None,
                    help="mark this time in the top row (where the plain-bond run went through the membrane)")
    args = ap.parse_args()
    run = args.run
    name = os.path.basename(os.path.normpath(run))
    dt = read_param(os.path.join(run, "input.params"), "timeStep")  # us

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": AXIS, "axes.labelcolor": SECONDARY,
                         "xtick.color": MUTED, "ytick.color": MUTED, "axes.facecolor": SURFACE,
                         "figure.facecolor": SURFACE, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.titlesize": 10.5,
                         "axes.titlecolor": INK, "axes.titleweight": "bold", "axes.titlelocation": "left"})

    log = np.genfromtxt(os.path.join(run, "inputassembly.csv"), delimiter=",", skip_header=1, usecols=(0, 1, 5, 6))
    log = log[log[:, 0] > 0]
    t_log = log[:, 0] * dt / 1000.0
    frames = per_frame(run)
    its = np.array(sorted(frames))
    t_fr = its * dt / 1000.0
    share = np.array([frames[i][1] for i in its]) * 100.0
    radius = np.array([frames[i][2] for i in its])
    t_end = t_log[-1]

    fig, axes = plt.subplots(2, 3, figsize=(16, 9), dpi=110)
    (a_energy, a_share, a_radius), (a_tail, a_last, a_final) = axes

    def mark(ax, top=True):
        if args.crossed_ms is not None:
            ax.axvline(args.crossed_ms, color=MUTED, lw=0.8, ls=(0, (4, 3)))
            if top:
                ax.annotate("plain-bond run\ncrossed here", (args.crossed_ms, 1.0), xycoords=("data", "axes fraction"),
                            xytext=(-4, -4), textcoords="offset points", ha="right", va="top", fontsize=8.5,
                            color=SECONDARY)
        ax.set_xlabel("time (ms)")
        ax.set_xlim(0, t_end * 1.02)

    a_energy.plot(t_log, log[:, 2], color=BLUE, lw=1.2, label="membrane bond")
    a_energy.plot(t_log, log[:, 3], color=ORANGE, lw=2.0, label="lattice")
    a_energy.set_yscale("log")
    a_energy.set_ylabel("energy (pN nm)")
    a_energy.set_title("Bond and lattice energy, one point a frame")
    a_energy.legend(frameon=False, loc="upper left", labelcolor=INK)
    mark(a_energy, top=False)

    a_share.scatter(t_fr, share, s=7, color=BLUE, linewidths=0)
    a_share.set_ylabel("share of the bonds (%), one point a frame")
    a_share.set_title("Bonds turned more than 90° from their subunit's normal")
    a_share.set_ylim(bottom=-0.5)
    mark(a_share)

    a_radius.plot(t_fr, radius, color=BLUE, lw=1.6)
    built = None
    info = os.path.join(os.path.dirname(read_param(os.path.join(run, "input.params"), "scaffoldingFileName", str)),
                        "lattice_info.json")
    if os.path.exists(info):
        import json
        built = json.load(open(info)).get("sphere_radius")
    if built:
        a_radius.axhline(built, color=MUTED, lw=0.8)
        a_radius.annotate(f"as built in NERDSS, {built:.0f} nm", (0.02, built), xycoords=("axes fraction", "data"),
                          xytext=(0, 3), textcoords="offset points", fontsize=8.5, color=SECONDARY)
    a_radius.set_ylim(min(55.0, radius.min() - 3), 100.0)
    a_radius.set_ylabel("radius of the sphere fitted to the lattice (nm)")
    a_radius.set_title(f"Lattice radius: {radius[-5]:.0f} to {radius[-1]:.0f} nm in the last four frames")
    mark(a_radius, top=False)

    # --- the end
    tail_path = os.path.join(run, "EnergyForce_tail.csv")
    if os.path.exists(tail_path):
        rows = list(csv.reader(open(tail_path)))
        head = [h.strip() for h in rows[0]]
        tail = np.array([[float(x) for x in r[:len(head)]] for r in rows[1:] if len(r) >= len(head)])
        steps = np.arange(len(tail), 0, -1)  # steps before the last logged one, last = 1
        series = [("E_Curvature", "membrane bending", BLUE, 2.0), ("E_HarmonicBond", "membrane bond", ORANGE, 1.2),
                  ("E_IdealizedProteinLattice", "lattice", AQUA, 1.2), ("E_Area", "membrane area", YELLOW, 1.2)]
        for key, label, color, lw in series:
            a_tail.plot(-steps + 1, tail[:, head.index(key)], color=color, lw=lw, label=label)
        a_tail.set_yscale("log")
        a_tail.set_xlabel("steps before the last logged step")
        a_tail.set_ylabel("energy (pN nm)")
        a_tail.set_xlim(-len(tail), 12)
        a_tail.legend(frameon=False, loc="upper left", labelcolor=INK, fontsize=9, ncol=2)
        a_tail.set_ylim(top=a_tail.get_ylim()[1] * 30)
        force = tail[:, -1]
        a_tail.set_title(f"Last {len(tail)} steps: bending energy ×{tail[-1, 0] / np.median(tail[-200:-10, 0]):.0f} "
                         f"in 3 steps,\nmean force {np.median(force[-200:-10]):.0f} to {force[-1]:.0f} pN")
    else:
        a_tail.set_axis_off()

    faces = np.loadtxt(os.path.join(run, "inputface.csv"), delimiter=",", dtype=int)
    lines = open(os.path.join(run, "meshpointinput.csv")).readlines()
    last = np.array([float(x) for x in lines[-1].rstrip().rstrip(",").split(",")]).reshape(-1, 3)
    wireframe(a_last, last, faces, BLUE, 0.6)
    a_last.set_xlim(-165, 165)
    a_last.set_ylim(-25, 85)
    a_last.set_aspect("equal")
    a_last.set_xlabel("x (nm)")
    a_last.set_ylabel("z (nm)")
    a_last.set_title(f"Mesh in the last saved frame ({t_fr[-1]:.1f} ms), seen along y")

    final_path = os.path.join(run, "inputvertex_final.csv")
    if os.path.exists(final_path):
        final = np.loadtxt(final_path, delimiter=",")[:, :3]
        moved = np.linalg.norm(final - last, axis=1)
        wireframe(a_final, final, faces, ORANGE, 0.6)
        reach = max(800.0, np.abs(final[:, 0]).max() * 1.08)
        a_final.set_xlim(-reach, reach)
        span = max(abs(final[:, 2].min()), abs(final[:, 2].max())) * 1.08
        a_final.set_ylim(-span, span)
        a_final.set_xlabel("x (nm)")
        a_final.set_ylabel("z (nm)")
        a_final.set_title(f"Mesh as the run stopped (note the scale):\n{int((moved > 5).sum())} of {len(final)} "
                          f"vertices moved over 5 nm, up to {moved.max():.0f} nm")
    else:
        a_final.set_axis_off()

    n_end = int(log[-1, 1])
    fig.suptitle(f"{name}: how the run ended ({n_end} subunits, {t_end:.1f} ms)", x=0.012, ha="left", fontsize=13,
                 fontweight="bold", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.96), w_pad=2.0, h_pad=2.0)
    output = args.output or os.path.join(run, "divergence_report.png")
    fig.savefig(output)
    print(output)


if __name__ == "__main__":
    main()
