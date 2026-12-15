"""Step cost of the bonded assembly schemes, from the 2026-11-10 benchmarks and the
implicit 1 s run on the Mac (data in docs/protein_assembly_lattice_speedup.md).

Run with ~/anaconda3/bin/python; writes docs/figures/protein_assembly_lattice_speedup.png.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
INK, INK2 = "#0b0b0b", "#52514e"

# Mac run, mobility 0.1, implicit, 8 threads: half-hourly samples (active monomers at the
# end of the window, mean CG iterations, ms per step over the window). The windows at
# 12 ms/step were shared with four nerdss_mpi processes and are left out.
samples = np.array([
    # active, cg, ms/step, steps in window
    (12, 45.4, 3.27, 550000), (23, 59.2, 3.27, 550000), (33, 63.8, 3.60, 500000),
    (42, 66.9, 4.00, 450000), (50, 68.6, 4.50, 400000), (58, 70.6, 6.07, 400000),
    (65, 71.3, 5.14, 350000), (73, 71.0, 4.50, 400000), (93, 70.5, 5.14, 350000),
    (99, 70.5, 6.00, 300000), (105, 70.2, 6.00, 300000), (109, 70.1, 6.00, 300000),
])
active, cg, ms, n = samples.T
# the windows report whole 50 000-step rows: quantisation error of one row per window
err = ms * 50000 / n

# lattice cost per monomer: a line through the rigid baseline (3.27 ms at zero monomers)
RIGID = 3.27
w = n / 50000.0
slope = np.sum(w * (ms - RIGID) * active) / np.sum(w * active ** 2)
print("ms/step = %.2f + %.4f * active" % (RIGID, slope))

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0), gridspec_kw=dict(width_ratios=[1.1, 1, 1.3]))
for ax in axes:
    ax.set_facecolor("#fcfcfb")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.grid(axis="y", color="#e6e5e1", lw=0.8)
    ax.set_axisbelow(True)

ax = axes[0]
ax.errorbar(active, ms, yerr=err, fmt="o", ms=5, color=BLUE, ecolor="#9ec5f4", capsize=2, lw=1)
xx = np.array([0, 112])
ax.plot(xx, RIGID + slope * xx, color=BLUE, lw=1.5, alpha=0.6)
ax.axhline(RIGID, color=INK2, lw=1, ls="--")
ax.text(60, RIGID - 0.45, "rigid lattice, 3.27 ms", fontsize=8.5, color=INK2)
ax.text(40, 1.6, "%.2f + %.3f ms per monomer" % (RIGID, slope), fontsize=8.5, color=BLUE)
ax.set_xlabel("active monomers", color=INK2)
ax.set_ylabel("ms per step", color=INK2)
ax.set_ylim(0, 7.2)
ax.set_title("Step cost while the lattice grows", fontsize=10, loc="left", color=INK)

ax = axes[1]
ax.plot(active, cg, "o-", ms=5, color=ORANGE, lw=1.5)
ax.axhline(70, color=INK2, lw=1, ls="--")
ax.text(2, 71.5, "benchmark, complete 109-mer: 70", fontsize=8.5, color=INK2)
ax.set_xlabel("active monomers", color=INK2)
ax.set_ylabel("CG iterations per step", color=INK2)
ax.set_ylim(0, 80)
ax.set_title("Solver work saturates", fontsize=10, loc="left", color=INK)

ax = axes[2]
rows = [
    ("finite differences,\nexplicit, mobility 1e-4", 3.3, 3.0, YELLOW),
    ("analytic, explicit,\nmobility 1e-4", 3.3, 0.4, YELLOW),
    ("analytic, explicit,\nmobility 0.1 (238 substeps)", 3.3, 33.0, AQUA),
    ("analytic, implicit,\nmobility 0.1 (this run)", 3.3, 2.7, BLUE),
]
y = np.arange(len(rows))[::-1]
for yi, (label, memb, lat, col) in zip(y, rows):
    ax.barh(yi, memb, color="#c3c2b7", height=0.55)
    ax.barh(yi, lat, left=memb + 0.4, color=col, height=0.55)
    ax.text(memb + lat + 1.2, yi, "%.1f ms" % (memb + lat), va="center", fontsize=8.5, color=INK)
ax.set_yticks(y)
ax.set_yticklabels([r[0] for r in rows], fontsize=8.5)
ax.set_xlim(0, 44)
ax.set_xlabel("ms per step (grey: membrane, colour: lattice)", color=INK2)
ax.grid(axis="y", visible=False)
ax.grid(axis="x", color="#e6e5e1", lw=0.8)
ax.set_title("Complete 109-mer, Mac, 8 threads", fontsize=10, loc="left", color=INK)

fig.tight_layout(w_pad=2.0)
fig.savefig("docs/figures/protein_assembly_lattice_speedup.png", dpi=160, facecolor="white")
print("wrote docs/figures/protein_assembly_lattice_speedup.png")
