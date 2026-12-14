#!/usr/bin/env python3
"""Equations and figures of the Young-modulus deck, from the real 156-subunit lattice.

    python make_assets.py [<lattice folder or source.json>]

Writes fig/*.png (equations as matplotlib mathtext, figures), fig/sizes.json (on-slide
sizes and the measured moduli) and fig/lattice.json (the network make_gadget.py embeds).
The default lattice is the intact one of the flattenability sample runs.
"""
import json
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Circle, FancyArrowPatch
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import flattenability as F

OUT = os.path.join(HERE, "fig")
os.makedirs(OUT, exist_ok=True)
INK, SOFT, GREY, BLUE, ORANGE, ORANGE_T, PAPER, LIGHT = "#16202E", "#44505F", "#B8B4A8", "#1F6FB2", "#E0782A", "#B35410", "#F7F6F2", "#7DB8EA"
plt.rcParams.update({"mathtext.fontset": "cm", "font.family": "Arial", "savefig.transparent": True})
sizes = {}


def px(n):                       # on-slide px -> pt, for figures drawn at 100 px per inch
    return n * 0.72


def save(fig, name, tight=False):
    path = os.path.join(OUT, name + ".png")
    fig.savefig(path, dpi=200, **(dict(bbox_inches="tight", pad_inches=0.03) if tight else {}))
    plt.close(fig)
    w, h = Image.open(path).size
    sizes[name] = (round(w / 2), round(h / 2))


def eq(name, tex, em=44, color=INK):
    fig = plt.figure(figsize=(1, 1))
    fig.text(0, 0, f"${tex}$", fontsize=px(em), color=color)
    save(fig, name, tight=True)


def canvas(w, h, xlim, ylim, equal=True):
    fig = plt.figure(figsize=(w / 100, h / 100))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    if equal:
        ax.set_aspect("equal")
    ax.axis("off")
    return fig, ax


def arrow(ax, a, b, color, lw=3, head=18, ls="-", z=5):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=f"-|>,head_length={head / 25:.2f},head_width={head / 50:.2f}", mutation_scale=25,
                                 color=color, lw=lw, ls=ls, shrinkA=0, shrinkB=0, zorder=z))


# ------------------------------------------------------------------ equations
E = {
    "e_w": r"w=\int\sigma_{xx}\,d\varepsilon_{xx}=\dfrac{1}{2}\,Y\,\varepsilon_{xx}^{2}",
    "e_Ydef": r"Y=\dfrac{\partial^{2}w}{\partial\varepsilon_{xx}^{2}}",
    "e_Yforce": r"Y=\dfrac{\sigma_{xx}}{\varepsilon_{xx}},\quad\sigma_{yy}=0",
    "e_dl": r"\Delta l_{ij}\approx(\mathbf{u}_j-\mathbf{u}_i)\cdot\mathbf{t}_{ij}",
    "e_E22": r"E=\dfrac{k}{2}\sum_{\langle ij\rangle}\left[(\mathbf{u}_j-\mathbf{u}_i)\cdot\mathbf{t}_{ij}\right]^{2}",
    "e_w2": r"w=\dfrac{K_{2D}}{2}\,(\varepsilon_{xx}+\varepsilon_{yy})^{2}+\mu\;\varepsilon'\!:\varepsilon'",
    "e_dil_strain": r"\varepsilon_{xx}=\varepsilon_{yy}=\varepsilon_0",
    "e_sh_strain": r"\varepsilon_{xx}=\varepsilon_0,\;\;\varepsilon_{yy}=-\varepsilon_0",
    "e_dil": r"w_{\rm dil}=\dfrac{1}{2}K_{2D}\,(2\varepsilon_0)^{2}=2K_{2D}\,\varepsilon_0^{2}",
    "e_sh": r"w_{\rm sh}=\mu\,(\varepsilon_0^{2}+\varepsilon_0^{2})=2\mu\,\varepsilon_0^{2}",
    "e_K": r"K_{2D}=\dfrac{w_{\rm dil}}{2\varepsilon_0^{2}}",
    "e_mu": r"\mu=\dfrac{w_{\rm sh}}{2\varepsilon_0^{2}}",
    "e_wxy": r"w=\dfrac{K_{2D}}{2}(\varepsilon_x+\varepsilon_y)^{2}+\dfrac{\mu}{2}(\varepsilon_x-\varepsilon_y)^{2}",
    "e_min": r"\dfrac{\partial w}{\partial\varepsilon_y}=0\;\;\Leftrightarrow\;\;\sigma_{yy}=0",
    "e_nu": r"\nu=-\dfrac{\varepsilon_y}{\varepsilon_x}=\dfrac{K_{2D}-\mu}{K_{2D}+\mu}",
    "e_u": r"\mathbf{u}_i=\varepsilon\,\mathbf{q}_i+\mathbf{v}_i",
    "e_relax": r"E^{*}(\varepsilon)=\min_{\{\mathbf{v}_i\}\,\rm inner}E\;\leq\;E_{\rm affine}",
    "e_dlsh": r"\Delta l=l\,\varepsilon_0\cos 2\theta",
    "e_Yfinal": r"Y=\dfrac{2\,E^{*}_{\rm dil}\,E^{*}_{\rm sh}}{A\,\varepsilon_0^{2}\,(E^{*}_{\rm dil}+E^{*}_{\rm sh})}",
    "e_nufinal": r"\nu=\dfrac{E^{*}_{\rm dil}-E^{*}_{\rm sh}}{E^{*}_{\rm dil}+E^{*}_{\rm sh}}",
    "e_wdens": r"w=\dfrac{1}{A}\;\dfrac{k}{2}\sum_{\rm bonds}g_b\,\Delta l_b^{2}",
}
for name, tex in E.items():
    eq(name, tex)
eq("e_Y_light", r"Y=\dfrac{4\,K_{2D}\,\mu}{K_{2D}+\mu}", em=104, color=PAPER)
eq("e_Yinv_light", r"\dfrac{1}{Y}=\dfrac{1}{4}\left(\dfrac{1}{K_{2D}}+\dfrac{1}{\mu}\right)", em=52, color=PAPER)
eq("e_nu_light", r"\nu=\dfrac{K_{2D}-\mu}{K_{2D}+\mu}", em=52, color=PAPER)
eq("e_Y", r"Y=\dfrac{4\,K_{2D}\,\mu}{K_{2D}+\mu}", em=44)
eq("e_nu_s", r"\nu=\dfrac{K_{2D}-\mu}{K_{2D}+\mu}", em=44)

# ------------------------------------------------------------------ lattice and its response
SOURCE = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/slimed_runs/cracked_flattenability/lattices/intact")
lat = F.Lattice(SOURCE if SOURCE.endswith(".json") else os.path.join(SOURCE, "source.json"))
edges, l0 = lat.edges_without([])
Q, T = lat.Q, lat.T
n = len(Q)
d = Q[edges[:, 1]] - Q[edges[:, 0]]
t = d / np.linalg.norm(d, axis=1)[:, None]
K = np.zeros((2 * n, 2 * n))
for (a, b), tt in zip(edges, t):
    k = np.outer(tt, tt)
    for i, j, s in ((a, a, 1), (b, b, 1), (a, b, -1), (b, a, -1)):
        K[2 * i:2 * i + 2, 2 * j:2 * j + 2] += s * k
rho = np.hypot(Q[:, 0], Q[:, 1])
inner = rho < 0.72 * rho.max()
dof_in = np.repeat(inner, 2)
tris = [tr for tr in T if inner[tr].all()]
area = sum(0.5 * abs(np.cross(Q[tr[1]] - Q[tr[0]], Q[tr[2]] - Q[tr[0]])) for tr in tris)
share = {}
for tr in tris:
    for m in range(3):
        key = tuple(sorted((int(tr[m]), int(tr[(m + 1) % 3]))))
        share[key] = share.get(key, 0) + 0.5
weight = np.array([share.get(tuple(sorted((int(a), int(b)))), 0.0) for a, b in edges])


def respond(strain, relax=True):
    x = (Q @ strain.T).ravel().copy()
    if relax:
        x[dof_in] = np.linalg.solve(K[np.ix_(dof_in, dof_in)], -K[np.ix_(dof_in, ~dof_in)] @ x[~dof_in])
    U = x.reshape(-1, 2)
    dl = np.einsum("ij,ij->i", U[edges[:, 1]] - U[edges[:, 0]], t)
    return U, 0.5 * np.sum(weight * dl ** 2) / area


DIL, SH, SHXY = np.eye(2), np.diag([1.0, -1.0]), np.array([[0, 1.0], [1.0, 0]])
report = {"nodes": n, "bonds": len(edges), "inner_nodes": int(inner.sum()), "triangles": len(tris), "area": float(area),
          "bonds_full": int((weight == 1).sum()), "bonds_half": int((weight == 0.5).sum())}
for label, S in (("dil", DIL), ("sh", SH), ("shxy", SHXY)):
    report[label + "_relaxed"] = respond(S)[1] / 2
    report[label + "_affine"] = respond(S, relax=False)[1] / 2
k2d, mu = report["dil_relaxed"], report["sh_relaxed"]
report["Y"], report["nu"] = 4 * k2d * mu / (k2d + mu), (k2d - mu) / (k2d + mu)
ka, ma = report["dil_affine"], report["sh_affine"]
report["Y_affine"] = 4 * ka * ma / (ka + ma)
U_aff = Q @ SH.T
U_rel, _ = respond(SH)
V = U_rel - U_aff                                           # non-affine displacement per unit strain
report["nonaffine_max_over_bond"] = float(np.linalg.norm(V, axis=1).max() / l0.mean())
Fres = -(K @ U_aff.ravel()).reshape(-1, 2)                  # residual force per unit k and strain, nm
Fres[~inner] = 0
report["residual_max_over_kl"] = float(np.linalg.norm(Fres, axis=1).max() / l0.mean())
print(json.dumps(report, indent=1))

with open(os.path.join(OUT, "lattice.json"), "w") as handle:
    json.dump({"R": round(lat.R, 4), "rim": round(float(lat.rim), 4), "Q": np.round(Q, 3).tolist(), "X": np.round(lat.X, 3).tolist(),
               "edges": edges.tolist(), "T": np.asarray(T).tolist()}, handle, separators=(",", ":"))

LIM = 1.12 * rho.max()


def draw_net(ax, P, colors, lws, node_colors, node_size=26, z=2):
    for (a, b), c, lw in zip(edges, colors, lws):
        ax.plot(P[[a, b], 0], P[[a, b], 1], color=c, lw=lw, solid_capstyle="round", zorder=z)
    ax.scatter(P[:, 0], P[:, 1], s=node_size, c=node_colors, zorder=z + 1, linewidths=0)


# recipe: who is held, who relaxes, what is measured
fig, ax = canvas(760, 760, (-LIM, LIM), (-LIM, LIM))
for tr in tris:
    ax.add_patch(Polygon(Q[tr], closed=True, fc="#CFE1F1", ec="none", zorder=1))
ax.add_patch(Circle((0, 0), 0.72 * rho.max(), fc="none", ec=SOFT, lw=1.8, ls=(0, (5, 4)), zorder=4))
draw_net(ax, Q, [INK if w == 1 else BLUE if w == 0.5 else GREY for w in weight], [1.8 if w == 1 else 3.2 if w == 0.5 else 1.3 for w in weight],
         [BLUE if i else ORANGE for i in inner], node_size=60)
save(fig, "f_recipe")

# affine against relaxed, pure shear
eps_show = 0.10
f_scale = 1.0 * l0.mean() / np.linalg.norm(Fres, axis=1).max()
v_scale = 1.0 * l0.mean() / np.linalg.norm(V, axis=1).max()
report["v_scale_over_eps"] = float(v_scale / eps_show)
for name, vec, scale, col in (("f_affine", Fres, f_scale, ORANGE_T), ("f_relaxed", V, v_scale, BLUE)):
    P = Q + eps_show * (U_aff if name == "f_affine" else U_rel)
    fig, ax = canvas(560, 480, (-1.06 * LIM, 1.06 * LIM), (-0.91 * LIM, 0.91 * LIM))
    draw_net(ax, P, [GREY] * len(edges), [1.3] * len(edges), [GREY if i else INK for i in inner], node_size=[10 if i else 34 for i in inner])
    for i in np.flatnonzero(inner):
        if np.linalg.norm(vec[i]) * scale > 0.08 * l0.mean():
            arrow(ax, P[i], P[i] + scale * vec[i], col, lw=2.8, head=8)
    save(fig, name)

# cover: the lattice alone, light on dark
fig, ax = canvas(820, 820, (-LIM, LIM), (-LIM, LIM))
draw_net(ax, Q, [LIGHT] * len(edges), [1.6] * len(edges), [PAPER] * n, node_size=34)
save(fig, "f_cover")

# ------------------------------------------------------------------ schematic figures
# one bond
fig, ax = canvas(820, 520, (-0.9, 7.3), (-1.5, 3.7))
qi, tdir = np.array([0.0, 0.0]), np.array([np.cos(0.30), np.sin(0.30)])
qj = qi + 3.6 * tdir
nperp = np.array([-tdir[1], tdir[0]])
du = 1.25 * tdir + 1.05 * nperp
ax.plot(*zip(qi, qj), color=GREY, lw=7, solid_capstyle="round", zorder=1)
ax.plot(*zip(qi, qj + du), color=INK, lw=4, solid_capstyle="round", zorder=2)
arrow(ax, qj, qj + 1.25 * tdir, BLUE, lw=4, head=12)
arrow(ax, qj + 1.25 * tdir, qj + 1.25 * tdir + 0.86 * 1.05 * nperp, ORANGE_T, lw=4, head=12)
ax.plot(*zip(qj, qj + du), color=INK, lw=2.2, ls=(0, (4, 3)), zorder=3)
arrow(ax, qi + 0.9 * tdir - 0.45 * nperp, qi + 2.1 * tdir - 0.45 * nperp, SOFT, lw=2.5, head=12)
for p, fc, rad in ((qi, INK, 0.16), (qj, GREY, 0.16), (qj + du, INK, 0.13)):
    ax.add_patch(Circle(p, rad, fc=fc, ec=PAPER, lw=2, zorder=6))
ax.text(*(qi + [-0.2, -0.6]), r"$\mathbf{q}_i$", fontsize=px(40), color=INK, ha="center")
ax.text(*(qj + [-0.1, -0.66]), r"$\mathbf{q}_j$", fontsize=px(40), color=SOFT, ha="center")
ax.text(*(qi + 1.5 * tdir - 1.08 * nperp), r"$\mathbf{t}_{ij}$", fontsize=px(40), color=SOFT, ha="center")
ax.text(*(qj + 0.62 * tdir + [0.42, -0.62]), r"$\Delta l_{ij}$", fontsize=px(40), color=BLUE, ha="center")
ax.text(*(qj + 1.25 * tdir + 0.5 * nperp + [0.3, 0.0]), "turns the bond", fontsize=px(26), color=ORANGE_T, ha="left", va="center")
ax.text(*(qj + du + [-0.42, 0.32]), r"$\mathbf{u}_j-\mathbf{u}_i$", fontsize=px(40), color=INK, ha="right")
save(fig, "f_bond")

# the two modes on a small triangular patch
pts = np.array([[p + 0.5 * q, np.sqrt(3) / 2 * q] for p in range(-3, 4) for q in range(-3, 4)])
pts = pts[np.hypot(pts[:, 0], pts[:, 1]) < 2.05]
pe = [(i, j) for i in range(len(pts)) for j in range(i + 1, len(pts)) if abs(np.linalg.norm(pts[i] - pts[j]) - 1) < 1e-6]
for name, S, col in (("f_ref", np.zeros((2, 2)), INK), ("f_dil", 0.2 * DIL, BLUE), ("f_shear", 0.2 * SH, ORANGE)):
    fig, ax = canvas(420, 420, (-2.75, 2.75), (-2.75, 2.75))
    P = pts + pts @ S.T
    if name != "f_ref":
        for i, j in pe:
            ax.plot(pts[[i, j], 0], pts[[i, j], 1], color=GREY, lw=2, zorder=1)
    for i, j in pe:
        ax.plot(P[[i, j], 0], P[[i, j], 1], color=col, lw=4.5, solid_capstyle="round", zorder=2)
    ax.scatter(P[:, 0], P[:, 1], s=150, c=col, zorder=3, edgecolors=PAPER, linewidths=1.5)
    save(fig, name)

# competition of the two energies under a fixed longitudinal strain
ratio = k2d / mu
r = np.linspace(-1.25, 1.25, 400)
fig = plt.figure(figsize=(9.0, 6.0))
ax = fig.add_axes([0.11, 0.17, 0.86, 0.80])
wa, ws = 0.5 * ratio * (1 + r) ** 2, 0.5 * (1 - r) ** 2
ax.plot(r, wa, color=BLUE, lw=4)
ax.plot(r, ws, color=ORANGE, lw=4)
ax.plot(r, wa + ws, color=INK, lw=5)
nu = (ratio - 1) / (ratio + 1)
wmin = 0.5 * ratio * (1 - nu) ** 2 + 0.5 * (1 + nu) ** 2
ax.plot([-nu, -nu], [0, wmin], color=INK, lw=2, ls=(0, (4, 3)))
ax.plot([-nu], [wmin], "o", ms=16, color=INK, mec=PAPER, mew=2.5, zorder=5)
ax.set_xlim(-1.25, 1.25)
ax.set_ylim(0, 4.2)
ax.set_xticks([-1, -nu, 0, 1])
ax.set_xticklabels(["−1", rf"$-\nu=-{nu:.2f}$", "0", "1"], fontsize=px(24), color=SOFT)
ax.set_yticks([0, 1, 2, 3, 4])
ax.set_yticklabels(["0", "1", "2", "3", "4"], fontsize=px(24), color=SOFT)
ax.set_xlabel(r"transverse strain  $\varepsilon_y/\varepsilon_x$", fontsize=px(28), color=SOFT, labelpad=10)
ax.set_ylabel(r"$w\;/\;\mu\varepsilon_x^{2}$", fontsize=px(30), color=SOFT, labelpad=8)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
for side in ("left", "bottom"):
    ax.spines[side].set_color(GREY)
ax.tick_params(color=GREY, labelcolor=SOFT, length=6, width=1.5)
ax.grid(axis="y", color="#DDD9CE", lw=1)
ax.set_axisbelow(True)
ax.text(1.22, 0.5 * ratio * 2.22 ** 2 - 1.55, "area", fontsize=px(28), color=BLUE, ha="right", fontweight="bold")
ax.text(-1.22, 2.75, "shape", fontsize=px(28), color=ORANGE_T, ha="left", fontweight="bold")
ax.text(-0.02, 3.2, "total", fontsize=px(28), color=INK, ha="right", fontweight="bold")
save(fig, "f_compete")
report["K_over_mu"] = float(ratio)

# regular triangular lattice: three bond directions per node and the area per node
fig, ax = canvas(640, 520, (-2.3, 2.3), (-1.87, 1.87))
g = np.array([[p + 0.5 * q, np.sqrt(3) / 2 * q] for p in range(-4, 5) for q in range(-3, 4)])
ge = [(i, j) for i in range(len(g)) for j in range(i + 1, len(g)) if abs(np.linalg.norm(g[i] - g[j]) - 1) < 1e-6]
hexagon = np.array([[np.cos(a), np.sin(a)] for a in np.radians(np.arange(30, 390, 60))]) / np.sqrt(3)
ax.add_patch(Polygon(hexagon, closed=True, fc="#E6E2D6", ec=SOFT, lw=1.5, ls=(0, (4, 3)), zorder=1))
for i, j in ge:
    ax.plot(g[[i, j], 0], g[[i, j], 1], color=GREY, lw=2.2, zorder=2)
ax.scatter(g[:, 0], g[:, 1], s=90, c=GREY, zorder=3, linewidths=0)
for ang, col in ((0, INK), (60, BLUE), (120, ORANGE)):
    e = np.array([np.cos(np.radians(ang)), np.sin(np.radians(ang))])
    ax.plot([0, e[0]], [0, e[1]], color=col, lw=7, solid_capstyle="round", zorder=4)
    ax.add_patch(Circle(e, 0.09, fc=col, ec=PAPER, lw=1.5, zorder=5))
ax.add_patch(Circle((0, 0), 0.11, fc=INK, ec=PAPER, lw=1.5, zorder=6))
ax.text(0.82, -0.33, "0°", fontsize=px(28), color=INK, ha="center", fontweight="bold")
ax.text(0.78, 0.52, "60°", fontsize=px(28), color=BLUE, ha="left", fontweight="bold")
ax.text(-0.82, 0.52, "120°", fontsize=px(28), color=ORANGE_T, ha="right", fontweight="bold")
save(fig, "f_tri")

with open(os.path.join(OUT, "sizes.json"), "w") as handle:
    json.dump({"sizes": sizes, "report": report}, handle, indent=1)
print(json.dumps(sizes))
