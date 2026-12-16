"""Write vesicle_spectrum.ipynb, the notebook behind the vesicle fluctuation figures.

    python build_notebook.py vesicle_spectrum.ipynb
    jupyter nbconvert --to notebook --execute --inplace vesicle_spectrum.ipynb

The numbers quoted in the captions and notes are typed here by hand from the notebook's printed output:
after new data, execute, read the tables, and correct the text.
"""
import json
import sys

cells = []


def md(text):
    cells.append(dict(cell_type="markdown", metadata={}, source=text.strip("\n").splitlines(keepends=True)))


def code(text):
    cells.append(dict(cell_type="code", metadata={}, execution_count=None, outputs=[],
                      source=text.strip("\n").splitlines(keepends=True)))


md(r"""
# Evaluating the thermal fluctuations of a closed SLIMED vesicle

The flat membrane was checked against theory in Fourier space (`analysis/fluctuation_evaluation`). This is the same
check for a closed, nearly spherical membrane, where the natural modes are spherical harmonics. Two slide-style
figures, regenerated from the packed simulation results in `data/`:

1. **Spatial fluctuations** — the shape spectrum $\langle|u_{lm}|^2\rangle$ against the quasi-spherical theory,
   without area stretching (bending only) and with it (tension at low $l$ crossing over to bending).
2. **Temporal fluctuations** — the relaxation rate $\Gamma_l$ of the shape modes of the same runs against the theory
   without hydrodynamics (the model that is simulated) and with hydrodynamics (viscous fluid inside and outside).

Run every cell (`Kernel → Restart & Run All`). Only `numpy` and `matplotlib` are needed; the figures are
written to `figures/` as PNG and PDF.

### The simulation results (`data/`)

SLIMED runs of a closed vesicle of radius 30 nm: a geodesic icosphere of 492 vertices (`isSphere = true`,
`rSphere = 30`, mesh size $\ell$ = 5 nm) with $\kappa$ = 83.4 pN nm (20 $k_BT$), $k_BT$ = 4.17 pN nm and
area-stretching modulus $K_A$ = 250 pN/nm. The dynamics is Brownian (overdamped) motion of the vertices with
diffusion constant $D$ = 1 nm²/µs, time step 0.004 µs (two substeps of the mesh-quality forces) and **no
hydrodynamic interactions**. A frame is kept every 0.1 µs and the first 150 µs of every run are discarded.
The runs differ in one physical setting, the closed-surface counterpart of the flat sheet's free and fixed box:

| files | panel | run |
|---|---|---|
| `free_volume_*` | A | no volume constraint (zero pressure): the vesicle deflates a little to supply the excess area of its undulations, so the membrane is not stretched |
| `fixed_volume_*` | B | the enclosed volume is held at the sphere's ($K_V$ = 100 pN/nm²): the excess area of the undulations has to stretch the membrane |

Each condition was run twice (two random seeds) as a fluid membrane (`*_s1`, `*_s2`: edge flips, 0.5 attempts per
edge per µs) and twice with the connectivity frozen (`*_frozen`, `*_frozen_s2`), 1200 µs each. The figures use the
fluid runs, as the flat figures do; the frozen runs are an independent check, printed in section 3.

Each `.npz` holds `u_lm[frame, mode]`, the amplitudes of the real spherical harmonics of the vesicle's shape
(below), with `l` and `m` of every mode, the mean radius, the area and the volume of the limit surface, and the
run's parameters with the exact SLIMED input file (`input_params`). They are written by `vesicle_reduce.py`.

### Box error

Every error bar is a **box (block) average error**: each of the two runs of a condition is cut into 4
consecutive time boxes, the quantity is evaluated inside each of the `N_BOX` = 8 boxes, and the error is the
standard error of the 8 box values, $\mathrm{s.e.} = \mathrm{std}(\text{box values})/\sqrt{8}$. Working in boxes
first removes the correlation between successive frames, which a frame-by-frame standard error would ignore.
""")

code(r"""
import logging
from pathlib import Path

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.offsetbox import AnchoredOffsetbox, HPacker, TextArea
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter

logging.getLogger("fontTools").setLevel(logging.ERROR)   # Arial's own metadata warnings on PDF export
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)

DATA = Path("data")
FIGURES = Path("figures")
FIGURES.mkdir(exist_ok=True)
N_BOX = 8
BURN_IN_US = 150.0
MESH = "fluid"            # which runs the figures show: "fluid" or "frozen"
RUNS = {
    "fluid": {"free": ["free_volume_s1", "free_volume_s2"], "fixed": ["fixed_volume_s1", "fixed_volume_s2"]},
    "frozen": {"free": ["free_volume_frozen", "free_volume_frozen_s2"],
               "fixed": ["fixed_volume_frozen", "fixed_volume_frozen_s2"]},
}

# Okabe-Ito colours (colour-blind safe). The same entity keeps its colour in every figure:
SIM = "#0072B2"       # simulation
SIM_DARK = "#00334F"  # its error bars, drawn over the symbols
THEORY = "#000000"    # theory of the simulated model (bending, no hydrodynamics)
TENSION = "#009E73"   # tension-dominated theory
HYDRO = "#D55E00"     # theory with hydrodynamics
GUIDE = "#4D4D4D"     # guide lines and their labels

# Text in Arial; anything typeset as math ($...$) in Computer Modern, the LaTeX font.
# Upright digits inside units go through \mathdefault{}, which keeps them in Arial.
mpl.rcParams.update({
    "font.family": "Arial", "font.size": 28,
    "axes.labelsize": 32, "axes.titlesize": 32, "xtick.labelsize": 28, "ytick.labelsize": 28, "legend.fontsize": 28,
    "mathtext.fontset": "cm",
    "axes.linewidth": 2.2, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.width": 2.2, "ytick.major.width": 2.2, "xtick.major.size": 10, "ytick.major.size": 10,
    "xtick.minor.width": 1.6, "ytick.minor.width": 1.6, "xtick.minor.size": 5, "ytick.minor.size": 5,
    "legend.frameon": False, "savefig.dpi": 200, "pdf.fonttype": 42,
})


def box_error(values):
    # mean and standard error of the box values (boxes along axis 0)
    values = np.asarray(values)
    return values.mean(axis=0), values.std(axis=0, ddof=1) / np.sqrt(len(values))


def geometric_mean(x, axis=-1):
    return np.exp(np.log(x).mean(axis=axis))


def plain_log_axis(axis, ticks):
    axis.set_major_locator(FixedLocator(ticks))
    axis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_minor_locator(FixedLocator([]))
    axis.set_minor_formatter(NullFormatter())


def panel_title(ax, letter, text):
    # panel heading above the axes, flush with their left edge: a bold letter, then the heading
    size = mpl.rcParams["axes.titlesize"]
    parts = [TextArea(letter, textprops=dict(size=size, weight="bold")), TextArea(": " + text, textprops=dict(size=size))]
    ax.add_artist(AnchoredOffsetbox(loc="lower left", child=HPacker(children=parts, pad=0, sep=0, align="baseline"),
                                    frameon=False, pad=0, borderpad=0, bbox_to_anchor=(0.0, 1.03),
                                    bbox_transform=ax.transAxes))


def points(ax, x, y, yerr, filled=True, label=None):
    # symbols with capped error bars drawn on top, the caps wider than the symbol so they always show
    face = SIM if filled else "white"
    ax.plot(x, y, "o", ms=14, mfc=face, mec=SIM, mew=3, zorder=3, label=label)
    ax.errorbar(x, y, yerr=yerr, fmt="none", ecolor=SIM_DARK, elinewidth=2.6, capsize=11, capthick=2.6, zorder=4)
""")

md(r"""
## 1. Spatial fluctuations

The vesicle's surface is written about its own centre (the centroid of the enclosed volume) as

$$r(\theta,\phi) = R_0\Big[1+\sum_{l\ge 2}\sum_{m=-l}^{l}u_{lm}\,Y_{lm}(\theta,\phi)\Big],$$

with real, orthonormal spherical harmonics $Y_{lm}$ and $R_0$ the mean radius; $l=0$ is the size and $l=1$ a
translation, so the shape starts at $l=2$. To second order in $u$ the bending energy plus a tension $\sigma$ is
$\tfrac{\kappa}{2}\sum_{lm}(l+2)(l-1)\,[\,l(l+1)+\bar\sigma\,]\,u_{lm}^2$ with $\bar\sigma=\sigma R_0^2/\kappa$ (Helfrich 1986;
Milner & Safran 1987), and equipartition gives, for every $m$,

$$\langle u_{lm}^2\rangle=\frac{k_BT}{\kappa\,(l+2)(l-1)\,[\,l(l+1)+\bar\sigma\,]}
\;\longrightarrow\;\frac{k_BT}{\kappa\,(l+2)(l-1)\,l(l+1)}\ \ (\text{bending}),\qquad
\frac{k_BT}{\kappa\,\bar\sigma\,(l+2)(l-1)}\ \ (\text{tension},\ l(l+1)\ll\bar\sigma).$$

At large $l$ this is the flat sheet's $k_BT/(A\kappa q^4)$ with $q=l/R_0$ and the amplitude counted per unit of
$R_0^2$.

* **No area stretching** — at zero pressure the vesicle gives up volume to supply the excess area of its
  undulations, so no tension builds up: the bending line with the input $\kappa$, no fitted parameter.
* **With area stretching** — the volume is held, so the excess area can only come from stretching the membrane,
  which puts it under a tension. $\bar\sigma$ is the one fitted parameter (least squares on
  $k_BT/[\kappa(l+2)(l-1)\langle u_{lm}^2\rangle]-l(l+1)=\bar\sigma$ over the resolved modes, $\kappa$ fixed at its
  input); both asymptotes are drawn, and the simulation follows the lower of the two.

The amplitudes were obtained frame by frame from the Loop limit surface of the mesh (one subdivision, a weighted
least-squares fit of all $Y_{lm}$ up to $l$ = 16 or 20). The modes the mesh resolves are those with four mesh cells
per wavelength, $q\ell\le\pi/2$ with $q=(l+\tfrac12)/R_0$: here $l\le 8$. A point is the average over the $2l+1$
values of $m$.
""")

code(r"""
def load_condition(names):
    # the runs (seeds) of one condition, burn-in removed, with everything the theory needs
    runs = [np.load(DATA / f"{name}.npz") for name in names]
    d = runs[0]
    dt_frame = float(d["time_step_us"]) * int(d["frame_interval_steps"])
    burn = int(round(BURN_IN_US / dt_frame))
    lmax = min(int(r["l"].max()) for r in runs)
    series = [r["u_lm"][burn:, r["l"] <= lmax].astype(float) for r in runs]
    keep = d["l"] <= lmax
    c = dict(names=names, u=series, l=d["l"][keep].astype(int), m=d["m"][keep].astype(int), dt_frame=dt_frame,
             kc=float(d["kc_pN_nm"]), kT=float(d["kbt_pN_nm"]), D=float(d["diff_const_nm2_per_us"]),
             ka=float(d["ka_pN_per_nm"]), kv=float(d["kv_pN_per_nm2"]), n_vertices=int(d["n_vertices"]))
    c["record_us"] = [len(u) * dt_frame for u in series]
    c["R0"] = float(np.mean([r["radius_nm"][burn:].mean() for r in runs]))
    # area and volume of the limit surface: frame 0 is the sphere the run starts from, the reference of both
    strain, squeeze, area = [], [], []
    for r in runs:
        late = r["geometry_frame"] >= burn
        strain.append((r["area_nm2"][late].mean() - r["area_nm2"][0]) / r["area_nm2"][0])
        squeeze.append((r["volume_nm3"][0] - r["volume_nm3"][late].mean()) / r["volume_nm3"][0])
        area.append(r["area_nm2"][late].mean())
    c["area_strain"], c["volume_loss"], c["area"] = np.array(strain), np.array(squeeze), float(np.mean(area))
    c["a_vertex"] = c["area"] / c["n_vertices"]
    # the largest l with four mesh cells per wavelength: (l + 1/2) / R0 * mesh size <= pi / 2
    c["mesh_size"] = np.sqrt(2 * c["a_vertex"] / np.sqrt(3))
    c["l_resolved"] = int(np.floor(np.pi / 2 * c["R0"] / c["mesh_size"] - 0.5))
    c["degrees"] = np.arange(2, lmax + 1)
    # <u_lm^2> averaged over m, inside every box: (box, degree)
    per_box = N_BOX // len(series)
    c["boxes"] = [box for u in series for box in np.array_split(np.arange(len(u)), per_box)]
    c["box_run"] = [i for i, u in enumerate(series) for _ in range(per_box)]
    c["S_box"] = np.array([[np.mean(c["u"][run][box][:, c["l"] == deg] ** 2) for deg in c["degrees"]]
                           for run, box in zip(c["box_run"], c["boxes"])])
    return c


def stiffness(l, sigma_bar=0.0):
    # the quadratic energy per mode in units of kappa / 2
    return (l + 2) * (l - 1) * (l * (l + 1) + sigma_bar)


def bending_line(c, l):
    return c["kT"] / (c["kc"] * stiffness(l))


def tension_line(c, l):
    return c["kT"] / (c["kc"] * c["sigma_bar"] * (l + 2) * (l - 1))


def fit_tension(c, S):
    # sigma_bar with kappa fixed at its input value; every resolved mode weighted equally in relative terms
    l = c["degrees"]
    use = l <= c["l_resolved"]
    y = c["kT"] / (c["kc"] * (l[use] + 2) * (l[use] - 1) * S[use]) - l[use] * (l[use] + 1)
    w = (2 * l[use] + 1) / (l[use] * (l[use] + 1)) ** 2
    return np.sum(w * y) / np.sum(w)


def fitted_tension(c):
    value = fit_tension(c, c["S_box"].mean(axis=0))
    jack = np.array([fit_tension(c, np.delete(c["S_box"], i, axis=0).mean(axis=0)) for i in range(N_BOX)])
    return value, np.sqrt((N_BOX - 1) / N_BOX * np.sum((jack - jack.mean()) ** 2))      # jackknife over the boxes


def report_spectrum(c, label):
    l = c["degrees"]
    S, S_err = box_error(c["S_box"])
    print(f"\n{label}: runs {', '.join(c['names'])}; {' + '.join(f'{t:.0f}' for t in c['record_us'])} us kept")
    print(f"   mean radius R0 = {c['R0']:.2f} nm, area per vertex {c['a_vertex']:.2f} nm^2, resolved up to l = {c['l_resolved']}")
    print(f"   fitted sigma_bar = {c['sigma_bar']:.1f} +- {c['sigma_bar_err']:.1f}, i.e. sigma = sigma_bar kappa / R0^2 = "
          f"{c['sigma_bar'] * c['kc'] / c['R0'] ** 2:.2f} +- {c['sigma_bar_err'] * c['kc'] / c['R0'] ** 2:.2f} pN/nm")
    print("    l   <u_lm^2>     box error   / bending line   / full theory with the fitted sigma_bar")
    for k, deg in enumerate(l):
        mark = "" if deg <= c["l_resolved"] else "   (beyond mesh resolution)"
        print(f"   {deg:2d}   {S[k]:.3e}     {100 * S_err[k] / S[k]:4.1f} %         {S[k] / bending_line(c, deg):.2f}"
              f"             {S[k] * c['kc'] * stiffness(deg, c['sigma_bar']) / c['kT']:.2f}{mark}")


free = load_condition(RUNS[MESH]["free"])
fixed = load_condition(RUNS[MESH]["fixed"])
for c in (free, fixed):
    c["sigma_bar"], c["sigma_bar_err"] = fitted_tension(c)
report_spectrum(free, "A, no area stretching (free volume)")
report_spectrum(fixed, "B, with area stretching (fixed volume)")
inside = free["degrees"] <= free["l_resolved"]
ratio = box_error(free["S_box"])[0] / bending_line(free, free["degrees"])
print(f"\nA: simulation / bending line over the resolved modes: {ratio[inside].min():.2f} to {ratio[inside].max():.2f}, "
      f"mean deviation {100 * np.abs(ratio[inside] - 1).mean():.0f} %")
full = box_error(fixed["S_box"])[0] * fixed["kc"] * stiffness(fixed["degrees"], fixed["sigma_bar"]) / fixed["kT"]
print(f"B: simulation / full expression with the fitted sigma_bar over the resolved modes: {full[inside].min():.2f} to "
      f"{full[inside].max():.2f}, mean deviation {100 * np.abs(full[inside] - 1).mean():.0f} %")
""")

code(r"""
fig, axes = plt.subplots(1, 2, figsize=(17.5, 8.6), sharex=True, sharey=True, gridspec_kw={"wspace": 0.07})
x_lo, x_hi = 1.7, 19
ll = np.geomspace(x_lo, x_hi, 200)

for ax, c, letter, title in zip(axes, (free, fixed), "AB", ("No area stretching", "With area stretching")):
    l = c["degrees"]
    S, S_err = box_error(c["S_box"])
    inside = l <= c["l_resolved"]
    ax.plot(ll, bending_line(c, ll), "-", color=THEORY, lw=4, zorder=2, label="Theory, bending")
    if c is fixed:
        ax.plot(ll, tension_line(c, ll), "--", color=TENSION, lw=4.5, dashes=(4, 2), zorder=2, label="Theory, tension")
    points(ax, l[inside], S[inside], S_err[inside], label="Simulation")
    points(ax, l[~inside], S[~inside], S_err[~inside], filled=False)
    ax.axvline(c["l_resolved"] + 0.5, color=GUIDE, lw=2.6, dashes=(5, 4), zorder=1)
    ax.set_xscale("log"); ax.set_yscale("log")
    panel_title(ax, letter, title)
    ax.set_xlabel(r"Mode number $l$")
    handles, labels = ax.get_legend_handles_labels()
    order = [labels.index("Simulation")] + [i for i, k in enumerate(labels) if k != "Simulation"]
    ax.legend([handles[i] for i in order], [labels[i] for i in order], loc="lower left", handlelength=1.7,
              borderaxespad=0.5)

axes[0].text((free["l_resolved"] + 0.5) * 1.07, 0.96, "below mesh\nresolution", transform=axes[0].get_xaxis_transform(),
             ha="left", va="top", fontsize=26, color=GUIDE)
axes[0].set_ylabel(r"$\langle u_{lm}^2 \rangle$")
axes[0].set_xlim(x_lo, x_hi)
axes[0].set_ylim(2e-7, 6e-3)
plain_log_axis(axes[0].xaxis, [2, 3, 5, 10])
axes[0].yaxis.set_major_locator(FixedLocator([1e-6, 1e-5, 1e-4, 1e-3]))

for ext in ("png", "pdf"):
    fig.savefig(FIGURES / f"vesicle_spatial_fluctuations.{ext}", bbox_inches="tight")
plt.show()
""")

md(r"""
**Figure 1.** The shape spectrum of a closed SLIMED vesicle follows the quasi-spherical theory: the bending law
without area stretching (**A**; 8 % mean deviation over $l$ = 2–8, with no fitted parameter) and, with area stretching
(**B**), the crossover from the tension law at low $l$ to the bending law at high $l$ (within 5 % of the full
expression). Each panel is two Brownian-dynamics runs of a fluid vesicle of radius $R_0$ = 30 nm (492 vertices, mesh
size 5 nm, $\kappa$ = 83.4 pN nm = 20 $k_BT$, area-stretching modulus 250 pN/nm, 1050 µs per run after 150 µs of
equilibration, sampled every 0.1 µs) with the enclosed volume free (**A**) or held (**B**); the surface was expanded
frame by frame in real spherical harmonics about its centroid, $r = R_0(1+\sum u_{lm}Y_{lm})$, and
$\langle u_{lm}^2\rangle$ averaged over the $2l+1$ values of $m$. Lines are
$k_BT/[\kappa\,(l+2)(l-1)\,l(l+1)]$ with the input $\kappa$ and $k_BT/[\kappa\,\bar\sigma\,(l+2)(l-1)]$ with the single
fitted reduced tension $\bar\sigma=\sigma R_0^2/\kappa$ = 14.4 ± 0.6 ($\sigma$ = 1.34 ± 0.06 pN/nm). Error bars are
box-average errors: each run is cut into 4 consecutive time boxes, the spectrum is averaged inside each of the 8
boxes, and the standard error of the 8 box means is drawn. Open symbols right of the dashed line are beyond the mesh
resolution (fewer than four mesh cells per wavelength), where the discrete surface departs from the continuum
theory.
""")

md(r"""
## 2. Temporal fluctuations

Every shape mode relaxes exponentially, $\langle u_{lm}(t)\,u_{lm}(t+\Delta)\rangle\propto e^{-\Gamma_l\Delta}$, at a
rate set by the restoring force of the membrane, $\kappa\,E_l/R_0^{4}$ per unit area with
$E_l=(l+2)(l-1)[\,l(l+1)+\bar\sigma\,]$, and by how the surroundings let it move:

| | mobility | $\Gamma_l$ |
|---|---|---|
| **no hydrodynamics** (free draining; what SLIMED integrates) | local, $Da/k_BT$ per unit area, $a$ = area per vertex | $\dfrac{Da}{k_BT}\,\dfrac{\kappa}{R_0^{4}}\,E_l$ |
| **with hydrodynamics** (fluid of viscosity $\eta$ inside and outside; Schneider, Jenkins & Webb 1984, Milner & Safran 1987) | non-local | $\dfrac{\kappa}{\eta R_0^{3}}\,\dfrac{l(l+1)}{(2l+1)(2l^2+2l-1)}\,E_l$ |

with $\bar\sigma=0$ without area stretching (panel A) and the $\bar\sigma$ fitted in section 1 with it (panel B). The
first row is the flat sheet's $(Da/k_BT)(\kappa q^4+\sigma q^2)$ and the second its $(\kappa q^3+\sigma q)/4\eta$ at
large $l$. Their ratio does not depend on $\kappa$ or $\bar\sigma$, so one viscosity makes them equal at one $l$ only.
Here $\eta$ is fitted so that they are equal at the lowest mode, $l=2$ — the same value for both panels; every
higher mode then relaxes faster in the simulation than hydrodynamics predicts, in proportion to
$(2l+1)(2l^2+2l-1)/l(l+1)\approx 4l$.

**Measuring $\Gamma$.** For an exponentially relaxing mode the mean-square displacement is
$M(\Delta)=\langle[u_{lm}(t+\Delta)-u_{lm}(t)]^2\rangle=2\langle u_{lm}^2\rangle(1-e^{-\Gamma\Delta})$, so

$$\frac{M(2\Delta)}{M(\Delta)}=1+e^{-\Gamma\Delta}
\quad\Longrightarrow\quad\Gamma=-\frac{1}{\Delta}\ln\!\Big[\frac{M(2\Delta)}{M(\Delta)}-1\Big].$$

$\Delta$ is the shortest lag at which the ratio has fallen to 1.5 (about 0.7 relaxation times), or one frame for
the fastest modes. This needs only short lags, not the tail of the autocorrelation. The $2l+1$ values of $m$ are
equivalent on a sphere, so $M$ is summed over them (and over the two runs) before the ratio is taken: a single
$l=2$ mode goes through only about ten relaxation times in a run, too few to time on its own. Only the modes
the mesh resolves are used.
""")

code(r"""
def degree_rate(c, deg, only=None):
    # Gamma of one l from M(2 lag) / M(lag) = 1 + exp(-Gamma lag), with M summed over the 2l + 1 values of m:
    # from the two runs together, and from each box (or, with `only`, from that one run alone)
    series = [u[:, c["l"] == deg] for u in c["u"]]
    if only is not None:
        series = [series[only]]

    def displacements(x, lag):                 # same time origins for both lags; summed over m
        n = len(x)
        return ((x[lag:n - lag] - x[:n - 2 * lag]) ** 2).sum(axis=1), ((x[2 * lag:] - x[:n - 2 * lag]) ** 2).sum(axis=1)

    lag = 1
    while lag < min(len(x) for x in series) // 8:
        pairs = [displacements(x, lag) for x in series]
        ratio = sum(m2.mean() for _, m2 in pairs) / sum(m1.mean() for m1, _ in pairs)
        if ratio <= 1.5:
            break
        lag += max(1, lag // 20)
    rate = -np.log(ratio - 1) / (lag * c["dt_frame"])
    if only is not None:
        return rate
    in_box = np.full(N_BOX, np.nan)
    for b, (run, box) in enumerate(zip(c["box_run"], c["boxes"])):
        m1, m2 = pairs[run]
        origins = box[box < len(m1)]
        r = m2[origins].mean() / m1[origins].mean() - 1
        if 0 < r < 1:                          # a box too short to time this mode gives no estimate
            in_box[b] = -np.log(r) / (lag * c["dt_frame"])
    return rate, in_box, lag


def mode_rates(c):
    degrees = c["degrees"][c["degrees"] <= c["l_resolved"]]
    results = [degree_rate(c, deg) for deg in degrees]
    per_box = np.array([r[1] for r in results]).T
    err = np.array([np.std(v[np.isfinite(v)], ddof=1) / np.sqrt(np.isfinite(v).sum()) for v in per_box.T])
    per_run = np.array([[degree_rate(c, deg, only=run) for run in range(len(c["u"]))] for deg in degrees])
    return dict(l=degrees, rate=np.array([r[0] for r in results]), rate_err=err, per_run=per_run,
                lag_us=np.array([r[2] for r in results]) * c["dt_frame"])


def rate_free(c, l, sigma_bar):                         # no hydrodynamics
    return c["D"] * c["a_vertex"] / c["kT"] * c["kc"] / c["R0"] ** 4 * stiffness(l, sigma_bar)


def hydrodynamic_factor(l):
    return l * (l + 1) / ((2 * l + 1) * (2 * l * l + 2 * l - 1))


def rate_hydro(c, l, sigma_bar):                        # with hydrodynamics, one viscosity inside and outside
    return c["kc"] / (eta * c["R0"] ** 3) * hydrodynamic_factor(l) * stiffness(l, sigma_bar)


free["sigma_rate"], fixed["sigma_rate"] = 0.0, fixed["sigma_bar"]
eta = free["kT"] * free["R0"] * hydrodynamic_factor(2) / (free["D"] * free["a_vertex"])   # pN us / nm^2 = Pa s
print(f"D = {free['D']:g} nm^2/us, area per vertex {free['a_vertex']:.2f} nm^2, R0 = {free['R0']:.2f} nm")
print(f"fitted viscosity eta = kT R0 l(l+1) / [D a (2l+1)(2l^2+2l-1)] at l = 2: {eta:.3f} Pa s; the hydrodynamic theory is "
      f"{hydrodynamic_factor(2) / hydrodynamic_factor(free['l_resolved']):.1f} times slower at l = {free['l_resolved']}")
for label, c in (("A: no stretching", free), ("B: with stretching", fixed)):
    c["rates"] = r = mode_rates(c)
    theory = rate_free(c, r["l"], c["sigma_rate"])
    ratio = r["rate"] / theory
    print(f"\n{label}: simulation / no-hydrodynamics theory: mean deviation {100 * np.abs(ratio - 1).mean():.0f} % over "
          f"l = 2..{r['l'].max()}, {100 * np.abs(ratio[1:] - 1).mean():.0f} % over l = 3..{r['l'].max()}; "
          f"/ hydrodynamic theory at l = {r['l'].max()}: {r['rate'][-1] / rate_hydro(c, r['l'][-1], c['sigma_rate']):.1f}")
    print(f"   relaxation time of l = 2 in theory: {1 / theory[0]:.0f} us, i.e. {np.mean(c['record_us']) * theory[0]:.0f} per run "
          f"and {np.mean(c['record_us']) * theory[0] * len(c['u']) / N_BOX:.1f} per box")
    print("    l   Gamma (1/us)   box error   lag (us)   / no hydro   (each run alone)   / hydro")
    for k, deg in enumerate(r["l"]):
        alone = ", ".join(f"{v / theory[k]:.2f}" for v in r["per_run"][k])
        print(f"   {deg:2d}   {r['rate'][k]:9.4f}     {r['rate_err'][k]:8.4f}     {r['lag_us'][k]:6.1f}       {ratio[k]:.2f}"
              f"       ({alone})         {r['rate'][k] / rate_hydro(c, deg, c['sigma_rate']):.2f}")
""")

code(r"""
fig, axes = plt.subplots(1, 2, figsize=(17.5, 8.6), sharex=True, sharey=True, gridspec_kw={"wspace": 0.07})
x_lo, x_hi = 1.8, 9.2
ll = np.geomspace(x_lo, x_hi, 200)

for ax, c, letter, title in zip(axes, (free, fixed), "AB", ("No area stretching", "With area stretching")):
    r = c["rates"]
    ax.plot(ll, rate_free(c, ll, c["sigma_rate"]), "-", color=THEORY, lw=4, zorder=2, label="Theory, no hydrodynamics")
    ax.plot(ll, rate_hydro(c, ll, c["sigma_rate"]), "--", color=HYDRO, lw=4.5, dashes=(4, 2), zorder=2,
            label="Theory, hydrodynamics")
    points(ax, r["l"], r["rate"], r["rate_err"], label="Simulation")
    ax.set_xscale("log"); ax.set_yscale("log")
    panel_title(ax, letter, title)
    ax.set_xlabel(r"Mode number $l$")

handles, labels = axes[0].get_legend_handles_labels()
order = [labels.index(k) for k in ("Simulation", "Theory, no hydrodynamics", "Theory, hydrodynamics")]
axes[0].legend([handles[i] for i in order], [labels[i] for i in order], loc="upper left", handlelength=1.9, borderaxespad=0.2)
axes[0].set_ylabel(r"Relaxation rate $\Gamma$  (µs$^{\mathdefault{-1}}$)")
axes[0].set_xlim(x_lo, x_hi)
axes[0].set_ylim(6e-3, 30)
plain_log_axis(axes[0].xaxis, [2, 3, 4, 5, 6, 8])
axes[0].yaxis.set_major_locator(FixedLocator([1e-2, 1e-1, 1e0, 1e1]))

for ext in ("png", "pdf"):
    fig.savefig(FIGURES / f"vesicle_temporal_fluctuations.{ext}", bbox_inches="tight")
plt.show()
""")

md(r"""
**Figure 2.** The shape modes of the vesicle relax at the rate of the theory without hydrodynamics, the model that
is simulated (9 % mean deviation with area stretching, **B**; 15 % without, **A**, over $l$ = 3–8), and 4 times faster
at $l$ = 8 than the theory with hydrodynamics. Same runs as Figure 1; $\Gamma_l$ was obtained from the mean-square
displacement $M(\Delta)$ of the mode amplitudes, summed over $m$, through $M(2\Delta)/M(\Delta)=1+e^{-\Gamma\Delta}$,
for the modes the mesh resolves ($l\le8$). Lines are
$\Gamma_l=(Da/k_BT)(\kappa/R_0^4)\,(l+2)(l-1)[l(l+1)+\bar\sigma]$ with the input vertex diffusion constant $D$ = 1
nm²/µs, the area per vertex $a$ = 23 nm² and $\bar\sigma$ = 0 (**A**) or the $\bar\sigma$ of Figure 1 (**B**), with no
fitted parameter, and the same restoring force with the hydrodynamic mobility,
$\Gamma_l=\kappa/(\eta R_0^3)\;l(l+1)/[(2l+1)(2l^2+2l-1)]\;(l+2)(l-1)[l(l+1)+\bar\sigma]$, with the single viscosity
$\eta$ = 0.59 Pa s fitted so that the two theories coincide at $l$ = 2. Error bars are box-average errors: each run
is cut into 4 consecutive time boxes, $\Gamma_l$ is evaluated inside each of the 8 boxes, and the standard error of
the 8 box values is drawn. The $l$ = 2 point of **A** is not determined by these runs (that mode relaxes in 72 µs, 15
times per run, and the two runs alone give 1.7 and 2.8 times the theory); on a vesicle of $R_0$ = 20 nm, where a
run holds 64 of its relaxation times, the same mode relaxes at 0.86 ± 0.13 times the theory (section 4).
""")

md(r"""
## 3. Checks that do not go through the spectrum

**The tension, measured three ways.** The $\bar\sigma$ fitted to the spectrum is a tension
$\sigma=\bar\sigma\kappa/R_0^2$. Two other readings come from the same runs with no reference to the modes:

* the area term, $K_A(\langle A\rangle-A_0)/A_0$, from the area of the limit surface ($A_0$ is the starting sphere's);
* the Laplace tension $pR_0/2$ of the pressure the volume constraint exerts, $p=K_V(V_0-\langle V\rangle)/V_0$ (fixed
  volume only; at free volume $p=0$).

They are not expected to be equal, for the reason found on the flat sheet (`docs/flat_tension_matrix.md`): the
area term is balanced not only by what the undulations feel but also by the entropy of the $N$ vertices moving in
the surface, a two-dimensional gas of pressure $Nk_BT/A=k_BT/a$, and by the mesh-quality forces. The area term
less the vertex-gas term is what the shape modes should see.

**Frozen against fluid.** The same reduction on the runs with the other kind of mesh (`MESH`).
""")

code(r"""
def tension_readings(c):
    to_tension = c["kc"] / c["R0"] ** 2
    gas = c["kT"] / c["a_vertex"]
    area_term = c["ka"] * c["area_strain"].mean()
    laplace = c["kv"] * c["volume_loss"].mean() * c["R0"] / 2
    return dict(spectrum=c["sigma_bar"] * to_tension, spectrum_err=c["sigma_bar_err"] * to_tension, area_term=area_term,
                area_term_runs=c["ka"] * c["area_strain"], gas=gas, laplace=laplace)


print("tension in pN/nm            from the spectrum    area term (per run)        area term - kT/a    Laplace p R0 / 2")
for mesh in ("fluid", "frozen"):
    for key, label in (("free", "free volume "), ("fixed", "fixed volume")):
        c = load_condition(RUNS[mesh][key])
        c["sigma_bar"], c["sigma_bar_err"] = fitted_tension(c)
        t = tension_readings(c)
        runs = ", ".join(f"{v:+.2f}" for v in t["area_term_runs"])
        print(f"   {mesh:6s} {label}      {t['spectrum']:+.2f} +- {t['spectrum_err']:.2f}        {t['area_term']:+.2f} ({runs})"
              f"          {t['area_term'] - t['gas']:+.2f}             {t['laplace']:+.2f}")

other = "frozen" if MESH == "fluid" else "fluid"
print(f"\nThe {other} runs through the same reduction:")
for key, label in (("free", "free volume"), ("fixed", "fixed volume")):
    c = load_condition(RUNS[other][key])
    c["sigma_bar"], c["sigma_bar_err"] = fitted_tension(c)
    report_spectrum(c, f"{other}, {label}")
    c["sigma_rate"] = 0.0 if key == "free" else c["sigma_bar"]
    r = mode_rates(c)
    ratio = r["rate"] / rate_free(c, r["l"], c["sigma_rate"])
    print("   Gamma / no-hydrodynamics theory, l = 2.." + str(r["l"].max()) + ": " + "  ".join(f"{v:.2f}" for v in ratio))

# The mobility of the slowest modes on its own: at lags short against 1 / Gamma a mode diffuses freely,
# M(lag) = 2 (D a / R0^4) lag, whatever its restoring force
lag_us = 0.5
print(f"\nShort-time diffusion of the mode amplitudes, M(lag) / (2 lag) in units of D a / R0^4, at lag = {lag_us} us:")
for mesh in ("fluid", "frozen"):
    for key, label in (("free", "free volume "), ("fixed", "fixed volume")):
        c = load_condition(RUNS[mesh][key])
        lag = int(round(lag_us / c["dt_frame"]))
        unit = c["D"] * c["a_vertex"] / c["R0"] ** 4
        values = []
        for deg in (2, 3):
            M = np.mean([np.mean((u[lag:, c["l"] == deg] - u[:-lag, c["l"] == deg]) ** 2) for u in c["u"]])
            values.append(M / (2 * lag * c["dt_frame"]) / unit)
        print(f"   {mesh:6s} {label}   l = 2: {values[0]:.2f}    l = 3: {values[1]:.2f}")
""")

md(r"""
### What the checks show

* **Tension.** With the volume held, the tension the spectrum reports (1.34 ± 0.06 pN/nm fluid, 1.43 ± 0.09 frozen)
  is the area term less the vertex-gas term (1.28 and 1.33 pN/nm), as on the flat sheet; the Laplace tension of the
  pressure is about 0.2 pN/nm lower (1.12 and 1.15). With the volume free the same bookkeeping leaves a small
  residual tension, 0.12 ± 0.05 (fluid) and 0.28 ± 0.05 pN/nm (frozen) from the spectrum against 0.16 and 0.21 from
  the area term: $\bar\sigma\approx$ 1–3, which lowers the $l$ = 2 point of panel A below the bending line
  ($l(l+1)$ = 6 there) and is invisible from $l\approx5$ on. Panel A's line is drawn without it.
* **Frozen against fluid.** The frozen mesh gives the same spectrum and, with the volume held, rates within 4 % of the
  theory for $l\ge3$; the fluid runs are 3–20 % above it. The rate estimate depends on the lag it is read at more
  than on a flat sheet (the amplitudes of a least-squares fit on an irregular mesh carry a small fast component, and
  an edge flip moves the limit surface a little), so the 10 % level is the accuracy of this test, not a measured
  excess.
* **$l$ = 2 without stretching** is the one mode these runs do not time (see the caption of Figure 2). Its mobility
  is right: at short lags the amplitude diffuses at $Da/R_0^4$ to within 1 % (last table), so with the measured
  $\langle u_{2m}^2\rangle$ a single-exponential mode would relax at $(Da/R_0^4)/\langle u_{2m}^2\rangle$, 1.2 (fluid)
  to 1.6 (frozen) times the tensionless line. The estimates are above that in the fluid (1.7 and 2.8 from the two
  runs) and in the frozen runs (2.2), which is what a slow part in this mode's autocorrelation would do to the
  estimator; with 15 relaxation times per run that cannot be told from noise. Section 4 settles it on a smaller
  vesicle.
""")

md(r"""
## 4. The slowest mode on a smaller vesicle

At $R_0$ = 30 nm the $l$ = 2 mode of the unstretched vesicle relaxes in 72 µs, too slowly for a 1200 µs run to time
it. Its relaxation time goes as $R_0^4$, so the free-volume runs were repeated at $R_0$ = 20 nm (`free_volume_r20_*`:
252 vertices, everything else unchanged, two seeds fluid and two frozen), where the same record holds about five
times as many relaxation times. The mesh size is the same, so fewer modes are resolved ($l\le6$).

Two predictions are printed for each mode: the tensionless line of panel A, and the rate a mode of the measured
amplitude must have, $(Da/R_0^4)/\langle u_{lm}^2\rangle$, which includes the small residual tension.
""")

code(r"""
RUNS_R20 = {"fluid": ["free_volume_r20_s1", "free_volume_r20_s2"],
            "frozen": ["free_volume_r20_frozen", "free_volume_r20_frozen_s2"]}

for mesh, names in RUNS_R20.items():
    c = load_condition(names)
    c["sigma_bar"], c["sigma_bar_err"] = fitted_tension(c)
    r = mode_rates(c)
    S, S_err = box_error(c["S_box"])
    tensionless = rate_free(c, r["l"], 0.0)
    print(f"\n{mesh}, free volume, R0 = {c['R0']:.2f} nm ({c['n_vertices']} vertices, {' + '.join(f'{t:.0f}' for t in c['record_us'])} us kept, "
          f"resolved up to l = {c['l_resolved']}); fitted sigma_bar = {c['sigma_bar']:.1f} +- {c['sigma_bar_err']:.1f}")
    print(f"   l = 2 relaxes in {1 / tensionless[0]:.0f} us in theory: {np.mean(c['record_us']) * tensionless[0]:.0f} times per run, "
          f"{np.mean(c['record_us']) * tensionless[0] * len(c['u']) / N_BOX:.0f} per box")
    print("    l   <u_lm^2> / bending line   Gamma / tensionless line   (each run alone)   from mobility and <u_lm^2>")
    for k, deg in enumerate(r["l"]):
        ratio = S[k] / bending_line(c, deg)
        alone = ", ".join(f"{v / tensionless[k]:.2f}" for v in r["per_run"][k])
        print(f"   {deg:2d}       {ratio:.2f} +- {S_err[k] / bending_line(c, deg):.2f}              "
              f"{r['rate'][k] / tensionless[k]:.2f} +- {r['rate_err'][k] / tensionless[k]:.2f}          ({alone})"
              f"            {1 / ratio:.2f}")
    # how close to one exponential: the autocorrelation after 1 and 2 of the relaxation times that the
    # mobility and <u_lm^2> give (a single exponential has fallen to 0.37 and 0.14)
    for deg in (2, 3, 4):
        k = deg - 2
        tau = S[k] * c["R0"] ** 4 / (c["D"] * c["a_vertex"])
        left = []
        for n_tau in (1, 2):
            lag = int(round(n_tau * tau / c["dt_frame"]))
            left.append(np.mean([np.mean(u[:-lag, c["l"] == deg] * u[lag:, c["l"] == deg]) for u in c["u"]]) / S[k])
        print(f"   l = {deg}: autocorrelation after 1 and 2 relaxation times ({tau:.1f} us): {left[0]:.2f}, {left[1]:.2f}")
""")

md(r"""
### What the smaller vesicle shows

* **The $l$ = 2 rate is on the line.** With 64 relaxation times per run it is 0.86 ± 0.13 (fluid) and 0.96 ± 0.11
  (frozen) times the tensionless theory. The factor of 2 at $R_0$ = 30 nm was the short record, not the model.
* **The spectrum is closer to the bending line too:** $\langle u_{2m}^2\rangle$ is 0.98 ± 0.05 (fluid) and
  0.81 ± 0.04 (frozen) of it, a residual $\bar\sigma$ of 0.5 ± 0.2 and 1.2 ± 0.2.
* **The mode amplitudes are not single exponentials.** After one and two of the relaxation times that the mobility
  and $\langle u_{lm}^2\rangle$ give, the autocorrelation has fallen to 0.40–0.50 and 0.17–0.28, not to 0.37 and
  0.14, more so on the fluid mesh and for $l$ = 2. The $Y_{lm}$ are the modes of the continuum sphere; on a mesh that
  moves vertex by vertex, with an uneven and (when fluid) changing vertex density, they are only nearly the modes of
  the dynamics. The rate read from $M(2\Delta)/M(\Delta)$ therefore depends on the lag: the modes with $l\ge3$ come
  out 6–11 % (frozen) and 13–26 % (fluid) above the line, while their short-time mobility is exact (section 3).
""")

nb = dict(cells=cells, metadata=dict(kernelspec=dict(display_name="base", language="python", name="python3"),
                                     language_info=dict(name="python")), nbformat=4, nbformat_minor=5)
out = sys.argv[1]
json.dump(nb, open(out, "w"), indent=1, ensure_ascii=False)
print("wrote", out, len(cells), "cells")
