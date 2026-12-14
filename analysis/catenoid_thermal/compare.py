#!/usr/bin/env python3
"""Compare the energy-minimized shape with the thermal mean shape (catenoid-vs-thermal set).

    python compare.py <dir of reduced npz, one <run>.npz each> [--out figures dir] [--teq 500]

Reads what reduce.py wrote. Per run: the time series of the membrane height at the lattice
rim and at its apex (above the clamp plane), the lattice lift, the bond energy, the tension
K (A - A0) / A0 from E_Area; the mean radial profile over t >= teq with a block standard
error; a fit of the profile outside the lattice to A K0(r / lambda), lambda = sqrt(kc / sigma).
Writes summary.md and figures.
"""
import argparse
import glob
import os
import re

import numpy as np
from scipy.optimize import curve_fit
from scipy.special import k0

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

KC = 83.4
KBT = 4.17
RS = 59.0                      # membrane sphere over the lattice: 50 + 9 nm
R0 = RS * 23.0 / 50.0          # contact radius of the 109-mer's rim
RIM = (R0 - 3.0, R0 + 3.0)
# The thermal lattice wanders laterally. Frames are used only while it is within this distance
# of the sheet's centre: on the 100 nm sheet the rim clears the clamp by 14 nm.
DRIFT_MAX = {"L100": 12.0, "L300": 40.0}

parser = argparse.ArgumentParser()
parser.add_argument("data")
parser.add_argument("--out", default=None)
parser.add_argument("--teq", type=float, default=500.0, help="us discarded from thermal runs")
parser.add_argument("--all-drift", action="store_true", help="do not select on the lattice's lateral drift")
args = parser.parse_args()
out_dir = args.out or os.path.join(args.data, "figures")
os.makedirs(out_dir, exist_ok=True)


def load(path):
    d = dict(np.load(path, allow_pickle=True))
    d["name"] = os.path.basename(path)[:-4]
    d["mid"] = 0.5 * (d["r_edges"][:-1] + d["r_edges"][1:])
    d["thermal"] = "_T1_" in d["name"]
    d["K"] = float(re.search(r"_K(\d+)", d["name"]).group(1))
    d["lattice"] = "flat" not in d["name"]
    d["zonly"] = "_z" in d["name"]
    d["box"] = "_box" in d["name"]          # periodic sheet, adaptive box (heights against the far field)
    d["sheet"] = d["name"][:4]
    return d


def band(d, prof, lo, hi):
    sel = (d["mid"] >= lo) & (d["mid"] < hi)
    return np.nanmean(prof[..., sel], axis=-1)


def block_mean(x, nblocks=8):
    """Mean and standard error from block means (x: frames x ...)."""
    n = len(x)
    nblocks = max(2, min(nblocks, n))
    blocks = np.array([b.mean(axis=0) for b in np.array_split(x, nblocks)])
    return blocks.mean(axis=0), blocks.std(axis=0, ddof=1) / np.sqrt(nblocks)


def tension(d):
    """K (A - A0) / A0 per frame block from E_Area = K (A - A0)^2 / (2 A0); None before the run ends."""
    if "sigma_blocks" not in d or d["K"] == 0.0:
        return None
    return d["sigma_blocks"]          # block means of the per-step K |A - A0| / A0 (reduce.py)


def fit_k0(d, prof, r_lo, r_hi):
    sel = (d["mid"] >= r_lo) & (d["mid"] <= r_hi) & np.isfinite(prof)
    if sel.sum() < 4 or np.nanmax(np.abs(prof[sel])) < 0.05:
        return None
    try:
        popt, _ = curve_fit(lambda r, a, lam: a * k0(r / lam), d["mid"][sel], prof[sel],
                            p0=(prof[sel][0] * 3, 15.0), bounds=([-1e4, 1.0], [1e4, 1e4]), maxfev=20000)
    except (RuntimeError, ValueError):
        return None
    return popt


def clamped_log(r, R, slope=None):
    """Tensionless small-gradient solution outside r0 with h = h' = 0 at R and no net force."""
    s = R0 / np.sqrt(RS**2 - R0**2) if slope is None else slope
    B = s * R0 / (1.0 - (R0 / R) ** 2)
    return np.where(r < R, B * (np.log(R / np.maximum(r, R0)) - (R**2 - np.maximum(r, R0)**2) / (2 * R**2)), 0.0)


runs = {os.path.basename(p)[:-4]: load(p) for p in sorted(glob.glob(os.path.join(args.data, "*.npz")))}
rows = []
summary = {}
for name, d in runs.items():
    t = d["t"]
    drift_t = np.hypot(d["asm_translation_x"], d["asm_translation_y"]) if d["lattice"] else np.zeros(len(t))
    if d["thermal"]:
        sel = t >= min(args.teq, 0.5 * t[-1])
        # On the periodic sheet the lattice may go anywhere short of the image band.
        dmax = (20.0 if d["sheet"] == "L100" else 100.0) if d["box"] else DRIFT_MAX[d["sheet"]]
        if d["lattice"] and not args.all_drift and (sel & (drift_t <= dmax)).sum() >= 8:
            sel &= drift_t <= dmax
    else:
        sel = t >= t[-1] - max(0.02 * t[-1], 2 * (t[1] - t[0]) if len(t) > 1 else 0)   # the end state
    prof, prof_err = block_mean(d["prof"][sel]) if sel.sum() >= 4 else (d["prof"][sel].mean(axis=0), np.zeros(len(d["mid"])))
    apex_t, rim_t = band(d, d["prof"], 0, 6), band(d, d["prof"], *RIM)
    apex, apex_e = block_mean(apex_t[sel]) if sel.sum() >= 4 else (apex_t[sel].mean(), 0.0)
    rim, rim_e = block_mean(rim_t[sel]) if sel.sum() >= 4 else (rim_t[sel].mean(), 0.0)
    half = 0.5 * float(d["side"])
    fit = fit_k0(d, prof, R0 + 6.0, 0.6 * half) if d["lattice"] else None
    sig = tension(d)
    sig_mean = None
    if sig is not None:
        # energy block k covers frame k+1's interval
        ssel = sel[1: len(sig) + 1]
        sig_mean = block_mean(sig[ssel]) if ssel.sum() >= 4 else (sig[ssel].mean(), 0.0)
    rough = float(np.sqrt(np.mean(d["rms_half"][d["types"] != 1] ** 2))) if "rms_half" in d else np.nan
    s = dict(d=d, prof=prof, prof_err=prof_err, apex=apex, apex_e=apex_e, rim=rim, rim_e=rim_e, fit=fit,
             sig=sig, sig_mean=sig_mean, apex_t=apex_t, rim_t=rim_t, rough=rough, nsel=int(sel.sum()))
    if d["lattice"]:
        s["lift"] = block_mean(d["asm_translation_z"][sel]) if sel.sum() >= 4 else (d["asm_translation_z"][sel].mean(), 0.0)
        s["ebond"] = block_mean(d["asm_E_bond"][sel]) if sel.sum() >= 4 else (d["asm_E_bond"][sel].mean(), 0.0)
        s["drift"] = (float(drift_t[sel].mean()), float(drift_t.max()))
    if d["box"]:
        bsel = sel[: len(d["box_tension_pN_nm"])]
        s["frame_tension"] = float(d["box_tension_pN_nm"][bsel].mean())
        s["box_strain"] = float(d["box_scaleX"][bsel].mean() - 1.0)
    if "energy_blocks" in d:
        eb = d["energy_blocks"]
        s["energy"] = eb[sel[1: len(eb) + 1]].mean(axis=0)
    summary[name] = s

# ---------------- table ----------------
lines = ["| run | time (us) | done | rim height (nm) | apex height (nm) | lattice lift (nm) | E_bond (kT) | "
         "E_bend (kT) | tension K dA/A0 (pN/nm) | drift: mean used / max (nm) | frames used |",
         "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |"]
for name, s in summary.items():
    d = s["d"]
    lift = f"{s['lift'][0]:.2f} +- {s['lift'][1]:.2f}" if "lift" in s else "--"
    eb = f"{s['ebond'][0] / KBT:.1f}" if "ebond" in s else "--"
    ebend = f"{s['energy'][0] / KBT:.1f}" if "energy" in s else "n/a"
    sg = f"{s['sig_mean'][0]:.3f} +- {s['sig_mean'][1]:.3f}" if s["sig_mean"] is not None else ("0 (K = 0)" if d["K"] == 0 else "n/a")
    ft = f"{s['drift'][0]:.1f} / {s['drift'][1]:.1f}" if "drift" in s else "--"
    if "frame_tension" in s:
        sg += f" (frame {s['frame_tension']:+.3f}, box strain {100 * s['box_strain']:+.2f} %)"
    lines.append(f"| {name} | {d['t'][-1]:.0f} | {'yes' if bool(d['finished']) else 'running'} | "
                 f"{s['rim']:.2f} +- {s['rim_e']:.2f} | {s['apex']:.2f} +- {s['apex_e']:.2f} | {lift} | {eb} | {ebend} | {sg} | {ft} | {s['nsel']} |")
with open(os.path.join(out_dir, "summary.md"), "w") as handle:
    handle.write("\n".join(lines) + "\n")
print("\n".join(lines))

# ---------------- figures ----------------
COL = {"T0_K0": "#1b6ca8", "T0_K250": "#d1495b", "T1_K250": "#2e8b57"}


def colour(name):
    for key, c in COL.items():
        if key in name:
            return c
    return "k"


for sheet in ("L300", "L100"):
    names = [n for n in summary if n.startswith(sheet) and summary[n]["d"]["lattice"]]
    if not names:
        continue
    half = 150.0 if sheet == "L300" else 50.0
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.8))
    ax = axes[0]
    for n in names:
        s = summary[n]; d = s["d"]
        ls = "--" if d["zonly"] else "-." if d["box"] else "-"
        ax.plot(d["mid"], s["prof"], ls, color=colour(n), lw=1.6 if not d["thermal"] else 1.0, label=n.replace(sheet + "_", ""))
        if d["thermal"]:
            ax.fill_between(d["mid"], s["prof"] - s["prof_err"], s["prof"] + s["prof_err"], color=colour(n), alpha=0.2)
    rr = np.linspace(R0, half, 200)
    ax.plot(rr, clamped_log(rr, half), ":", color="0.3", lw=1.2, label=f"clamped tensionless, small gradient, R = {half:.0f}")
    ax.axvline(R0, color="0.7", lw=0.8)
    ax.set_xlim(0, half * 1.05); ax.set_xlabel("r from the lattice centre (nm)"); ax.set_ylabel("mean height above the clamp (nm)")
    ax.set_title(f"{sheet}: minimized (T0) and thermal mean (T1) profiles"); ax.legend(fontsize=7)
    ax = axes[1]
    for n in names:
        s = summary[n]; d = s["d"]
        ax.plot(d["t"], s["rim_t"], "--" if d["zonly"] else "-." if d["box"] else "-", color=colour(n), lw=0.9, label=n.replace(sheet + "_", ""))
    ax.set_xscale("log"); ax.set_xlabel("time (us)"); ax.set_ylabel("membrane height at the lattice rim (nm)")
    ax.set_title("approach to the end state"); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(os.path.join(out_dir, f"{sheet}_profiles.png"), dpi=150); plt.close(fig)

# The rows of the comparison only, seeds averaged (band: spread between seeds).
KEY = [("minimized, K = 250, clamped frame", r"_T0_K250$", "k", "-"),
       ("minimized, K = 250, adaptive box", r"_T0_K250_box$", "k", "-."),
       ("thermal, K = 250, clamped frame (prescribed)", r"_T1_K250_s\d+$", "#d1495b", "-"),
       ("thermal, K = 250, adaptive box", r"_T1_K250_box_s\d+$", "#1b6ca8", "-"),
       ("thermal, K = 0, clamped frame (local, short)", r"_T1_K0_local$", "#7b4ea3", "-"),
       ("thermal, K = 0, adaptive box (local, short)", r"_T1_K0_box_local$", "#7b4ea3", "-.")]
for sheet in ("L100", "L300"):
    half = 150.0 if sheet == "L300" else 50.0
    plt.rcParams["font.family"] = "Arial"
    fig, ax = plt.subplots(figsize=(8.2, 5.0))
    drawn = 0
    for label, pattern, c, ls in KEY:
        group = [summary[n] for n in summary if n.startswith(sheet) and re.search(pattern, n)]
        if not group:
            continue
        mid = group[0]["d"]["mid"]
        profs = np.array([g["prof"] for g in group])
        mean = np.nanmean(profs, axis=0)
        running = any(not bool(g["d"]["finished"]) for g in group)
        ax.plot(mid, mean, ls, color=c, lw=1.8,
                label=label + (", unfinished" if running else ""))
        if len(group) > 1:
            ax.fill_between(mid, np.nanmin(profs, axis=0), np.nanmax(profs, axis=0), color=c, alpha=0.18, lw=0)
        drawn += 1
    if drawn:
        ax.axvline(R0, color="0.7", lw=0.8)
        ax.axhline(0.0, color="0.85", lw=0.8)
        ax.set_xlim(0, half * 1.05); ax.set_xlabel("r from the lattice centre (nm)")
        ax.set_ylabel("mean height (nm)")
        ax.set_title(f"{sheet[1:]} nm sheet, 109-mer: minimized and thermal mean profiles"); ax.legend(fontsize=7.5)
        fig.tight_layout(); fig.savefig(os.path.join(out_dir, f"{sheet}_key_profiles.png"), dpi=150)
    plt.close(fig)
    plt.rcParams["font.family"] = matplotlib.rcParamsDefault["font.family"]

# Shape against tension: the minimized shapes (T0) as a curve, the thermal means as points at
# their measured tension.
for sheet in ("L100", "L300"):
    names = [n for n in summary if n.startswith(sheet) and summary[n]["d"]["lattice"] and "above" not in n
             and not re.search(r"_x\d+$", n)
             and (summary[n]["sig_mean"] is not None or summary[n]["d"]["K"] == 0.0) and bool(summary[n]["d"]["finished"])]
    if len(names) < 3:
        continue
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))
    for ax, key, label in zip(axes, ("rim", "apex", "lift"),
                              ("membrane height at the lattice rim (nm)", "membrane height at the apex (nm)",
                               "lattice lift (nm)")):
        t0 = []
        for n in names:
            s = summary[n]; d = s["d"]
            # A box run sits at its frame tension (what the box holds); a clamped run only has the
            # area term's K dA/A0, and a K = 0 clamped run is drawn at 0 (its frame tension is unknown).
            x = s["frame_tension"] if d["box"] else 0.0 if d["K"] == 0.0 else s["sig_mean"][0]
            y, ye = (s[key], s[key + "_e"]) if key != "lift" else s["lift"]
            mark = "D" if d["box"] else "s" if d["zonly"] else "o"
            if d["thermal"]:
                ax.errorbar(x, y, yerr=ye, fmt=mark, ms=6, capsize=2, mfc="none" if d["K"] != 250.0 else None,
                            color="#1b6ca8" if d["box"] else "#2e8b57" if d["zonly"] else "#d1495b")
            else:
                ax.plot(x, y, mark, color="k", ms=5)
                if d["zonly"]:
                    t0.append((x, y))
        t0.sort()
        if t0:
            ax.plot(*zip(*t0), "-", color="k", lw=1.0)
        ax.set_xlabel("tension: K (A - A0) / A0, or the frame tension for a box run (pN/nm)"); ax.set_ylabel(label)
    axes[0].plot([], [], "s-", color="k", label="minimized (T -> 0), height-only, K scan")
    axes[0].plot([], [], "o", color="k", label="minimized, in-plane")
    axes[0].plot([], [], "s", color="#2e8b57", label="thermal mean, height-only (open: K != 250)")
    axes[0].plot([], [], "o", color="#d1495b", label="thermal mean, in-plane (prescribed)")
    axes[0].plot([], [], "D", color="#1b6ca8", label="thermal mean, in-plane, adaptive box, at its frame tension (black: minimized)")
    axes[0].legend(fontsize=7)
    fig.suptitle(f"{sheet}: is the thermal mean shape the minimized shape at the measured tension?")
    fig.tight_layout(); fig.savefig(os.path.join(out_dir, f"{sheet}_shape_vs_tension.png"), dpi=150); plt.close(fig)

fig, ax = plt.subplots(figsize=(7, 4.2))
for n, s in summary.items():
    if s["sig"] is not None:
        ax.plot(s["d"]["t"][1: len(s["sig"]) + 1], s["sig"][: len(s["d"]["t"]) - 1], lw=0.8, label=n)
ax.set_xscale("log"); ax.set_xlabel("time (us)"); ax.set_ylabel("K (A - A0) / A0 (pN/nm)"); ax.legend(fontsize=6)
fig.tight_layout(); fig.savefig(os.path.join(out_dir, "tension.png"), dpi=150); plt.close(fig)
print("figures in", out_dir)
