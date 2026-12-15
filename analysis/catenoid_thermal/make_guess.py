#!/usr/bin/env python3
"""An overshooting start for the tensionless minimum: the small-gradient
clamped solution outside a spherical cap, scaled up.

    python make_guess.py <mesh_vertices.csv> <mesh_faces.csv> <out prefix> [--scale 1.25]

Outside the contact radius r0 a bending-only sheet with no net force on the cap
and h = h' = 0 at r = R is h = |B| [ln(R/r) - (R^2 - r^2) / (2 R^2)],
|B| = s r0 / (1 - r0^2/R^2), s the slope at r0; inside it follows the sphere of
radius (50 + 9) nm. Fixed vertices keep their file height.
"""
import argparse
import shutil
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("vertices"); parser.add_argument("faces"); parser.add_argument("out")
parser.add_argument("--scale", type=float, default=1.25)
parser.add_argument("--R", type=float, default=150.0)
args = parser.parse_args()

Rs = 59.0                      # membrane sphere: lattice radius 50 + bond 9
r0 = Rs * 23.0 / 50.0          # the 109-mer's rim, 23 nm on the 50 nm sphere
s = r0 / np.sqrt(Rs**2 - r0**2)
B = s * r0 / (1.0 - (r0 / args.R) ** 2)

def g(r):
    r = np.asarray(r, float)
    outer = np.where(r < args.R, B * (np.log(args.R / np.maximum(r, r0)) - (args.R**2 - np.maximum(r, r0)**2) / (2 * args.R**2)), 0.0)
    cap = np.where(r < r0, np.sqrt(Rs**2 - np.minimum(r, r0)**2) - np.sqrt(Rs**2 - r0**2), 0.0)
    return outer + cap

out = []
with open(args.vertices) as handle:
    for line in handle:
        if line.startswith("#") or not line.strip():
            out.append(line); continue
        x, y, z, kind, mirror = line.strip().split(",")
        if kind.strip() != "fixed":
            z = repr(float(z) + args.scale * float(g(np.hypot(float(x), float(y)))))
        out.append(",".join([x, y, z, kind, mirror]) + "\n")
with open(args.out + "_vertices.csv", "w") as handle:
    handle.writelines(out)
shutil.copy(args.faces, args.out + "_faces.csv")
print(f"r0 {r0:.2f} slope {s:.3f} |B| {B:.2f}; guess relief at r0 {float(g(r0)):.2f}, apex {float(g(0.0)):.2f} nm, written x{args.scale}")
