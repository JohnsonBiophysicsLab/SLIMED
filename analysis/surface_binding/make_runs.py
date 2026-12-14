#!/usr/bin/env python3
"""Parameter files for the surface-binding benchmark (2026-11-30).

    python make_runs.py <runs root> <lattice csv, absolute> [--set timing|benchmark] [--only a,b]

The question: at lFace 20 the 109-mer's 4 nm lattice sits on a mesh five times coarser, and with
the bond tied to the nearest control point (scaffoldingBindingSite = vertex) several monomers hang
from one vertex. Does binding each monomer to its own closest point of the limit surface
(scaffoldingBindingSite = surface) remove the artefact?

Every run is the lFace 20 production run of the implicit-assembly campaign
(analysis/implicit_assembly/make_runs.py: 300 nm clamped sheet, dt 0.06 us, 2 wall substeps,
bonded 109-mer, implicit lattice step, one monomer per 37 us) with only the binding changed:

  vertex_K1000            the campaign's binding, the reference
  surface_K{100,1000,10000}   the closest point of the limit surface
  surface_K1000_res1      ... snapped to the barycentric lattice with 1 interval per edge: the limit
                          position of a corner, i.e. still one site per vertex, but on the surface
  surface_K1000_res4      ... 4 intervals per edge (sites 5 nm apart)
  surface_K1000_flip      the closest point, on a fluid sheet (edge flips, valences 5-7): the flip
                          carry in a production setting
  vertex_K1000_flip       the same fluid sheet with the vertex bond, for comparison

--set mesh: the same question one mesh finer (lFace 10, dt 0.03), see mesh().
"""

import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "implicit_assembly"))
import make_runs as campaign  # noqa: E402

LFACE = 20.0
DT = campaign.PRODUCTION[LFACE]["dt"]
TOTAL = 20000.0   # us: the cap-above-rim plateau of the campaign is reached by ~10 ms
FRAME = 20.0      # us
FLIP_RATE = 0.1   # attempts per edge per us
FLIP_TOTAL = 10000.0

FLIP_LINES = [
    "edgeFlipEnabled = true",
    f"edgeFlipAttemptRate = {FLIP_RATE:g}",
    "edgeFlipInterval = 1",
    "edgeFlipMinValence = 5",
    "edgeFlipMaxValence = 7",
]


def spec(K, total=TOTAL, frame=FRAME, add=campaign.PRODUCTION_ADD, lface=LFACE, seed=campaign.SEED):
    dt = campaign.PRODUCTION[lface]["dt"]
    return dict(lface=lface, dt=dt, K=K, total=total, frame=frame, add=add,
                substeps=campaign.wall_substeps(lface, dt), seed=seed, local=True)


def benchmark():
    runs = {"vertex_K1000": (spec(1000.0), ["scaffoldingBindingSite = vertex"])}
    for K in (100.0, 1000.0, 10000.0):
        runs[f"surface_K{K:g}"] = (spec(K), ["scaffoldingBindingSite = surface"])
    for n in (1, 4):
        runs[f"surface_K1000_res{n}"] = (spec(1000.0), ["scaffoldingBindingSite = surface",
                                                         f"scaffoldingBindingResolution = {n}"])
    # The fluid runs cost four times a frozen step (the flip sweep), so they get half the time.
    runs["surface_K1000_flip"] = (spec(1000.0, total=FLIP_TOTAL), ["scaffoldingBindingSite = surface"] + FLIP_LINES)
    runs["vertex_K1000_flip"] = (spec(1000.0, total=FLIP_TOTAL), ["scaffoldingBindingSite = vertex"] + FLIP_LINES)
    return runs


def timing():
    """3000 steps with the lattice complete after 1100: what a step costs with each binding."""
    short = dict(total=3000 * DT, frame=600 * DT, add=10 * DT)
    return {
        "time_vertex": (spec(1000.0, **short), ["scaffoldingBindingSite = vertex"]),
        "time_surface": (spec(1000.0, **short), ["scaffoldingBindingSite = surface"]),
        "time_surface_res4": (spec(1000.0, **short), ["scaffoldingBindingSite = surface",
                                                       "scaffoldingBindingResolution = 4"]),
        "time_surface_flip": (spec(1000.0, **short), ["scaffoldingBindingSite = surface"] + FLIP_LINES),
        "time_vertex_flip": (spec(1000.0, **short), ["scaffoldingBindingSite = vertex"] + FLIP_LINES),
    }


def mesh():
    """Is the result now independent of the mesh? The lFace 10 production runs of the campaign
    (dt 0.03, 3 wall substeps, same seeds, 20 of their 40 ms) with the surface bond: the three
    stiffnesses and the second seed at K = 1000, plus the second seed of the lFace 20 surface run.
    The vertex-bond partners are the campaign's own p_L10_* and p_L20_K1000_s2."""
    surface = ["scaffoldingBindingSite = surface"]
    runs = {}
    for K in (100.0, 1000.0, 10000.0):
        runs[f"L10_surface_K{K:g}"] = (spec(K, lface=10.0), surface)
    runs["L10_surface_K1000_s2"] = (spec(1000.0, lface=10.0, seed=campaign.SEED + 1), surface)
    runs["L20_surface_K1000_s2"] = (spec(1000.0, lface=20.0, seed=campaign.SEED + 1), surface)
    return runs


def mesh_timing():
    short = dict(total=2000 * 0.03, frame=400 * 0.03, add=10 * 0.03, lface=10.0)
    return {
        "time_L10_vertex": (spec(1000.0, **short), ["scaffoldingBindingSite = vertex"]),
        "time_L10_surface": (spec(1000.0, **short), ["scaffoldingBindingSite = surface"]),
    }


SETS = {"benchmark": benchmark, "timing": timing, "mesh": mesh, "mesh_timing": mesh_timing}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root")
    parser.add_argument("lattice")
    parser.add_argument("--set", default="benchmark", choices=sorted(SETS))
    parser.add_argument("--only", default=None)
    args = parser.parse_args()
    runs = SETS[args.set]()
    for name in (args.only.split(",") if args.only else runs):
        run_spec, extra = runs[name]
        text = campaign.params(name, run_spec, args.lattice)
        if any(line.startswith("edgeFlipEnabled") for line in extra):
            text = text.replace("edgeFlipEnabled = false\n", "")
        text += "\n# surface-binding benchmark, analysis/surface_binding/make_runs.py\n" + "\n".join(extra) + "\n"
        os.makedirs(os.path.join(args.root, name), exist_ok=True)
        with open(os.path.join(args.root, name, "input.params"), "w") as handle:
            handle.write(text)
        print(f"{name}: steps={int(round(run_spec['total'] / run_spec['dt']))} K={run_spec['K']:g} {extra}")


if __name__ == "__main__":
    main()
