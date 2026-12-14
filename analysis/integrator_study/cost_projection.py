#!/usr/bin/env python3
"""Wall-clock of growing the complete NERDSS lattice under the options of docs/integrator_options.md.

    ~/anaconda3/bin/python cost_projection.py

A model, not a measurement. Inputs, all for a Xeon 6248R node with 4 threads:

  measured by the production jobs (analysis/nerdss_lattice/README.md):
    clamped 300 nm sheet, gagK* = 1000:        3.0 ms + 0.023 ms per subunit, a step of 0.06 us
    periodic 400 nm tile with flips, Ktheta 1e4: 22 ms at the start; 0.064 ms per subunit is the README's
                                               projection from 109 against 39 solver iterations
  from the profile of this study (one Mac thread, 550 subunits, K = 1000: the solve 45 % of the step,
  the rest of the scaffold work 37 %, of which 25 % sits in an OpenMP region):
    on 4 threads the solve is about 70 % of the per-subunit cost at K = 1000, i.e. 0.016 ms for about
    50 force evaluations: 0.32 us per subunit per lattice force evaluation; the rest, 0.007 ms, is the
    Mesh's own lattice energy (twice a step) and allocation
  from lattice_solver_study.py and stale_preconditioner_test.py:
    conjugate-gradient iterations of the present solve against the step (K = 1000: 46 / 66 / 88 at
    0.06 / 0.12 / 0.24 us in the ladder; Ktheta 1e4: about 2.8 times that, capped at 200 by the code);
    with a factorisation a few steps old: 5 iterations at any step, each one force evaluation and
    one solve worth about 4 force evaluations (3.4 ms against 0.69 ms for 5178 bonds)
  from the implemented preconditioner (docs/integrator_options.md section 9; profile of
  t_Kth1e4_dt0.06_factor at 525 to 575 subunits against the profile above, with the Mesh's two
  lattice-energy passes as the common yardstick):
    one preconditioned iteration costs about 1.7 force evaluations (the block solve 0.45 of one, the rest
    copies), a factor build 63; at 3.4 (K = 1000) and 4.8 (Ktheta 1e4) iterations a step and a build
    every 50 steps, 8 and 10.5 force evaluations a step
  flips: 2.6 attempts per 0.06 us; their share of the 22 ms is not measured on the Xeon and is taken
    as 13 % (the Mac's) to 30 %; a wall substep 0.9 ms.
"""

SUBUNITS = 3761
ADD_US = 74.0
EVAL = 0.32e-3          # ms per subunit per lattice force evaluation
OTHER = 0.007           # ms per subunit per step outside the solve, today
OTHER_CLEAN = 0.001     # with the Mesh energy off the per-step path
CG = {"K1000": {0.06: 46, 0.12: 66, 0.24: 88}, "Kth1e4": {0.06: 130, 0.12: 185, 0.24: 200}}
PCG_EVALS = 1 + 5 + 5 * 4                           # the study's estimate, before the implementation
PCG_EVALS_MEASURED = {"K1000": 8.0, "Kth1e4": 10.5}   # as implemented


def membrane(sheet, dt, flip_share):
    n_sub = max(1, round(dt / 0.04 + 0.499))
    if sheet == "clamped":
        return 3.0 + 0.7 * (n_sub - 2)
    flips = 22.0 * flip_share * dt / 0.06
    return 22.0 * (1 - flip_share) + flips + 0.9 * (n_sub - 2)


def hours(sheet, stiffness, dt, solver, flip_share=0.2):
    steps = SUBUNITS * ADD_US / dt
    mean_n = SUBUNITS / 2
    if solver == "present":
        lattice = (1 + CG[stiffness][dt]) * EVAL + OTHER
    elif solver == "implemented":
        lattice = PCG_EVALS_MEASURED[stiffness] * EVAL + OTHER
    elif solver == "implemented, energy off":
        lattice = PCG_EVALS_MEASURED[stiffness] * EVAL + OTHER_CLEAN
    else:
        lattice = PCG_EVALS * EVAL + OTHER_CLEAN
    return steps * (membrane(sheet, dt, flip_share) + lattice * mean_n) / 3.6e6


def main():
    solvers = ("present", "pcg", "implemented", "implemented, energy off")
    print("| sheet | lattice | dt (us) | present solver | study's estimate: factorised preconditioner, energy off the step | "
          "preconditioner as implemented | as implemented, and the energy off the step |")
    print("|---|---|---|---|---|---|---|")
    for sheet, stiffness in (("clamped", "K1000"), ("fluid", "Kth1e4")):
        for dt in (0.06, 0.12, 0.24):
            if sheet == "fluid":
                lo = [hours(sheet, stiffness, dt, s, 0.13) for s in solvers]
                hi = [hours(sheet, stiffness, dt, s, 0.30) for s in solvers]
                cells = [f"{min(a, b):.0f} to {max(a, b):.0f} h" for a, b in zip(lo, hi)]
            else:
                cells = [f"{hours(sheet, stiffness, dt, s):.0f} h" for s in solvers]
            print(f"| {sheet} | {stiffness} | {dt:g} | " + " | ".join(cells) + " |")


if __name__ == "__main__":
    main()
