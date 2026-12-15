| case | subunits | solve | finished | reached (iteration, subunits) | ms / step, hold | ms / step, growth | CG / step | builds | cut | negative-curvature stops | ceiling stops | E_bond | E_lattice | stretch (nm) | host, threads, load |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| c_K1000 | 1000 | new | yes | 22000, 1000 | 4.3 | 3.8 | 2.9 | 1081 | 4.8 % | 2 | 0 | 305 | 1636 | 1.86 | Yues-MacBook-Pro.local, 4, 2.99 -> 3.60 |
| cp_K1000 | 3000 | old | yes | 12000, 3000 | 34.7 | 26.8 | 36.0 | 0 | 0.0 % | 0 | 0 | 239 | 55 | 0.75 | Yues-MacBook-Pro.local, 4, 2.89 -> 2.99 |
| cp_K1000 | 3000 | new | yes | 12000, 3000 | 12.5 | 35.1 | 2.8 | 3077 | 0.0 % | 0 | 0 | 239 | 55 | 0.75 | Yues-MacBook-Pro.local, 4, 3.53 -> 2.89 |
| cp_K1000 | 3761 | old | yes | 13000, 3761 | 42.7 | 32.0 | 35.8 | 0 | 0.0 % | 0 | 0 | 282 | 62 | 0.76 | Yues-MacBook-Pro.local, 4, 4.47 -> 3.67 |
| cp_K1000 | 3761 | new | yes | 13000, 3761 | 15.5 | 45.2 | 2.8 | 3830 | 0.0 % | 0 | 0 | 282 | 62 | 0.76 | Yues-MacBook-Pro.local, 4, 2.92 -> 4.47 |

| case | subunits | old, ms / step | new, ms / step | old / new | old / new, growth |
|---|---|---|---|---|---|
| cp_K1000 | 3000 | 34.7 | 12.5 | 2.77 | 0.76 |
| cp_K1000 | 3761 | 42.7 | 15.5 | 2.76 | 0.71 |


`c_K1000_N1000_old` of this repeat is left out: the Mac went to sleep during it (11 627 s for the run), so its heartbeat is void. Its `_new` half ran before that: 4.3 ms a step, as in the first pass.
