Written by lattice_solver_study.py (parts A and B in one run, parts C and D in a second: --parts).

lattice: 3761 subunits, 5178 bonds; mobility 0.1 nm/(pN us), rotational 0.01 /(pN nm us)

## A. Conjugate-gradient iterations to 1e-4 (unpreconditioned, as the code)

| subunits | gagKtheta | dt (us) | cond(A) | CG, white force | CG, smooth force |
|---|---|---|---|---|---|
| 49 | 1000 | 0.06 | 98 | 43 | 33 |
| 49 | 1000 | 0.24 | 387 | 82 | 63 |
| 49 | 1000 | 0.96 | 1546 | 151 | 117 |
| 375 | 1000 | 0.06 | 124 | 51 | 39 |
| 375 | 1000 | 0.24 | 494 | 102 | 82 |
| 375 | 1000 | 0.96 | 1974 | 196 | 174 |
| 1500 | 1000 | 0.06 | 145 | 56 | 45 |
| 1500 | 1000 | 0.24 | 576 | 110 | 96 |
| 1500 | 1000 | 0.96 | 2300 | 217 | 205 |
| 3761 | 1000 | 0.06 | 145 | 56 | 46 |
| 3761 | 1000 | 0.24 | 579 | 113 | 101 |
| 3761 | 1000 | 0.96 | 2312 | 223 | 217 |
| 49 | 10000 | 0.06 | 966 | 109 | 85 |
| 49 | 10000 | 0.24 | 3862 | 205 | 149 |
| 49 | 10000 | 0.96 | 15444 | 322 | 252 |
| 375 | 10000 | 0.06 | 1233 | 154 | 124 |
| 375 | 10000 | 0.24 | 4930 | 300 | 250 |
| 375 | 10000 | 0.96 | 19716 | 565 | 523 |
| 1500 | 10000 | 0.06 | 1438 | 172 | 145 |
| 1500 | 10000 | 0.24 | 5747 | 347 | 312 |
| 1500 | 10000 | 0.96 | 22986 | 681 | 661 |
| 3761 | 10000 | 0.06 | 1444 | 177 | 154 |
| 3761 | 10000 | 0.24 | 5774 | 358 | 338 |
| 3761 | 10000 | 0.96 | 23094 | 707 | 726 |

## B. Spectrum of the lattice's relaxation rates, S H S (per us)

| subunits | gagKtheta | largest rate | modes slower than 1/0.06 us | slower than 1/0.96 us | slowest 12 rates (per us) |
|---|---|---|---|---|---|
| 375 | 1000 | 2055 | 419 of 2250 | 58 | -4.8e-06, -4.2e-06, -3.8e-06, -1.6e-06, 1.3e-06, 8.6e-06, 0.0057, 0.0058, 0.027, 0.028, 0.051, 0.069 |
| 1500 | 1000 | 2395 | 1664 of 9000 | 229 | -4.1e-06, -3.7e-06, -3.2e-06, -2.2e-06, -1.7e-06, 1.1e-08, 0.00047, 0.00049, 0.0022, 0.0027, 0.005, 0.0073 |
| 375 | 10000 | 20537 | 179 of 2250 | 26 | -5.1e-05, -4.5e-05, -4.1e-05, -1.7e-05, 1.6e-05, 9.7e-05, 0.016, 0.018, 0.078, 0.085, 0.13, 0.21 |
| 1500 | 10000 | 23943 | 716 of 9000 | 99 | -4.4e-05, -3.9e-05, -3.4e-05, -2.2e-05, -1.7e-05, 1.5e-06, 0.0013, 0.0014, 0.0064, 0.0077, 0.015, 0.023 |

## C. Preconditioned CG, the full lattice, to 1e-4

| gagKtheta | dt (us) | preconditioner | iterations (white / smooth) |
|---|---|---|---|
| 1000 | 0.06 | none | 56 / 46 |
| 1000 | 0.06 | block Jacobi (6 x 6) | 44 / 47 |
| 1000 | 0.06 | incomplete LU, drop 0.01 (1.7x the non-zeros of A) | 7 / 18 |
| 1000 | 0.06 | incomplete LU, drop 0.001 (2.3x the non-zeros of A) | 3 / 3 |
| 1000 | 0.06 | exact factor | 1 / 1 |
| 1000 | 0.96 | none | 223 / 217 |
| 1000 | 0.96 | block Jacobi (6 x 6) | 161 / 177 |
| 1000 | 0.96 | incomplete LU, drop 0.01 (1.9x the non-zeros of A) | 2000 / 2000 |
| 1000 | 0.96 | incomplete LU, drop 0.001 (2.7x the non-zeros of A) | 5 / 12 |
| 1000 | 0.96 | exact factor | 1 / 1 |
| 10000 | 0.06 | none | 179 / 155 |
| 10000 | 0.06 | block Jacobi (6 x 6) | 132 / 142 |
| 10000 | 0.06 | incomplete LU, drop 0.01 (1.6x the non-zeros of A) | 2000 / 2000 |
| 10000 | 0.06 | incomplete LU, drop 0.001 (2.2x the non-zeros of A) | 5 / 7 |
| 10000 | 0.06 | exact factor | 1 / 1 |
| 10000 | 0.96 | none | 710 / 725 |
| 10000 | 0.96 | block Jacobi (6 x 6) | 481 / 545 |
| 10000 | 0.96 | incomplete LU, drop 0.01 (1.8x the non-zeros of A) | 2000 / 2000 |
| 10000 | 0.96 | incomplete LU, drop 0.001 (2.6x the non-zeros of A) | 2000 / 2000 |
| 10000 | 0.96 | exact factor | 1 / 1 |

## D. Cost of a factorisation against a product, the full lattice (scipy, one core)

A: 22566 unknowns, 508212 non-zeros (22.5 per row)
product A v (6 x 6 block rows): 0.628 ms
sparse LU, minimum degree: factor 164 ms, L+U 2011242 non-zeros (4.0x A), solve 3.40 ms = 5.4 products
sparse LU, COLAMD: factor 377 ms, L+U 4330794 non-zeros (8.5x A), solve 6.31 ms = 10.1 products
sparse LU, reverse Cuthill-McKee, banded (half bandwidth 497): factor 1762 ms, L+U 11652114 non-zeros (22.9x A), solve 15.20 ms = 24.2 products
