# Small rings: exact values by computer

Computational results on kappa(M_n(F_q)), the least size of a singular-sum
covering set of M_n(F_q), for small n and q.

Paper II: D. Dolžan, R. Škrekovski, *Covering matrix rings over finite fields by
translates of the singular matrices*.

| ring | result | method | folder | runtime | relation to paper II |
|---|---|---|---|---|---|
| M_2(F_q), q = 2,3,4,5 | kappa = 3, 5, 7, 9 | SAT with symmetry normalisation (q <= 4); exhaustive search `cov.c` (q = 5) | `M2_small_q/` | about 2 min (SAT), 20 s (q = 5) | independent check of Thm 2.6 and of Table 1 |
| M_2(F_2), M_3(F_2) | kappa = 3, 4 | brute force | `M4_F2/` | < 1 s | Table 1 |
| M_4(F_2) | kappa = 5 | orbit search + certificate with independent verifier | `M4_F2/` | < 1 s search, 4 s verification | Table 1 |
| M_3(F_3) | kappa = 7 | two independent exhaustive searches | `M3_F3/` | about 6 min and 20 min (r = 3), seconds otherwise | Table 1; supports Conjecture 1.2 |
| M_5(F_2) | kappa = 6; M_4(F_2) has exactly 596 orbits of minimum coverings | slice normal form + exhaustive search over the 596 orbits | `M5_F2_M3_F5/` | about 6 min | Section 3, Table 1 |
| M_3(F_5) | kappa >= 10 (so kappa in {10,...,13}); M_2(F_5) has exactly 105 orbits of 9-member coverings | slice normal form + exhaustive search over the 105 orbits | `M5_F2_M3_F5/` | about 8 min | Section 3, Table 1 |
| M_3(F_4) | kappa >= 9 (so kappa in {9,10}) | slice normal form + exhaustive search | `M3_F4/` | 5 s (m = 7), about 6 CPU-hours (m = 8) | Table 1 |

Each folder has a README with the exact statement, the method and the argument
why the symmetry reductions are sound, reproduction commands, expected output
and runtimes. Logs of the original runs are in the `logs/` subfolders.

## Software

* Python 3.14.2, python-sat 1.9.dev25 (CaDiCaL 1.5.3), numpy 2.5.5.
* C/C++: Apple clang 12.0.0, `-O3`, Apple arm64. On macOS a freshly compiled
  binary may need an ad-hoc signature: `codesign -f -s - <binary>`.
* Compiled binaries are not included; build them as described in each README.

## Tested here

Quick runs repeated from this folder (results agree with the logs):
`M2_small_q/` `m2_kappa.py` and `cov 2 5 8`; `M3_F3/` cov m = 6 with r = 1, 2 and the
m = 7 control, chk4 m = 6 R = 2 and m = 5 R = 3, the n = 2 comparison `cmp2.py`;
`M4_F2/` full search, certificate regeneration (byte-identical) and verification,
n = 2, 3 brute force; `M3_F4/` m2count (q = 4, k = 6), m2class (q = 3, k = 5;
q = 4, k = 7) and mkcfg (q = 4, m = 7, 8: identical files), obnf m = 7 (all) and
m = 8 (configurations 300-301). The long runs (M_3(F_3), r = 3; M_3(F_4), m = 8)
were not repeated.
