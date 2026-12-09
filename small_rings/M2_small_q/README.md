# kappa(M_2(F_q)) for q = 2, 3, 4, 5

## Statement

| q | kappa(M_2(F_q)) |
|---|-----------------|
| 2 | 3 |
| 3 | 5 |
| 4 | 7 |
| 5 | 9 |

Here kappa(R) is the least size of a set D such that every X in R has some d in D
with X + d singular. For prime q these values follow from paper II, Theorem 2.6,
and kappa(M_2(F_4)) = 7 is known from the literature (paper II, Table 1). The
computations below are independent checks. In each case the upper bound 2q - 1
is attained by the canonical set {0} u {x E_1j}.

## Programs

1. `m2_kappa.py` (SAT, PySAT with CaDiCaL 1.5.3). For each k it asks for a
   covering with at most k members. Symmetry normalisation: translate a member
   to 0; if two members have an invertible difference, map the other one to I
   by X -> PX, otherwise the second member is E11 and all differences are
   singular (two cases). Every set returned is re-verified by a brute-force
   check. Values below the answer are certified by UNSAT answers.
2. For q = 5 plain SAT is slow (the UNSAT instance kappa <= 8 was stopped
   unfinished after several minutes). Instead, the exhaustive search program
   `../M3_F3/program_A/cov.c` (generic in n and prime q, see the README there)
   excludes coverings of M_2(F_5) with 8 members.

## Reproduction

```
python3 m2_kappa.py                               # q = 2, 3, 4 (about 2 minutes, dominated by q = 4)
cc -O3 -o cov ../M3_F3/program_A/cov.c && ./cov 2 5 8   # q = 5: NO COVERING (about 20 s)
```

## Expected output

`logs/m2_kappa.log`, `logs/cov_n2_q5.log`:
```
4    7    0000 0002 0003 0010 0020 0030 1001   109.5s (12 SAT calls)
RESULT n=2 q=5 m=8 r=1..2: NO COVERING  (... found=0 time=21.9s)
```

Software: Python 3.14.2, python-sat 1.9.dev26 (CaDiCaL 1.5.3), Apple clang 12.
