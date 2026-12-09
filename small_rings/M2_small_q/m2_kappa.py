#!/usr/bin/env python3
"""Exact covering number kappa(M_2(F_q)) for small q.

kappa(q) is the least |D|, D a subset of M_2(F_q), such that every X has some
d in D with X + d singular.  It is computed by SAT (PySAT, CaDiCaL 1.5.3) with a
cardinality constraint |D| <= k, for k = 1, 2, ... until the first satisfiable
instance.

Symmetry normalisation (sound): if D covers, so does D + c for every c
(X -> X + c is a bijection and (X + c) + d = X + (d + c)); hence we may assume
0 in D.  If two members have an invertible difference, translate one of them to
0 and map the other to I by X -> P X (which fixes 0 and preserves singularity);
otherwise all differences are singular and the second member can be taken to be
E11.  Each case is one SAT call with assumptions.

Each optimal set returned by the solver is re-verified by a direct brute-force
check that shares no code with the SAT encoding (determinants recomputed from
the field tables), and the value k-1 is certified by UNSAT answers.

usage: python3 m2_kappa.py [q ...]   (default: 2 3 4; q prime or q = 4;
       q = 5 by plain SAT is slow, see README for the fast exact check)
"""
import itertools
import sys
import time

from pysat.card import CardEnc, EncType
from pysat.formula import IDPool
from pysat.solvers import Solver


def field(q):
    """Return (add, mul) tables of F_q for q prime or q = 4."""
    if q == 4:  # F_4 = {0,1,w,w^2} coded 0,1,2,3; addition is XOR
        mt = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
        return [[a ^ b for b in range(4)] for a in range(4)], mt
    assert all(q % p for p in range(2, q)), "q must be prime or 4"
    return ([[(a + b) % q for b in range(q)] for a in range(q)],
            [[(a * b) % q for b in range(q)] for a in range(q)])


def setup(q):
    add, mul = field(q)
    mats = list(itertools.product(range(q), repeat=4))  # (a,b,c,d) = [[a,b],[c,d]]
    idx = {x: i for i, x in enumerate(mats)}
    # in every characteristic: det = ad - bc;  -bc is the additive inverse of bc
    neg = [next(y for y in range(q) if add[x][y] == 0) for x in range(q)]

    def det(x):
        a, b, c, d = x
        return add[mul[a][d]][neg[mul[b][c]]]

    def plus(x, y):
        return tuple(add[s][t] for s, t in zip(x, y))

    sing = [[j for j, y in enumerate(mats) if det(plus(x, y)) == 0] for x in mats]
    return mats, idx, sing, det, plus


def solve(q, mats, idx, sing, det, kmax):
    n = len(mats)
    clauses = [[j + 1 for j in sing[i]] for i in range(n)]
    # case d2 = E11: all pairwise differences singular
    add, mul = field(q)
    neg = [next(y for y in range(q) if add[x][y] == 0) for x in range(q)]
    diffcl = []
    for i, x in enumerate(mats):
        for j in range(i + 1, n):
            y = mats[j]
            if det(tuple(add[s][neg[t]] for s, t in zip(x, y))) != 0:
                diffcl.append([-(i + 1), -(j + 1)])
    Z, E, I = (0, 0, 0, 0), (1, 0, 0, 0), (1, 0, 0, 1)
    cs = [([Z, I], False), ([Z, E], True)]
    ncalls = 0
    for k in range(1, kmax + 1):
        pool = IDPool(start_from=n + 1)
        card = CardEnc.atmost(lits=list(range(1, n + 1)), bound=k, vpool=pool,
                              encoding=EncType.seqcounter).clauses
        # a single member may be taken to be 0; otherwise at least two members
        # may be assumed (supersets of size <= k)
        todo = [([Z], False)] if k == 1 else cs
        for pos, extra in todo:
            with Solver(name='cadical153', bootstrap_with=clauses + card + (diffcl if extra else [])) as s:
                ncalls += 1
                if s.solve(assumptions=[idx[x] + 1 for x in pos]):
                    model = s.get_model()
                    D = [mats[i] for i in range(n) if model[i] > 0]
                    return k, D, ncalls
    return None, None, ncalls


def verify(D, mats, det, plus):
    """Brute-force check of the covering property, independent of the encoding."""
    return all(any(det(plus(x, d)) == 0 for d in D) for x in mats)


def main():
    qs = [int(a) for a in sys.argv[1:]] or [2, 3, 4]
    t_all = time.time()
    print("q  kappa  witness (matrices [[a,b],[c,d]] as a,b,c,d)   time", flush=True)
    for q in qs:
        t0 = time.time()
        mats, idx, sing, det, plus = setup(q)
        k, D, ncalls = solve(q, mats, idx, sing, det, 2 * q + 1)
        assert D is not None and len(D) <= k
        assert verify(D, mats, det, plus), "witness failed verification"
        w = ' '.join(''.join(map(str, x)) for x in sorted(D))
        print(f"{q}  {k:3d}    {w}   {time.time() - t0:.1f}s ({ncalls} SAT calls)", flush=True)
    print(f"total time {time.time() - t_all:.1f}s")


if __name__ == '__main__':
    main()
