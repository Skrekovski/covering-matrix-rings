# mkcfg.py setsfile extra  -> multisets: each set plus `extra` additional copies of its points (all multiset choices)
import sys, itertools
f, e = sys.argv[1], int(sys.argv[2])
for line in open(f):
    t = line.split('#')[0].split()
    if not t: continue
    k = int(t[0]); S = list(map(int, t[1:1+k]))
    for extra in itertools.combinations_with_replacement(range(k), e):
        M = S + [S[i] for i in extra]
        print(len(M), *M)
