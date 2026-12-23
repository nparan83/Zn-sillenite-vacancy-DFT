#!/usr/bin/env python3
# zn_orbits.py : number of oxygen sites / vacancy pairs and of symmetry-inequivalent ones in the H, T and M cells (Table 1); 0 core-h
# rotations of point group 23 that keep the Zn site and the lattice and map the ideal decorated structure onto itself. Usage: python3 scripts/zn_orbits.py
import sys, os, itertools as it, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z7, zn_z3 as z3   # zn_z7 registers the M cell
ROT = []
for p in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    for sg in it.product((1, -1), repeat=3):
        if np.prod(sg) == 1:
            M = np.zeros((3, 3)); M[range(3), p] = sg; ROT.append(M)
cls = lambda l: l if l in ('Bi', 'O1', 'O2', 'Zn') else 'Bt' if l[:2] == 'Bi' else 'O3'
def perms(ad):
    at, cv = z3.yapi(ad)[:2]; lab = [o[1] for o in at]; F = np.array([o[2] for o in at], float); C = np.array(cv, float); Ci = np.linalg.inv(C); X = F @ C; z = lab.index('Zn'); out = []
    for M in ROT:
        L = C @ M.T @ Ci
        if abs(L - np.round(L)).max() > 1e-6: continue
        f = ((X - X[z]) @ M.T + X[z]) @ Ci; pm = []
        for i in range(len(f)):
            d = f[i] - F; d -= np.round(d); r = np.linalg.norm(d @ C, axis=1); j = int(r.argmin())
            if r[j] > 0.04 or cls(lab[j]) != cls(lab[i]): break
            pm.append(j)
        if len(pm) == len(f): out.append(pm)
    return lab, out
def orbits(sets, P):
    S = {frozenset(s) for s in sets}; n = len(S); k = 0
    while S: s = next(iter(S)); S -= {frozenset(p[i] for i in s) for p in P}; k += 1
    return n, k
for ad, c in (('S60', 'H'), ('S60T', 'T'), ('S60M', 'M')):
    lab, P = perms(ad); g = lambda t: [i for i, l in enumerate(lab) if t(l)]
    A, B1, B2, F = g(lambda l: l[0] == 'Z' and l != 'Zn'), g(lambda l: l[0] == 'P'), g(lambda l: l[0] == 'Q'), g(lambda l: l in ('O1', 'O2')); s = lambda L: [(i,) for i in L]; c2 = it.combinations
    T = (('A', s(A)), ('B', s(B1 + B2)), ('C', s(F)), ("B+B'", it.product(B1, B2)), ('B+B', list(c2(B1, 2)) + list(c2(B2, 2))), ('A+B', it.product(A, B1 + B2)), ('A+A', c2(A, 2)), ('B+C', it.product(B1 + B2, F)), ('A+C', it.product(A, F)), ('C+C', c2(F, 2)))
    print('%s cell (%d rotations): ' % (c, len(P)) + ' | '.join('%s %d -> %d' % ((n,) + orbits(q, P)) for n, q in T))
