#!/usr/bin/env python3
# zn_elf_attr.py : 3D ELF attractor search (Tur 1: topological alternative to the radial-profile descriptor).
# Grid local maxima (26 neighbours, periodic) of the NC ELF cubes (data/z4_elf.tgz: S60, V1P0, BB2; data/z5_elf.tgz: AB1, BS1, BC1).
# A maximum is assigned to the nearest nucleus (periodic); for every Bi the highest maximum in its cell at 0.8-2.6 A is reported
# with its distance from Bi, the angle to the nearest O and the distance from the maximum to the nearest O nucleus.
import os, sys, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z3 as z3
D = sys.argv[1] if len(sys.argv) > 1 else '/tmp/elf'; BOHR = 0.529177
def cube(f):
    L = open(f).read().split('\n'); nat = int(L[2].split()[0]); g = [L[3 + i].split() for i in range(3)]
    n = [int(x[0]) for x in g]; v = np.array([[float(q) for q in x[1:]] for x in g]) * BOHR
    R = np.array([[float(q) for q in L[6 + i].split()[2:5]] for i in range(nat)]) * BOHR
    return n, v, R, np.array(' '.join(L[6 + nat:]).split(), float).reshape(n)
for a in ('S60', 'V1P0', 'BB2', 'AB1', 'BS1', 'BC1'):
    n, v, R, d = cube('%s/%s_elf.cube' % (D, a)); lab = [o[1] for o in z3.yapi(a)[0]]; el = [o[0] for o in z3.yapi(a)[0]]
    mx = np.ones(d.shape, bool)
    for s in [(i, j, k) for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1) if (i, j, k) != (0, 0, 0)]:
        mx &= d >= np.roll(d, s, axis=(0, 1, 2))
    idx = np.argwhere(mx); val = d[mx]; P = idx @ v
    A = v * np.array(n)[:, None]; img = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) @ A
    RP = (R[None] + img[:, None]).reshape(-1, 3); own = np.tile(np.arange(len(R)), len(img)); T = cKDTree(RP)
    dist, nn = T.query(P); at = own[nn]
    Oi = [i for i, e in enumerate(el) if e == 'O']; TO = cKDTree((R[Oi][None] + img[:, None]).reshape(-1, 3))
    best = {}
    for p, x, r, i in zip(P, val, dist, at):
        if el[i] == 'Bi' and 0.8 <= r <= 2.6 and x > best.get(i, (-1,))[0]: best[i] = (x, r, p)
    out = []
    for i in range(len(R)):
        if el[i] != 'Bi': continue
        if i not in best: out.append((lab[i], i, None)); continue
        x, r, p = best[i]; c = RP[np.argmin(np.linalg.norm(RP - p, axis=1))]
        b = p - c; dO, _ = TO.query(p)
        vO = TO.data[np.argsort(np.linalg.norm(TO.data - c, axis=1))[:6]] - c
        ang = min(np.degrees(np.arccos(np.clip(b @ w / np.linalg.norm(b) / np.linalg.norm(w), -1, 1))) for w in vO)
        out.append((lab[i], i, (x, r, dO, ang)))
    fw = [o[2] for o in out if o[0] == 'Bi' and o[2]]
    s = ' | '.join('%s %s' % (o[0], 'no maximum' if o[2] is None else 'ELF %.3f @ %.2f A, max-O %.2f A, %3.0f deg from nearest-O bond' % o[2]) for o in out if o[0] in ('BiI', 'BiII'))
    print('%-4s %s' % (a, s))
    if a in ('BS1', 'BB2'): print('     framework Bi #7 (approached by Q0): %s' % ('ELF %.3f @ %.2f A, max-O %.2f A, %3.0f deg' % out[6][2] if out[6][2] else 'no maximum'))
    print('     framework Bi: %d/36 with maximum; ELF %.3f-%.3f @ %.2f-%.2f A, max-O %.2f-%.2f A%s' % (len(fw), min(f[0] for f in fw), max(f[0] for f in fw),
          min(f[1] for f in fw), max(f[1] for f in fw), min(f[2] for f in fw), max(f[2] for f in fw),
          '; none: ' + ', '.join('#%d' % (o[1] + 1) for o in out if o[0] == 'Bi' and not o[2]) if len(fw) < 36 else ''))
