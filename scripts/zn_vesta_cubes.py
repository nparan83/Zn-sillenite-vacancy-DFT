#!/usr/bin/env python3
# zn_vesta_cubes.py : display cubes for the structure/hole-band figure (VESTA).
#  - grid and atoms shifted by SHIFT (fractional, periodic roll; chosen so that no [BiO4]/[BiO3]/[ZnO4] unit is cut by the cell boundary);
#  - only Bi_tet, Zn and the O(3) atoms are listed (the framework is left out of the picture, the data are complete);
#  - ILDOS cubes (S60, V1P0) unchanged in value; ELF cubes (BB2, AB1) masked for display: kept only 1.0-2.3 A from a Bi_tet
#    and > 1.2 A from every O, set to 0 elsewhere (stated in the caption).
import os, sys, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z3 as z3
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); OUT = B + '/figures/vesta'; os.makedirs(OUT, exist_ok=True)
ELF = sys.argv[1] if len(sys.argv) > 1 else '/tmp/elf'; SHIFTS = {'ildos': (0.9, 0.8, 0.9), 'elf': (0.1, 0.0, 0.1)}   # searched on a 1/20 grid: all units whole (ILDOS), both Bi units whole (ELF)
def rcube(f):
    L = open(f).read().split('\n'); nat = int(L[2].split()[0]); g = [L[3 + i].split() for i in range(3)]
    n = [int(x[0]) for x in g]; v = np.array([[float(q) for q in x[1:]] for x in g])
    A = [L[6 + i].split() for i in range(nat)]
    return L[:2], n, v, A, np.array(' '.join(L[6 + nat:]).split(), float).reshape(n)
def wcube(f, head, n, v, A, d):
    with open(f, 'w') as o:
        o.write(head[0] + '\n' + head[1] + '\n%5d %12.6f %12.6f %12.6f\n' % (len(A), 0, 0, 0))
        for i in range(3): o.write('%5d %12.6f %12.6f %12.6f\n' % (n[i], *v[i]))
        for a in A: o.write('%5d %12.6f %12.6f %12.6f %12.6f\n' % (int(a[0]), float(a[1]), *a[2]))
        flat = d.reshape(-1)
        for i in range(0, len(flat), 6): o.write(''.join('%13.5e' % x for x in flat[i:i + 6]) + '\n')
for a, src, kind in (('S60', B + '/data/ildos/S60_ildos.cube', 'ildos'), ('V1P0', B + '/data/ildos/V1P0_ildos.cube', 'ildos'),
                     ('BB2', ELF + '/BB2_elf.cube', 'elf'), ('AB1', ELF + '/AB1_elf.cube', 'elf')):
    head, n, v, A, d = rcube(src); lab = [o[1] for o in z3.yapi(a)[0]]
    if len(lab) != len(A): sys.exit('%s atom count' % a)
    cell = v * np.array(n)[:, None]; inv = np.linalg.inv(cell)
    R = np.array([[float(q) for q in x[2:5]] for x in A]); SHIFT = SHIFTS[kind]; F = (R @ inv + np.array(SHIFT)) % 1.0; Rs = F @ cell
    d = np.roll(d, tuple(int(round(s * k)) for s, k in zip(SHIFT, n)), axis=(0, 1, 2))
    if kind == 'elf':
        P = np.indices(n).reshape(3, -1).T @ v
        img = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) @ cell
        tb = cKDTree((Rs[[lab.index('BiI'), lab.index('BiII')]][None] + img[:, None]).reshape(-1, 3)).query(P)[0] * 0.529177
        to = cKDTree((Rs[[i for i, x in enumerate(A) if x[0] == '8']][None] + img[:, None]).reshape(-1, 3)).query(P)[0] * 0.529177
        d = np.where((tb >= 1.0) & (tb <= 2.3) & (to > 1.2), d.reshape(-1), 0.0).reshape(n)
    RA = Rs * 0.529177; keep = []; note = ''
    for c, p in (('BiI', 'P'), ('BiII', 'Q'), ('Zn', 'Z')):
        u = [lab.index(c)] + [i for i, l in enumerate(lab) if len(l) == 2 and l[0] == p and l[1].isdigit()]
        whole = max(np.linalg.norm(RA[i] - RA[u[0]]) for i in u[1:]) <= 2.6
        if whole: keep += u
        elif c == 'Zn': note = ' [Zn unit cut by the boundary: left out]'
        else: sys.exit('%s: %s unit cut by the boundary' % (a, c))
    Fk = F[keep]
    print('%-4s %-5s atoms kept %d (%s) | frac range %.3f-%.3f | data max %.4f%s' % (a, kind, len(keep), ' '.join(lab[i] for i in keep), Fk.min(), Fk.max(), d.max(), note))
    wcube('%s/%s_%s_vesta.cube' % (OUT, a, kind), head, n, v, [[A[i][0], A[i][1], list(Rs[i])] for i in keep], d)
