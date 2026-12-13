#!/usr/bin/env python3
# zn_ildos.py : real-space share of the narrow empty (ligand-hole) bands of S60 (2 bands) and V1P0 (1 band).
# Input: pp.x plot_num = 10 cubes (NC, k223, 80 Ry; windows in 04_elek/AD/ildos/ildos.in), archived as z6_ildos.tgz (md5 8358827a...).
# Each grid point is given to its nearest atom (periodic Voronoi cells); shares are summed by site group.
import os, sys, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z3 as z3
D = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'ildos')
def cube(f):
    L = open(f).read().split('\n'); nat = int(L[2].split()[0]); g = [L[3 + i].split() for i in range(3)]
    n = [int(x[0]) for x in g]; v = np.array([[float(q) for q in x[1:]] for x in g])
    R = np.array([[float(q) for q in L[6 + i].split()[2:5]] for i in range(nat)])
    d = np.array(' '.join(L[6 + nat:]).split(), float).reshape(n)
    return n, v, R, d
for a in ('S60', 'V1P0'):
    n, v, R, d = cube('%s/%s_ildos.cube' % (D, a)); lab = [o[1] for o in z3.yapi(a)[0]]
    if len(lab) != len(R): sys.exit('%s atom count' % a)
    A = v * np.array(n)[:, None]; dV = abs(np.linalg.det(v))
    img = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) @ A
    P = (R[None, :, :] + img[:, None, :]).reshape(-1, 3); own = np.tile(np.arange(len(R)), len(img))
    idx = np.indices(n).reshape(3, -1).T
    _, nn = cKDTree(P).query(idx @ v); w = np.bincount(own[nn], weights=d.reshape(-1), minlength=len(R)) * dV
    tot = w.sum(); grp = {}
    for i, l in enumerate(lab):
        k = l if l in ('BiI', 'BiII', 'Zn') else 'framework Bi' if l == 'Bi' else 'O(3) of Bi-I' if l[0] == 'P' else 'O(3) of Bi-II' if l[0] == 'Q' else 'O(3) of Zn' if l[0] == 'Z' else l
        grp[k] = grp.get(k, 0.) + w[i]
    print('%s: integral %.4f (grid %s, negative part %.4f)' % (a, tot, 'x'.join(map(str, n)), -d[d < 0].sum() * dV))
    for k, x in sorted(grp.items(), key=lambda t: -t[1]): print('   %-14s %6.3f  (%4.1f %%)' % (k, x, 100 * x / tot))
    top = np.argsort(-w)[:8]; print('   largest single atoms: ' + ', '.join('%s#%d %.3f' % (lab[i], i + 1, w[i]) for i in top))
