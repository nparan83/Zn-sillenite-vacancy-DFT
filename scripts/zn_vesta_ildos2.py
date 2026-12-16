#!/usr/bin/env python3
# zn_vesta_ildos2.py : ILDOS display cubes, version 2 (after the first VESTA render):
#  - only the two Bi_tet units (the [ZnO4] unit carries 0.0 % of the hole bands, data/zn_ildos.log; it cannot be kept whole
#    together with both Bi units by any cell shift, and a cut unit leaves stray lobes at the cell boundary);
#  - shift (0.0375, -0.0375, 0.07): both units centred, >= 0.18 cell from every face along c;
#  - grid averaged 2x2 in the a-b plane (160x160x100 -> 80x80x100) so that each file stays under 10 MB for Drive;
#  - isosurface level that encloses 50 % of the integral, recomputed on the averaged grid.
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z3 as z3
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); OUT = B + '/figures/vesta'; os.makedirs(OUT, exist_ok=True)
SHIFT = (0.0375, -0.0375, 0.07)
for a in ('S60', 'V1P0'):
    L = open('%s/data/ildos/%s_ildos.cube' % (B, a)).read().split('\n'); nat = int(L[2].split()[0]); g = [L[3 + i].split() for i in range(3)]
    n = [int(x[0]) for x in g]; v = np.array([[float(q) for q in x[1:]] for x in g]); A = [L[6 + i].split() for i in range(nat)]
    d = np.array(' '.join(L[6 + nat:]).split(), float).reshape(n); cell = v * np.array(n)[:, None]; dV = abs(np.linalg.det(v)); tot0 = d.sum() * dV
    lab = [o[1] for o in z3.yapi(a)[0]]
    R = np.array([[float(q) for q in x[2:5]] for x in A]); F = (R @ np.linalg.inv(cell) + np.array(SHIFT)) % 1.0; Rs = F @ cell
    d = np.roll(d, tuple(int(round(s * k)) for s, k in zip(SHIFT, n)), axis=(0, 1, 2))
    d = d.reshape(n[0] // 2, 2, n[1] // 2, 2, n[2]).mean(axis=(1, 3)); n2 = [n[0] // 2, n[1] // 2, n[2]]; v2 = v * np.array([2, 2, 1])[:, None]
    dV2 = abs(np.linalg.det(v2)); s = np.sort(d.ravel())[::-1]; c = np.cumsum(s) * dV2; lev = s[np.searchsorted(c, 0.5 * c[-1])]
    keep = [i for i, l in enumerate(lab) if l in ('BiI', 'BiII') or (len(l) == 2 and l[0] in 'PQ' and l[1].isdigit())]
    with open('%s/%s_ildos_v2.cube' % (OUT, a), 'w') as o:
        o.write(L[0] + '\n' + L[1] + '\n%5d %12.6f %12.6f %12.6f\n' % (len(keep), 0, 0, 0))
        for i in range(3): o.write('%5d %12.6f %12.6f %12.6f\n' % (n2[i], *v2[i]))
        for i in keep: o.write('%5d %12.6f %12.6f %12.6f %12.6f\n' % (int(A[i][0]), float(A[i][1]), *Rs[i]))
        f = d.reshape(-1)
        for i in range(0, len(f), 6): o.write(''.join('%12.4e' % x for x in f[i:i + 6]) + '\n')
    print('%-4s atoms %s | frac %.3f-%.3f | integral %.4f (orig %.4f) | 50%% level %.5f e/bohr3 | max %.4f' % (a, ' '.join(lab[i] for i in keep),
          F[keep].min(), F[keep].max(), d.sum() * dV2, tot0, lev, d.max()))
