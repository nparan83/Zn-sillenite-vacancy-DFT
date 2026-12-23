#!/usr/bin/env python3
# zn_m_geo.py : local structure of the final BM1/AM1 (M cell) and, as control, BB2/AB10 (H cell); 0 core-h
# prints Bi_tet/Zn-O(5 nearest), number of O within 2.6 A, and the atoms that moved > 0.6 A from the starting geometry
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z7b, zn_z1 as z, zn_z3 as z3
A = z.A_PBE
for a, c in (('BM1', 'M'), ('AM1', 'M'), ('BB2', 'H'), ('AB10', 'H')):
    if a not in z3.CONF: import zn_z6
    r = z3.r3_oku(a)
    if r is None or r.get('eksik') or not (r['jd'] and r['bf']): print('%-5s rel_k223 yok/yakinsamamis' % a); continue
    at = z3.yapi(a)[0]; X = r['X']; L = z.CELLS[c]; lab = [o[1] for o in at]
    if [x[0] for x in X] != [o[0] for o in at]: print('%-5s atom sirasi uyusmuyor' % a); continue
    d = lambda p, q: z.mimg(p, q, L)[0] * A
    ox = [j for j, x in enumerate(X) if x[0] == 'O']
    print('%-5s E %.8f Ry' % (a, r['E']))
    for b in ('BiI', 'BiII', 'Zn'):
        i = lab.index(b); s = sorted((d(X[i][2], X[j][2]), lab[j]) for j in ox)[:5]
        print('   %-4s CN(2.6) %d | %s' % (b, sum(q[0] < 2.6 for q in s), '  '.join('%.2f %s' % q for q in s)))
    mv = sorted(((d(X[j][2], at[j][2]), lab[j]) for j in range(len(X))), reverse=True)
    print('   kayma > 0.6 A: %s | en buyuk 3: %s' % ([m[1] for m in mv if m[0] > 0.6] or 'yok', ' '.join('%s %.2f' % (m[1], m[0]) for m in mv[:3])))
