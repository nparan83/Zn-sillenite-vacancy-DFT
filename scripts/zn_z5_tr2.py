#!/usr/bin/env python3
# zn_z5_tr2.py : radial-profile ELF descriptor (same definitions and settings as scripts/figures/figS2_elf_tr2.py, R15)
# applied to the H1 structures AB1, BS1, BC1 (cubes from z5_elf.tgz). Usage: ZN_SEKIL=<dir with *_elf.cube> python3 scripts/zn_z5_tr2.py
import os, sys, numpy as np
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'figures', 'figS2_elf_tr2.py')).read()
exec(src[:src.index('sat, PR = [], {}')])          # oku_cube, komsu, nokta, olc, SET from the figure script (no plotting)
W = os.environ.get('ZN_SEKIL', '.'); rows = []
for y in ('AB1', 'BS1', 'BC1'):
    d, Lc, o, Z, X = oku_cube(f'{W}/{y}_elf.cube'); assert (Z[:38] == 83).all(), 'first 38 atoms are not Bi'
    for ia in range(38):
        ad = 'Bi-I' if ia == 36 else 'Bi-II' if ia == 37 else 'fw'
        for (Rm, th, dr) in SET:
            q = olc(d, Lc, o, Z, X, ia, Rm, th, dr); rows.append((y, ia, ad, Rm, th, dr, q['pr'], q['r'], q['dO']))
open('zn_z5_tr2.csv', 'w').write('yapi,atom,site,Rm,theta,dr,prominence,r_max,maxO\n' + '\n'.join(','.join(map(str, r)) for r in rows) + '\n')
for y in ('AB1', 'BS1', 'BC1'):
    for (Rm, th, dr) in SET:
        R = [r for r in rows if r[0] == y and (r[3], r[4], r[5]) == (Rm, th, dr)]
        fw = [r for r in R if r[2] == 'fw']; t = {r[2]: r for r in R if r[2] != 'fw'}
        s = ' | '.join('%s %.3f @ %s O %s' % (k, t[k][6], '%.3f' % t[k][7] if t[k][7] == t[k][7] else '-', '%.2f' % t[k][8] if t[k][8] == t[k][8] else '-') for k in ('Bi-I', 'Bi-II'))
        print('%-4s Rm %.1f th %2d dr %.2f | %s | fw %.3f-%.3f (r %.3f-%.3f, O %.2f-%.2f)' % (y, Rm, th, dr, s, min(r[6] for r in fw), max(r[6] for r in fw),
              np.nanmin([r[7] for r in fw]), np.nanmax([r[7] for r in fw]), np.nanmin([r[8] for r in fw]), np.nanmax([r[8] for r in fw])))
