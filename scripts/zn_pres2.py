#!/usr/bin/env python3
# zn_pres2.py : residual pressure (80 Ry, +3.08 kbar cutoff offset from zn_pres.log) and harmonic dE = -P^2 V/(2 B0)
# for the configurations added after zn_pres (z6, z6b). E source: rel_k223 if it finished, else sp_k223 (as zn_z6 oku).
import os, re, sys
S = os.environ.get('SILZ', '/arf/scratch/nparan/SilenitZn') + '/03_site/'
RY, DP, B0, A = 13.605693, 3.08, 48.0, 10.3859
V = 1.5 * A ** 3 * 1e-30
O58 = ['BB2'] + ['AB%d' % i for i in range(4, 13)] + ['BS2', 'BS3', 'BS4']
O59 = ['V1P0', 'V1Q1', 'V1P1', 'V1Q0', 'V1Z0', 'V1Z1', 'V1P3b']
def last(p, t):
    m = re.findall(p, t, re.M); return float(m[-1]) if m else None
def get(a, only=None):
    for s in ((only,) if only else ('rel_k223', 'sp_k223')):
        f = S + a + '/' + s + '/run.out'
        if not os.path.exists(f): continue
        t = open(f, errors='ignore').read()
        E, P = last(r'^!\s+total energy\s+=\s+(-?[\d.]+)', t), last(r'P=\s*(-?[\d.]+)', t)
        if E is not None and 'JOB DONE' in t: return s, E, P
    return None
def dEh(P): Pc = (P + DP) * 1e8; return -Pc ** 2 * V / (2 * B0 * 1e9) / 1.602176634e-19 * 1000
for grp in (O58, O59):
    r = {a: get(a) for a in grp}
    if r[grp[0]] is None: sys.exit('reference %s missing' % grp[0])
    s0, E0, P0 = r[grp[0]]
    print('== ref %s (%s) ==  conf  src       P80   P(+3.08)   dEh_rel  dE_meV  dE+dEh  r3-sp(meV)' % (grp[0], s0))
    for a in grp:
        if r[a] is None: print('%-6s missing' % a); continue
        s, E, P = r[a]; d = (E - E0) * RY * 1000; h = dEh(P) - dEh(P0)
        q = get(a, 'sp_k223'); c = '%+8.1f' % ((E - q[1]) * RY * 1000) if (s == 'rel_k223' and q) else '      -'
        print('%-6s %-9s %+7.2f %+9.2f %9.2f %8.1f %8.1f %s' % (a, s, P, P + DP, h, d, d + h, c))
