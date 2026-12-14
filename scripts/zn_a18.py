#!/usr/bin/env python3
# zn_a18.py : numbers of the manuscript that had no file behind them (Tur 1 audit, item A18), each read from a stored output.
import os, sys, re, gzip, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z1 as z, zn_z3 as z3
B = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); E, S = B + '/calculations/04_elek', B + '/calculations/03_site'
rd = lambda f: gzip.open(f, 'rt').read()
print('1. Loewdin total populations (PAW projwfc, calculations/04_elek/AD/proj.out.gz; atoms 37 Bi-I, 38 Bi-II, 39 Zn)')
for a in ('S60', 'V1P0', 'BB2'):
    t = rd('%s/%s/proj.out.gz' % (E, a)); q = {int(i): float(v) for i, v in re.findall(r'Atom #\s*(\d+): total charge =\s*([\d.]+), s', t)}
    print('   %-4s Bi-I %.4f  Bi-II %.4f  Zn %.4f' % (a, q[37], q[38], q[39]))
print('2. Norm of the residual force vector in the PAW scf (calculations/04_elek/AD/paw.out.gz)')
for a in ('S60', 'V1P0', 'BB2'):
    print('   %-4s Total force = %s Ry/bohr' % (a, re.findall(r'Total force =\s+([\d.]+)', rd('%s/%s/paw.out.gz' % (E, a)))[-1]))
at = z.kur('H'); n = 0
for o in at:
    if o[1] == 'O2':
        if n == 2: c0 = o
        n += 1
bi2 = [o for o in at if o[1] == 'BiII'][0]
print('3. Ideal Bi-II to C0 (= O2_02, the O(2) on the threefold axis of Bi-II), a = %.4f A: %.3f A' % (z.A_PBE, z.mimg(bi2[2], c0[2], z.CELLS['H'])[0] * z.A_PBE))
def final(f):
    t = rd(f); b = t.split('Begin final coordinates')[1].split('End final')[0].split('ATOMIC_POSITIONS')[1]
    return [[w[0], None, [float(q) for q in w[1:4]]] for w in (l.split() for l in b.splitlines()[1:]) if len(w) >= 4]
print('4. Closest O(3) of Bi-II to framework Bi atom 7 (index 6), final geometries (rel_k223/run.out.gz)')
for a in ('BS1', 'BB2'):
    X = final('%s/%s/rel_k223/run.out.gz' % (S, a)); lab = [o[1] for o in z3.yapi(a)[0]]
    if lab[6] != 'Bi': sys.exit('atom 7 not framework Bi')
    d = min((z.mimg(X[6][2], X[i][2], z.CELLS['H'])[0] * z.A_PBE, lab[i]) for i in range(len(X)) if lab[i][0] == 'Q')
    print('   %-4s %.3f A (%s)' % (a, d[0], d[1]))
print('5. Framework-Bi ELF prominence, main setting (data/zn_z5_tr2.csv; Rm 2.6 A, theta 45, dr 0.05)')
R = list(csv.DictReader(open(B + '/data/zn_z5_tr2.csv')))
for a in ('AB1', 'BS1', 'BC1'):
    v = sorted((float(r['prominence']), int(r['atom'])) for r in R if r['yapi'] == a and r['site'] == 'fw' and float(r['Rm']) == 2.6 and float(r['theta']) == 45 and float(r['dr']) == 0.05)
    print('   %-4s n %d  min %.4f (atom %d)  second %.4f (atom %d)  max %.4f' % (a, len(v), v[0][0], v[0][1], v[1][0], v[1][1], v[-1][0]))
import math
print('6. O atoms within 2.6 A of Bi_tet and within 45 deg of the Bi -> vacant O(3) site direction (final geometries)')
for a, f, b, v in (('V1P0', 'V1P0/run.out.gz', 'BiI', 'P0'), ('BB2', 'BB2/rel_k223/run.out.gz', 'BiI', 'P0'), ('BB2', 'BB2/rel_k223/run.out.gz', 'BiII', 'Q1')):
    X = final('%s/%s' % (S, f)); lab = [o[1] for o in z3.yapi(a)[0]]; ib = lab.index(b)
    vs = [o for o in at if o[1] == v][0]                                  # ideal vacant site
    L = [[q * z.A_PBE for q in r] for r in z.CELLS['H']]
    def vec(p, q): return z.cart([((q[c] - p[c]) + .5) % 1 - .5 for c in range(3)], L)
    u = vec(X[ib][2], vs[2]); nu = math.sqrt(sum(c * c for c in u)); hit = []
    for i, x in enumerate(X):
        if x[0] != 'O': continue
        w = vec(X[ib][2], x[2]); nw = math.sqrt(sum(c * c for c in w))
        ang = math.degrees(math.acos(max(-1, min(1, sum(p * q for p, q in zip(u, w)) / nu / nw))))
        if nw < 2.6 and ang < 45: hit.append('%s %.2f A %.0f deg' % (lab[i], nw, ang))
    print('   %-4s %-4s -> %s: %s' % (a, b, v, ', '.join(hit) or 'none'))
import glob, collections
print('7. forc_conv_thr in the stored relaxation inputs (calculations/03_site)')
for pat in ('*/run.in', '*/rel_k223/run.in'):
    c = collections.Counter()
    for f in glob.glob('%s/%s' % (S, pat)):
        t = open(f).read()
        if 'relax' in t: c[re.search(r'forc_conv_thr\s*=\s*(\S+)', t).group(1)] += 1
    print('   %-17s %s' % (pat, dict(c)))
