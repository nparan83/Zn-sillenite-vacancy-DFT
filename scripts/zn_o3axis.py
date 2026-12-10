#!/usr/bin/env python3
# zn_o3axis.py : position of the three O(3) atoms of each [BiO3] umbrella relative to the ideal 2a site and the ideal <111> axes
# (lattice aligned on the 36 framework Bi, as for the offset), for every B+B' configuration and for BB2/BB1 at a_exp.
# For each umbrella: Bi offset s along its vacancy direction u; for each O(3): radial distance R from the ideal 2a site, angle from its
# ideal axis, and the offset s* that Bi would need for its Bi-O distance if that O(3) sat on its ideal axis at the same R.
import sys, os, math, gzip, csv, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z3 as z3, zn_z1 as z
C = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'calculations', '03_site') + '/'
def fin(p):
    t = gzip.open(p, 'rt', errors='ignore').read(); k = t.rfind('ATOMIC_POSITIONS'); X = []
    for l in t[k:].splitlines()[1:]:
        w = l.split()
        if len(w) < 4 or w[0] not in ('Bi', 'Zn', 'O'): break
        X.append([w[0], None, [float(q) for q in w[1:4]]])
    return X
rows = list(csv.DictReader(open(C + '../../data/zn_veri.csv')))
jobs = [(r['ad'], r['ad'] + ('/rel_k223' if r['kaynak'] == 'r3' else ''), None) for r in rows if r['sinif'] == "B+B'" and '@' not in r['ad']]
jobs += [('BB2', 'BB2/rel_aexp', 10.207), ('BB1', 'BB1/rel_aexp', 10.207)]
sc = 10.207 / z.A_PBE
for ad, src, a in jobs:
    f = C + src + '/run.out.gz'
    if not os.path.exists(f): print(ad, 'missing', src); continue
    X = fin(f); cell = z3.hc(ad); a = a or z.A_PBE; s_ = 1.0 if a != z.A_PBE else sc
    at0, cv, sinif, vac, kay, dmin = z3.yapi(ad); ideal, _ = z3.taban(vac, cell); lab = [o[1] for o in ideal]
    L = [[q * a for q in v] for v in z.CELLS[cell]]
    dv = lambda i, p: z.cart([((X[i][2][c] - p[c]) + .5) % 1 - .5 for c in range(3)], L)
    kaf = [i for i, l in enumerate(lab) if l == 'Bi']; ort = [sum(dv(i, ideal[i][2])[c] for i in kaf) / 36 for c in range(3)]
    out = []
    for c, bl in z3.SHIFT.items():
        mis = [v for v in vac if v[0] == c]
        if len(mis) != 1: continue
        u = [q / math.sqrt(3) for q in z.DIRS[int(mis[0][1])]]; bi = lab.index(bl); p2a = ideal[bi][2]
        b = [dv(bi, p2a)[q] - ort[q] for q in range(3)]; s = sum(b[q] * u[q] for q in range(3))
        for i, l in enumerate(lab):
            if re.fullmatch(c + r'[0-3]', l) if False else (len(l) == 2 and l[0] == c and l[1] in '0123'):
                d = [q / math.sqrt(3) for q in z.DIRS[int(l[1])]]; v = [dv(i, p2a)[q] - ort[q] for q in range(3)]
                R = math.sqrt(sum(q * q for q in v)); ang = math.degrees(math.acos(max(-1, min(1, sum(v[q] * d[q] for q in range(3)) / R))))
                bo = math.sqrt(sum((v[q] - b[q]) ** 2 for q in range(3))); cu = sum(d[q] * u[q] for q in range(3))   # -1/3
                # s* : |R d - s* u| = bo  ->  s*^2 - 2 R cu s* + R^2 - bo^2 = 0
                disc = (R * cu) ** 2 - (R * R - bo * bo); sst = R * cu + math.sqrt(disc) if disc >= 0 else float('nan')
                out.append((bl, l, R, ang, bo, sst))
        out.append((bl, 'offset', s, 0, 0, 0))
    print('%-5s %-13s a=%.4f (scale to exp %.4f)' % (ad, src, a, s_))
    for o in out:
        if o[1] == 'offset': print('   %-5s offset s = %.3f A (scaled %.3f)' % (o[0], o[2], o[2] * s_))
        else: print('   %-5s %s R(2a) %.3f A (scaled %.3f) angle from axis %.2f deg  Bi-O %.3f  s* %.3f (scaled %.3f)' % (o[0], o[1], o[2], o[2] * s_, o[3], o[4], o[5], o[5] * s_))
