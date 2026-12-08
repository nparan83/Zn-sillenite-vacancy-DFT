#!/usr/bin/env python3
# zn_geo_tet.py : five nearest O distances of Bi-I, Bi-II and Zn in the final structure of every configuration
# (run that gives the tabulated energy, data/zn_veri.csv 'kaynak'; the geometry of an sp run is that of the relaxation it follows).
import sys, os, re, gzip, csv, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z3 as z3, zn_z1 as z
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); C = R + '/calculations/03_site/'
def last(f):
    t = gzip.open(f, 'rt', errors='ignore').read(); k = t.rfind('ATOMIC_POSITIONS'); X = []
    for l in t[k:].splitlines()[1:]:
        w = l.split()
        if len(w) < 4 or w[0] not in ('Bi', 'Zn', 'O'): break
        X.append([float(q) for q in w[1:4]])
    return np.array(X), 'bfgs converged' in t
for r in csv.DictReader(open(R + '/data/zn_veri.csv')):
    a = r['ad']
    if '@' in a: continue
    f = C + a + ('/rel_k223' if r['kaynak'] == 'r3' else '') + '/run.out.gz'
    X, ok = last(f); lab = [o[1] for o in z3.yapi(a)[0]]; L = np.array(z.CELLS[r['hucre']]) * float(r['a_A'])
    s = []
    for c in ('BiI', 'BiII', 'Zn'):
        i = lab.index(c); d = sorted(np.linalg.norm(((X[j] - X[i]) - np.round(X[j] - X[i])) @ L) for j, l in enumerate(lab) if l not in ('Bi', 'BiI', 'BiII', 'Zn'))[:5]
        s.append('%-4s %s' % (c, ' '.join('%.3f' % q for q in d)))
    X0 = np.array([o[2] for o in z3.yapi(a)[0]]); dO = [(np.linalg.norm(((X[j] - X0[j]) - np.round(X[j] - X0[j])) @ L), lab[j]) for j, l in enumerate(lab) if l not in ('Bi', 'BiI', 'BiII', 'Zn')]
    m = max(dO)   # largest O displacement from the starting (ideal) position
    print('%-5s %s %-5s %-6s conv %d | %s | max O shift %.3f (%s)' % (a, r['hucre'], r['sinif'], r['bosluk'] or '-', ok, ' | '.join(s), m[0], m[1]))
