#!/usr/bin/env python3
# zn_bader.py : Bader partition of the vacancy electrons (calculations/04_elek/AD/ACF.dat; bader 1.05, PAW plot_num 0 with plot_num 21 reference).
# Atoms are matched to S60 by their ideal-lattice identity (z1.kur order, O1/O2 indexed; C0 = O2_02), so every remaining atom has a partner.
# For each structure X: dN(atom) = N_X - N_S60; the electrons gained by the remaining atoms are
#   G = (Nel_X - Nel_S60) + sum over removed O of N_S60(O); G is split over Bi_tet, Zn, framework Bi and O.
import os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z1 as z, zn_z3 as z3
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'calculations', '04_elek')
ZV = {'Bi': 15.0, 'Zn': 12.0, 'O': 6.0}            # z_valence of the pslibrary 1.0.0 PAW sets (Bi.pbe-dn, Zn.pbe-dnl, O.pbe-n)
def names(vac):
    vac = ['O2_02' if v == 'C0' else v for v in vac]; at, n = z.kur('H'), {}
    for o in at:
        if o[1] in ('O1', 'O2'): k = n.get(o[1], 0); n[o[1]] = k + 1; o.append('%s_%02d' % (o[1], k))
        else: o.append(o[1])
    if n != {'O1': 36, 'O2': 12}: sys.exit('O1/O2 count')
    keep = [o for o in at if o[3] not in vac]
    if len(keep) != 99 - len(vac): sys.exit('vacancy label missing')
    rank = lambda o: (['Bi', 'BiI', 'BiII', 'Zn', 'O1', 'O2'].index(o[1]) if o[1] in ('Bi', 'BiI', 'BiII', 'Zn', 'O1', 'O2') else 6, o[1], o[2])
    keep = sorted(keep, key=rank)
    return [o[0] for o in keep], [o[1] for o in keep], [o[3] if o[1] != 'Bi' else 'Bi_%s' % '_'.join('%.6f' % q for q in o[2]) for o in keep], vac
def acf(a):
    L = [l.split() for l in open('%s/%s/ACF.dat' % (D, a)) if re.match(r'\s*\d+\s', l)]
    ne = float(re.search(r'NUMBER OF ELECTRONS:\s*([\d.]+)', open('%s/%s/ACF.dat' % (D, a)).read()).group(1))
    return [float(w[4]) for w in L], ne
VAC = {'S60': [], 'V1P0': ['P0'], 'BB2': ['P0', 'Q1'], 'AB1': ['Z0', 'P0'], 'BS1': ['P0', 'P1'], 'BC1': ['P0', 'C0']}
S = {}
for a, v in VAC.items():
    el, lab, nm, vv = names(v); N, ne = acf(a)
    if len(N) != len(el): sys.exit('%s: ACF %d atoms, structure %d' % (a, len(N), len(el)))
    chk = [x[1] for x in z3.yapi(a)[0]] if a in z3.CONF else lab
    if chk != lab: sys.exit('%s: label order differs from zn_z3.yapi' % a)
    S[a] = dict(zip(nm, zip(el, lab, N))); S[a]['_ne'] = ne; S[a]['_vac'] = vv
s0 = S['S60']
print('%-4s %8s | %-26s | %7s %7s %7s %7s | %s' % ('', 'G (e)', 'Bi-I / Bi-II  dN (Q)', 'Bi_tet', 'O', 'frameBi', 'Zn', 'removed-O N_S60'))
for a in VAC:
    if a == 'S60': continue
    x = S[a]; rem = sum(s0[v][2] for v in x['_vac']); G = (x['_ne'] - s0['_ne']) + rem
    g = {'Bi_tet': 0., 'O': 0., 'frameBi': 0., 'Zn': 0.}
    for k, w in x.items():
        if k.startswith('_'): continue
        e, l, n = w; d = n - s0[k][2]
        g['Bi_tet' if l in ('BiI', 'BiII') else 'Zn' if l == 'Zn' else 'frameBi' if e == 'Bi' else 'O'] += d
    if abs(sum(g.values()) - G) > 1e-3: sys.exit('%s balance %.4f vs %.4f' % (a, sum(g.values()), G))
    bt = ' '.join('%+.3f (%+.3f)' % (x[b][2] - s0[b][2], ZV['Bi'] - x[b][2]) for b in ('BiI', 'BiII'))
    print('%-4s %8.3f | %s | %s | %s' % (a, G, bt, ' '.join('%7.3f' % g[k] for k in ('Bi_tet', 'O', 'frameBi', 'Zn')),
          ' '.join('%s %.3f' % (v, s0[v][2]) for v in x['_vac'])))
    print('%-4s %8s   shares of G: Bi_tet %.0f %%, O %.0f %%, framework Bi %.0f %%, Zn %+.0f %%' % ('', '', *(100 * g[k] / G for k in ('Bi_tet', 'O', 'frameBi', 'Zn'))))
print('S60 Bader charges: Bi-I %+.3f Bi-II %+.3f Zn %+.3f | electrons %.4f' % (ZV['Bi'] - s0['BiI'][2], ZV['Bi'] - s0['BiII'][2], ZV['Zn'] - s0['Zn'][2], s0['_ne']))
