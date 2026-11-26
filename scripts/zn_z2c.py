#!/usr/bin/env python3
# zn_z2c.py: Z2c k-agi + ZnO kesme okuyucu (zn_z1.oku1 kullanir). Dizin: SilenitZn
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z1 as z
RY = 13.605693; K = ['k222', 'k223', 'k224', 'k333', 'k334']
R = {(y, k): z.oku1('%s_e080%s' % (y, k)) for y in ('X1', 'X2') for k in K}
def dE(k):
    a, b = R[('X1', k)], R[('X2', k)]
    return (b['E'] - a['E']) * RY if z.ok(a) and z.ok(b) else float('nan')
tw = 0.
for k in K:
    for y in ('X1', 'X2'):
        r = R[(y, k)]
        if r is None: print('%s_e080%s YOK' % (y, k)); continue
        tw += r['w'] if k in ('k224', 'k333', 'k334') else 0
        print('%s_e080%s JD %d nk %2.0f nsym %.0f E %.8f P %6.2f F %.5f wall %5.1f dk%s' % (y, k, r['jd'], r['nk'], r['nsym'], r['E'],
              r['P'], r['F'], r['w'] / 60, '' if z.ok(r) else '  <-- KULLANMA (K1)'))
    print('   dE(X2-X1) %s = %+.4f eV' % (k, dE(k)))
for k1, k2 in (('k223', 'k224'), ('k223', 'k333'), ('k333', 'k334'), ('k224', 'k334')):
    a, b = R[('X1', k1)], R[('X1', k2)]
    de = (a['E'] - b['E']) * RY * 1e3 / 97 if z.ok(a) and z.ok(b) else float('nan')
    dd = (dE(k1) - dE(k2)) * 1e3
    print('O3 %s -> %s: dE/atom(X1) %+.3f meV %s | d[dE(X2-X1)] %+.1f meV %s' % (k1, k2, de, z.kar(de, .5), dd, z.kar(dd, 5)))
Z = {e: z.oku1('ZnO_e%03d' % e) for e in (100, 120, 140, 160)}
if all(z.ok(Z[e]) for e in Z):
    print('O4 ZnO (ref e160): ' + ' | '.join('e%d %+.3f meV/atom %s' % (e, (Z[e]['E'] - Z[160]['E']) * RY * 250, z.kar((Z[e]['E'] - Z[160]['E']) * RY * 250, 1)) for e in (100, 120, 140)))
else: print('O4 ZnO: e100/120/140/160 eksik ya da JD yok')
print('Z2c yeni kosumlar toplam wall %.2f sa x 56 = %.1f c-saat' % (tw / 3600, tw / 3600 * 56))
