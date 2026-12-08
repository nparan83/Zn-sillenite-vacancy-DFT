#!/usr/bin/env python3
# zn_pres.py : residual pressure of every configuration in the run that gives its tabulated energy (data/zn_veri.csv 'kaynak'),
# and the harmonic estimate of the energy released by relaxing the cell volume, dE = -P^2 V / (2 B0).
# P is shifted by the 80 -> 90 Ry cutoff offset measured on BB2 and BB1 (sp_k223 vs sp_k223_e090). Usage: python3 scripts/zn_pres.py [B0_GPa]
import sys, os, re, gzip, csv
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); C = R + '/calculations/03_site/'
RY = 13.605693; B0 = float(sys.argv[1]) if len(sys.argv) > 1 else 48.0
def rd(f):
    for g in (f, f + '.gz'):
        if os.path.exists(g): return (gzip.open(g, 'rt', errors='ignore') if g.endswith('.gz') else open(g, errors='ignore')).read()
def last(p, t): m = re.findall(p, t, re.M); return float(m[-1]) if m else None
off = []
for a, s80 in (('BB2/rel_k223', 'BB2/rel_k223/run.out'), ('BB1', 'BB1/sp_k223/run.out')):   # 80 Ry at the final geometry, then 90 Ry
    p80, p90 = last(r'P=\s*(-?[\d.]+)', rd(C + s80)), last(r'P=\s*(-?[\d.]+)', rd(C + a + '/sp_k223_e090/run.out'))
    off.append(p90 - p80); print('cutoff offset %-13s P80 %+.2f P90 %+.2f -> %+.2f kbar' % (a, p80, p90, p90 - p80))
dP = sum(off) / len(off); print('mean offset %+.2f kbar; B0 = %.0f GPa' % (dP, B0))
rows = list(csv.DictReader(open(R + '/data/zn_veri.csv'))); out = {}
for r in rows:
    if '@' in r['ad']: continue
    a, h = r['ad'], r['hucre']
    f = {'r3': a + '/rel_k223/run.out', 'sp': a + ('/sp_k223/run.out' if h == 'H' else '/sp_k332/run.out')}[r['kaynak']]
    t = rd(C + f)
    if t is None: print('%-5s missing %s' % (a, f)); continue
    E, P = last(r'^!\s+total energy\s+=\s+(-?[\d.]+)', t), last(r'P=\s*(-?[\d.]+)', t)
    if abs(E - float(r['E_Ry'])) > 2e-8: print('%-5s E mismatch %.8f vs %s' % (a, E, r['E_Ry'])); continue
    V = 1.5 * float(r['a_A']) ** 3 * 1e-30; Pc = (P + dP) * 1e8
    out[a] = (h, float(r['E_Ry']), P, P + dP, -Pc ** 2 * V / (2 * B0 * 1e9) / 1.602176634e-19 * 1000)
ref = {'H': 'BB2', 'T': 'BT5'}
print('%-5s %-2s %9s %9s %9s %9s %9s' % ('conf', 'c', 'P80/kbar', 'P90/kbar', 'dEh/meV', 'dE/meV', 'dE+dEh'))
for a, (h, E, P, Pc, dh) in out.items():
    dE = (E - out[ref[h]][1]) * RY * 1000; dhr = dh - out[ref[h]][4]
    print('%-5s %-2s %+9.2f %+9.2f %9.2f %9.1f %9.1f' % (a, h, P, Pc, dhr, dE, dE + dhr))
Eint = (out['BB2'][1] + out['S60'][1] - out['V1P0'][1] - out['V1Q1'][1]) * RY * 1000
cor = out['BB2'][4] + out['S60'][4] - out['V1P0'][4] - out['V1Q1'][4]
print('E_int = %.1f meV ; harmonic correction %+.2f meV -> %.1f meV' % (Eint, cor, Eint + cor))
