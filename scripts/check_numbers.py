#!/usr/bin/env python3
"""Recompute the energy and geometry numbers of the manuscript from data/zn_veri.csv.
Usage: python3 scripts/check_numbers.py [path/to/zn_veri.csv]"""
import sys, math, csv
RY, KB = 13.605693, 8.617333e-5                       # eV/Ry, eV/K
f = sys.argv[1] if len(sys.argv) > 1 else 'data/zn_veri.csv'
V = {r['ad']: r for r in csv.DictReader(open(f))}
E = lambda a: float(V[a]['E_Ry'])
def table(cell, names):
    e0 = min(E(a) for a in names)
    for a in sorted(names, key=E): print('  %-5s %-5s %-6s dE = %.4f eV' % (a, V[a]['sinif'], V[a]['bosluk'], (E(a) - e0) * RY))
H = [a for a in V if V[a]['hucre'] == 'H' and V[a]['sinif'] not in ('O60', 'O59') and '@' not in a]
T = [a for a in V if V[a]['hucre'] == 'T' and V[a]['sinif'] != 'O60']
print('Table 3 (H cell, 2x2x3):'); table('H', H)
print('Table 4 (T cell, 3x3x2):'); table('T', T)
bbH = [a for a in H if V[a]['sinif'] == "B+B'"]; bbT = [a for a in T if V[a]['sinif'] == "B+B'"]
gH = (min(E(a) for a in H if V[a]['sinif'] != "B+B'") - min(E(a) for a in bbH)) * RY
gT = (min(E(a) for a in T if V[a]['sinif'] != "B+B'") - min(E(a) for a in bbT)) * RY
print('non-B+B\' minus B+B\' minimum: H %.4f, T %.4f, T - H %+.4f eV' % (gH, gT, gT - gH))
print('E_int = E(BB2) + E(S60) - E(V1P0) - E(V1Q1) = %+.1f meV' % ((E('BB2') + E('S60') - E('V1P0') - E('V1Q1')) * RY * 1000))
print('E(V1P0) - E(V1Q1) = %+.1f meV' % ((E('V1P0') - E('V1Q1')) * RY * 1000))
print('a_exp: E(BB1@aexp) - E(BB2@aexp) = %+.1f meV' % ((E('BB1@aexp') - E('BB2@aexp')) * RY * 1000))
fl = lambda a, k: float(V[a][k])
rng = lambda L, k, s=1.0: '%.3f-%.3f' % (min(fl(a, k) / s for a in L), max(fl(a, k) / s for a in L))
print('Bi_tet offset (scaled): H B+B\' %s, T B+B\' %s; a_exp BB2 %.3f, BB1 %.3f (unscaled)' % (rng(bbH, 'kayma_ort'), rng(bbT, 'kayma_ort'), fl('BB2@aexp', 'kayma_ort'), fl('BB1@aexp', 'kayma_ort')))
print('O(3)-2a (scaled), H B+B\': %s; BB2 %.3f' % (rng(bbH, 'O3_2a'), fl('BB2', 'O3_2a')))
s = 0.9828                                            # csv umbrella columns are scaled; divide to return to a_PBE
um = [(fl(a, b + '_BiO3') / s, fl(a, b + '_aci'), fl(a, b + '_h') / s) for a in bbH for b in ('BiI', 'BiII')]
print('umbrella, six H B+B\' (a_PBE): mean Bi-O %.3f-%.3f A, O-Bi-O %.1f-%.1f deg, h %.3f-%.3f A' % (
      min(u[0] for u in um), max(u[0] for u in um), min(u[1] for u in um), max(u[1] for u in um), min(u[2] for u in um), max(u[2] for u in um)))
AB = [a for a in V if V[a]['sinif'] == 'A+B']; AA = [a for a in V if V[a]['sinif'] == 'A+A']
print('Zn displacement: A+B (%d) %s A; A+A %s A' % (len(AB), rng(AB, 'Zn_d'), rng(AA, 'Zn_d')))
mult = {a: (1 if a == 'BB1' else 3) for a in bbH}     # multiplicities of the H-cell B+B' configurations (Table 2)
e0 = min(E(a) for a in bbH)
for TK in (300, 923, 1100):
    w = {a: mult[a] * math.exp(-(E(a) - e0) * RY / (KB * TK)) for a in bbH}
    print('Boltzmann-averaged offset at %4d K: %.4f A' % (TK, sum(w[a] * fl(a, 'kayma_ort') for a in bbH) / sum(w.values())))
