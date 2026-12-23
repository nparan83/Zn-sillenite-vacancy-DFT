#!/usr/bin/env python3
# zn_derived.py : quantities of the manuscript that are derived from the logs in data/ (energies on the BB2 scale, pressure-corrected values, secant B0, sums). Usage: python3 scripts/zn_derived.py
import os, re, math
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data') + '/'; rd = lambda f: open(D + f).read()
RY, B2 = 13605.693, -7417.74032500; z3, z6, z7b, pr, p2 = map(rd, ('zn_z3_oku.log', 'zn_z6_oku.log', 'zn_z7b3_oku.log', 'zn_pres.log', 'zn_pres2.log'))
V0 = 1.5 * 10.3859 ** 3 * 1e-30; dEh = lambda P: -(P * 1e8) ** 2 * V0 / (2 * 48e9) / 1.602176634e-19 * 1e3          # P = 90 Ry-equivalent pressure, kbar -> meV
P = {m[0]: float(m[1]) for m in re.findall(r'^(\w+)\s+[HT]\s+[+-][\d.]+\s+([+-][\d.]+)', pr, re.M)}; P.update({m[0]: float(m[1]) for m in re.findall(r'^(\w+)\s+(?:rel|sp)_k223\s+[+-][\d.]+\s+([+-][\d.]+)', p2, re.M)})
P.update({a: float(p) + 3.08 for a, p in re.findall(r'(BM1|AM1) (-?[\d.]+)', re.search(r'^P \(80 Ry.*$', z7b, re.M)[0])})
E = {m[0]: (m[1], float(m[2])) for m in re.findall(r"^(\w+)\s+(B\+B'|A\+B|B\+B|A\+A|B\+C)\s+\S+\s+(?:sp|r3)\s+(-?[\d.]+) meV", z6, re.M)}
E.update({m[0]: (m[1], (float(m[2]) - B2) * RY) for m in re.findall(r"^([BA]T\d)\s+(B\+B'|A\+B)\s+\S+\s+1\s+1\s+\d+\s+\d+\s+-[\d.]+\s+\S+\s+\S+\s+\S+ \|\s+(-[\d.]+)", z3, re.M)})
E.update({a: (c, (float(re.search(r'^%s .*? E (-[\d.]+)' % a, z7b, re.M)[1]) - B2) * RY) for a, c in (('BM1', "B+B'"), ('AM1', 'A+B'))}); assert len(E) == 35 and set(E) <= set(P)
print('1. All O58 configurations relative to BB2 (meV per cell): E, and E + harmonic pressure estimate (B0 = 48 GPa)')
C = {a: e + dEh(P[a]) - dEh(P['BB2']) for a, (c, e) in E.items()}
for a, (c, e) in sorted(E.items(), key=lambda x: x[1][1]): print('   %-5s %-5s %8.1f  P %+5.2f kbar  corrected %8.1f' % (a, c, e, P[a], C[a]))
for n, S in (('uncorrected', {a: e for a, (c, e) in E.items()}), ('corrected', C)):
    b, k = (max((S[a], a) for a in E if E[a][0] == "B+B'"), min((S[a], a) for a in E if E[a][0] == 'A+B')); print("   %s: highest B+B' %s %.1f, lowest A+B %s %.1f, separation %.1f meV" % (n, b[1], b[0], k[1], k[0], k[0] - b[0]))
print('2. Same-cell gaps corrected for pressure: AT1-BT5 %.1f, AT2-BT5 %.1f, AM1-BM1 %.1f, AB10-BB2 %.1f meV' % (C['AT1'] - C['BT5'], C['AT2'] - C['BT5'], C['AM1'] - C['BM1'], C['AB10']))
sh = lambda c, H: sorted(dEh(P[a]) - dEh(P['BT5' if a[1] == 'T' else 'BM1' if a[1] == 'M' else 'BB2']) for a in E if E[a][0] == c and (a[1] in H))
for c in ('A+B', 'B+B', 'A+A', "B+B'"): s = sh(c, 'BSAT'); print('   harmonic shift of %-4s (H and T cells, relative to the lowest configuration of the cell): %.1f to %.1f meV' % (c, s[0], s[-1]))
x = math.log((10.3859 / 10.2070) ** 3); q = {m[0]: float(m[1]) for m in re.findall(r'^aexp (BB[12]) .*? P ([\d.]+) kbar', z3, re.M)}
p80 = {m[0]: float(m[1]) for m in re.findall(r'^(BB[12])\s+H\s+([+-][\d.]+)', pr, re.M)}
for a in ('BB2', 'BB1'): print('3. Secant bulk modulus %s: P(10.2070 A) %.2f, P(10.3859 A) %.2f kbar (80 Ry) -> B0 = dP / ln(V_ref/V_exp) = %.1f GPa' % (a, q[a], p80[a], (q[a] - p80[a]) / 10 / x))
print('4. V1P0 ILDOS: O(3) of Bi-II 65.0 %% + Bi-II 20.6 %% = %.1f %%; Bi share of the unit %.0f %%' % (65.0 + 20.6, 100 * 20.6 / 85.6))
