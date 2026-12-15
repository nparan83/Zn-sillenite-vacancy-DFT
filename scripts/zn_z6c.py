#!/usr/bin/env python3
# zn_z6c.py : O(2) yakalama varyantlari (V1P3b: eksen-disi P boslugunda Bi-II eksenel O2_02'yi 2.30 A'ya ceker, V1P1'den 85 meV dusuk).
#  V1Q1b: V1Q1 son geometrisi + O2_00 (Bi-I eksenel, P0'a trans) Bi-I'e 2.30 A | BB2b: BB2 + O2_02 -> Bi-II 2.30 A | BB2c: BB2 + O2_00 -> Bi-I 2.30 A
#  BB4b: V1P3b - Q3 (= P1+Q1 yorungesi), BB6b: V1P3b - Q2 (= P1+Q3); spglib ile dogrulandi. Tam protokol k112 -> sp k223 -> (Fmax > 1e-3) rel_k223
import sys, os, re, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z6 as z6
z3, z, z5 = z6.z3, z6.z, z6.z5; BB = "B+B'"
z3.CONF['V1P3b'] = ('O59', ['O1_24'])
NEW = {'V1Q1b': ('O59', ['Q1'], 'V1Q1', None, ('O2_00', 'BiI')), 'BB2b': (BB, ['P0', 'Q1'], 'BB2', None, ('O2_02', 'BiII')),
       'BB2c': (BB, ['P0', 'Q1'], 'BB2', None, ('O2_00', 'BiI')), 'BB4b': (BB, ['O1_24', 'Q3'], 'V1P3b', 'Q3', None), 'BB6b': (BB, ['O1_24', 'Q2'], 'V1P3b', 'Q2', None)}
for a, v in NEW.items(): z3.CONF[a] = v[:2]
L = [[q * z.A_PBE for q in r] for r in z.CELLS['H']]
def adlar(vac):                                          # zn_z3.yapi sirasinda atom adlari (O1/O2 indeksli)
    at, n = z.kur('H'), {}
    for o in at:
        if o[1] in ('O1', 'O2'): k = n.get(o[1], 0); n[o[1]] = k + 1; o.append('%s_%02d' % (o[1], k))
        else: o.append(o[1])
    rank = lambda o: (['Bi', 'BiI', 'BiII', 'Zn', 'O1', 'O2'].index(o[1]) if o[1] in ('Bi', 'BiI', 'BiII', 'Zn', 'O1', 'O2') else 6, o[1], o[2])
    return [o[3] for o in sorted([o for o in at if o[3] not in vac], key=rank)], {o[3]: o[2] for o in at}
def frac(c): import numpy as np; return list(np.linalg.solve(np.array(L).T, np.array(c)))
def uret():
    for a, (s, vac, src, cik, yak) in NEW.items():
        X0 = z6.ebest(src)[3]; n0, _ = adlar(z3.CONF[src][1]); n1, ideal = adlar(vac)
        if X0 is None or len(X0) != len(n0): z6.dur('%s: kaynak %s yok/uyumsuz' % (a, src))
        X = [[x[0], None, list(x[2])] for x, nm in zip(X0, n0) if nm != cik]
        if [x[0] for x in X] != [o[0] for o in z3.yapi(a)[0]]: z6.dur(a + ' atom sirasi')
        if cik:                                          # yeni bosluk komsusu Bi'ye standart baslangic kaymasi (zn_z3.yapi ile ayni)
            b = 'BiII' if cik[0] == 'Q' else 'BiI'; i = n1.index(b); X[i][2] = [p + (q - r) for p, q, r in zip(X[i][2], z3.yapi(a)[0][i][2], ideal[b])]
        if yak:
            io, ib = n1.index(yak[0]), n1.index(yak[1]); v = z.cart([((X[io][2][c] - X[ib][2][c]) + .5) % 1 - .5 for c in range(3)], L)
            d = math.sqrt(sum(q * q for q in v)); X[io][2] = [(p + f) % 1 for p, f in zip(X[ib][2], frac([q * 2.30 / d for q in v]))]
        t, ne, n = z.girdi(open(z.TPL).read(), a, X, z3.yapi(a)[1], 'relax', 80, 'k112')
        if ne != z3.NEL.get(s, 938): z6.dur('%s elektron %d' % (a, ne))
        z3.girdi_yaz('%s/%s' % (z3.SD, a), re.sub(r'(?i)(&control)', r'\1\n  max_seconds = %d' % z3.ESEC, t, count=1)); print('yazildi: 03_site/%s/run.in (kaynak %s)' % (a, src))
def oku():
    for ref, grp in (('V1P0', ['V1P0', 'V1Q1', 'V1Q1b', 'V1P1', 'V1P3b']), ('BB2', ['BB2', 'BB2b', 'BB2c', 'BB4', 'BB4b', 'BB6', 'BB6b'])):
        e0 = z6.ebest(ref)[0]
        for a in grp:
            e, st, fm, X = z6.ebest(a); lab = [o[1] for o in z3.yapi(a)[0]]
            g = ' | '.join('%s %s' % (b, ' '.join('%.2f' % q for q in z5.mesafe(X, lab.index(b), lab)[:5])) for b in ('BiI', 'BiII')) if X else ''
            print('%-6s %-3s %s | %s' % (a, st, '%+7.1f meV' % ((e - e0) * z3.RY * 1e3) if e is not None and st != 'k3' else '    nan', g))
if __name__ == '__main__':
    m = sys.argv[1:]
    if m == ['uret']: uret()
    elif len(m) == 2 and m[0] == 'sp' and m[1] in NEW: z3.sp(m[1], 'k223')
    elif len(m) == 2 and m[0] == 'k3' and m[1] in NEW: (z6.ebest(m[1])[1] == 'k3' or z6.dur('%s k3 gerekmiyor' % m[1])) and z3.k3(m[1])
    elif m == ['oku']: oku()
    else: z6.dur('kullanim: zn_z6c.py uret | sp AD | k3 AD | oku')
