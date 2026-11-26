#!/usr/bin/env python3
# zn_z0.py : Silenit-Zn Z0/Z1 - (1) Radaev 1991 (Bi,Zn) tablosu geometri kontrolu,
# (2) bcc orgusunun indeks-3 superhucreleri, (3) O60 -> O58 bosluk cifti sayimi (simetri indirgemeli)
import itertools, math
import numpy as np
import spglib

A = 10.207  # Radaev 1991 (Bi,Zn)
# Radaev 1991 Tablo 2 (Bi,Zn); z(Bi): makalede 0.13792 basili, COD 9011269/AMCSD 11461 duzeltmesi 0.01379
BI = (0.17655, 0.31821, 0.01379)
O1 = (0.13539, 0.25132, 0.48631)
O2 = (0.18757,) * 3
O3 = (0.88989,) * 3
XM = -0.020

def rots23():
    """nokta grubu 23 (T): 12 has donme, tamsayi matrisler"""
    c3 = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    twos = [np.diag(d) for d in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
    R = []
    for t in twos:
        for k in range(3):
            R.append(np.linalg.matrix_power(c3, k) @ t)
    assert len({tuple(r.flatten()) for r in R}) == 12
    return R

R23 = rots23()

def orbit(x):
    pts = []
    for r in R23:
        for c in ((0, 0, 0), (.5, .5, .5)):
            p = (r @ np.array(x) + np.array(c)) % 1.0
            if not any(np.allclose((p - q + .5) % 1 - .5, 0, atol=1e-6) for q in pts):
                pts.append(p)
    return pts

def conv_cell():
    """ideal I23 Bi24 M2 O40 (66 atom), kesirli koordinat; etiketler"""
    at = []
    for p in orbit(BI): at.append(('Bi', 'Bi', p))
    for p in orbit((0, 0, 0)): at.append(('M', 'M', p))
    for p in orbit(O1): at.append(('O', 'O1', p))
    for p in orbit(O2): at.append(('O', 'O2', p))
    for p in orbit(O3): at.append(('O', 'O3', p))
    n = {}
    for s, l, p in at: n[l] = n.get(l, 0) + 1
    assert n == {'Bi': 24, 'M': 2, 'O1': 24, 'O2': 8, 'O3': 8}, n
    return at

def mind(p, q):
    d = (np.array(p) - np.array(q) + .5) % 1 - .5
    return A * np.linalg.norm(d)

def part1():
    print('== (1) Radaev 1991 (Bi,Zn) geometri kontrolu, a = %.3f A ==' % A)
    at = conv_cell()
    o3 = [p for s, l, p in at if l == 'O3']
    d = sorted(mind((0, 0, 0), p) for p in o3)[:4]
    print('Zn-O(3): %s   (makale 1.947(2))' % ' '.join('%.4f' % x for x in d))
    for xm in (0.020, 0.0206):
        bm = np.array([-xm] * 3)
        dd = sorted((mind(bm, p), i) for i, p in enumerate(o3))[:4]
        ds = [x for x, i in dd]
        # aci: uc uzak O(3) arasinda O-Bi-O
        idx = [i for x, i in dd][1:]
        v = [((o3[i] - bm + .5) % 1 - .5) for i in idx]
        ang = math.degrees(math.acos(np.dot(v[0], v[1]) / np.linalg.norm(v[0]) / np.linalg.norm(v[1])))
        print('x(Bi_M) = -%.4f: kayma %.4f A | Bi_M-O(3): %s | O-Bi-O %.1f   (makale: kayma 0.364, 3 x 2.091(6), 98.9)'
              % (xm, xm * math.sqrt(3) * A, ' '.join('%.4f' % x for x in ds), ang))
    oall = [(l, p) for s, l, p in at if s == 'O']
    for z in (0.01379, 0.13792):
        b = (BI[0], BI[1], z)
        dd = sorted((mind(b, p), l) for l, p in oall)[:7]
        print('Bi(24f) z = %.5f: %s' % (z, ' '.join('%.4f(%s)' % x for x in dd)))
    print('   makale Tablo 3 (Bi,Zn): 2.0657 2.2219 2.2509 2.5634 2.6233')
    # Fe ile kiyas icin iskelet: q(O3) ve bosluk sayisi
    print('q(O3) = 0.83 -> 4q = %.2f O(3)/tetrahedron; Bi38ZnO58 modeli: 10/12 = %.4f' % (4 * .83, 10 / 12))

def hnf3():
    H = []
    # satirlar = uretec vektorler -> alt ucgen HNF: 0<=b<a, 0<=d<a, 0<=e<c
    for a, c, f in ((1, 1, 3), (1, 3, 1), (3, 1, 1)):
        for b in range(a):
            for d in range(a):
                for e in range(c):
                    H.append(np.array([[a, 0, 0], [b, c, 0], [d, e, f]]))
    assert len(H) == 13 and len({canon(h @ PRIM) for h in H}) == 13
    return H

PRIM = np.array([[-.5, .5, .5], [.5, -.5, .5], [.5, .5, -.5]])  # satirlar: bcc ilkel vektorler (a biriminde)

def canon(L):
    """superorgu kimligi: L satirlarinin urettigi orgu -> HNF benzeri kanonik (ilkel bazda tamsayi)"""
    M = np.rint(L @ np.linalg.inv(PRIM)).astype(int)
    # satir HNF
    M = M.copy(); n = 3
    for c in range(n):
        while True:
            nz = [r for r in range(c, n) if M[r, c] != 0]
            if len(nz) <= 1: break
            p = min(nz, key=lambda r: abs(M[r, c]))
            for r in nz:
                if r != p: M[r] -= (M[r, c] // M[p, c]) * M[p]
        nz = [r for r in range(c, n) if M[r, c] != 0]
        if nz:
            M[[c, nz[0]]] = M[[nz[0], c]]
            if M[c, c] < 0: M[c] = -M[c]
            for r in range(c):
                M[r] -= (M[r, c] // M[c, c]) * M[c]
    return tuple(M.flatten())

def reduce_lat(L):
    L = L.copy().astype(float)
    ch = True
    while ch:
        ch = False
        for i in range(3):
            for j in range(3):
                if i == j: continue
                k = round(np.dot(L[i], L[j]) / np.dot(L[j], L[j]))
                if k:
                    L[i] -= k * L[j]; ch = True
    return L[np.argsort([np.linalg.norm(v) for v in L])]

def part2():
    print('\n== (2) bcc orgusunun indeks-3 alt orguleri (3 ilkel hucre = 3 M sitesi) ==')
    seen = {}
    for H in hnf3():
        L = H @ PRIM
        key = canon(L)
        if key in seen: continue
        cls = {canon(L @ r.T) for r in R23}
        for k in cls: seen[k] = L
        Lr = reduce_lat(L)
        ln = [A * np.linalg.norm(v) for v in Lr]
        ang = [math.degrees(math.acos(np.dot(Lr[i], Lr[j]) / np.linalg.norm(Lr[i]) / np.linalg.norm(Lr[j])))
               for i, j in ((1, 2), (0, 2), (0, 1))]
        # M alt orgusu: her kabukta kac komsu ayni sinifta (kendi goruntusu)
        Linv = np.linalg.inv(L)
        def same(v):
            f = v @ Linv
            return np.allclose(f, np.rint(f), atol=1e-8)
        sh = {}
        for n in itertools.product(range(-3, 4), repeat=3):
            v = np.array(n) @ PRIM
            d = round(A * np.linalg.norm(v), 3)
            if 0 < d < 14.6:
                s = sh.setdefault(d, [0, 0]); s[0] += 1; s[1] += same(v)
        desc = ' '.join('%.2f A: %d/%d' % (d, s[1], s[0]) for d, s in sorted(sh.items()))
        print('sinif (cokluk %d): indirgenmis |a| %.2f %.2f %.2f A, acilar %.1f %.1f %.1f | ayni-tur M goruntusu/komsu: %s'
              % (len(cls), *ln, *ang, desc))
        print('   ornek vektorler (a biriminde):', ' ; '.join('(%g %g %g)' % tuple(v) for v in Lr))
    print('toplam alt orgu:', len(seen))

def supercell(L):
    """L satirlari (a biriminde) superhucre; ideal O60 yapisi (99 atom): tur, etiket, kesirli (superhucre), kartezyen"""
    at = conv_cell()
    Linv = np.linalg.inv(L)
    out = []
    for n in itertools.product(range(-3, 4), repeat=3):
        for s, l, p in at:
            c = p + np.array(n)
            f = c @ Linv
            f = np.where(np.abs(f - np.rint(f)) < 1e-7, np.rint(f), f)
            if np.all(f >= -1e-9) and np.all(f < 1 - 1e-9):
                if not any(np.allclose((f - g + .5) % 1 - .5, 0, atol=1e-6) for _, _, g, _ in out):
                    out.append((s, l, f % 1.0, c))
    assert len(out) == 99, len(out)
    return out

def analyse(name, L, zn_index=0):
    print('\n-- hucre %s --' % name)
    sc = supercell(L)
    Lc = L * A
    Ms = [i for i, x in enumerate(sc) if x[1] == 'M']
    assert len(Ms) == 3
    zn = Ms[zn_index]
    bis = [i for i in Ms if i != zn]
    def dmin(i, j):
        d = (sc[i][2] - sc[j][2] + .5) % 1 - .5
        best = 1e9; bv = None
        for n in itertools.product((-1, 0, 1), repeat=3):
            v = (d + np.array(n)) @ Lc
            if np.linalg.norm(v) < best: best = np.linalg.norm(v); bv = v
        return best, bv
    # O3 -> hangi M
    own = {}
    for i, x in enumerate(sc):
        if x[1] == 'O3':
            dd = sorted((dmin(i, m)[0], m) for m in Ms)
            assert dd[0][0] < 2.0 and dd[1][0] > 3.0
            own[i] = dd[0][1]
    def tag(i):
        l = sc[i][1]
        if l != 'O3': return 'C'            # kafes O(1)/O(2)
        return 'A' if own[i] == zn else 'B'  # A: Zn tetrahedronu, B: Bi tetrahedronu
    # spglib: turler Bi=83 (24f), Zn=30, Bi_tet=83, O=8
    num = []
    for i, x in enumerate(sc):
        num.append(8 if x[0] == 'O' else (30 if i == zn else 83))
    cell = (Lc, np.array([x[2] for x in sc]), num)
    ds = spglib.get_symmetry_dataset(cell, symprec=1e-4)
    print('O60 (Bi38ZnO60, 99 atom): uzay grubu %s (#%d), %d islem; indirgenmis hucre |a| %s A'
          % (ds.international, ds.number, len(ds.rotations),
             ' '.join('%.2f' % np.linalg.norm(v) for v in reduce_lat(L) * A)))
    pos = np.array([x[2] for x in sc])
    perms = []
    for R, t in zip(ds.rotations, ds.translations):
        q = (pos @ R.T + t) % 1.0
        pm = []
        for a in q:
            d = (pos - a + .5) % 1 - .5
            j = int(np.argmin(np.abs(d).sum(axis=1)))
            assert np.abs(d[j]).max() < 1e-3 and num[j] == num[len(pm)]
            pm.append(j)
        perms.append(pm)
    Os = [i for i, x in enumerate(sc) if x[0] == 'O']
    assert len(Os) == 60
    # tek bosluk yorungeleri
    seen = set(); single = {}
    for i in Os:
        if i in seen: continue
        orb = {pm[i] for pm in perms}; seen |= orb
        k = tag(i) + ('' if sc[i][1] == 'O3' else '(' + sc[i][1] + ')')
        single.setdefault(k, []).append(len(orb))
    print('tek bosluk (O59) yorungeleri: ' + ' | '.join('%s: %d (cokluk %s)' % (k, len(v), '+'.join(map(str, v))) for k, v in sorted(single.items())))
    print('   Bi_tet esdegerligi: Bi-I ve Bi-II %s' % ('SIMETRIYLE ESDEGER' if any(pm[bis[0]] == bis[1] for pm in perms) else 'esdeger DEGIL'))
    # cift bosluk yorungeleri
    seenp = set(); cat = {}; bb = []
    for i, j in itertools.combinations(Os, 2):
        key = (min(i, j), max(i, j))
        if key in seenp: continue
        orb = {tuple(sorted((pm[i], pm[j]))) for pm in perms}; seenp |= orb
        ti, tj = sorted((tag(i), tag(j)))
        if ti == tj == 'B':
            c = 'B+B (ayni Bi_tet)' if own[i] == own[j] else 'B+B\' (iki ayri Bi_tet = Radaev modeli)'
        elif ti == tj == 'A': c = 'A+A (ikisi Zn tetrahedronunda)'
        elif (ti, tj) == ('A', 'B'): c = 'A+B'
        elif (ti, tj) == ('B', 'C'): c = 'B+C (kafes)'
        elif (ti, tj) == ('A', 'C'): c = 'A+C'
        else: c = 'C+C'
        cat.setdefault(c, []).append(len(orb))
        if c.startswith("B+B'"):
            d, v = dmin(i, j)
            ui = dmin(i, own[i])[1]; uj = dmin(j, own[j])[1]   # Bi_tet -> bosluk yonu (yalin cift yonu)
            cosu = np.dot(ui, uj) / np.linalg.norm(ui) / np.linalg.norm(uj)
            dbb, vbb = dmin(own[j], own[i])                     # Bi_tet(i) -> Bi_tet(j)
            ci = np.dot(ui, vbb) / np.linalg.norm(ui) / dbb
            cj = np.dot(uj, -vbb) / np.linalg.norm(uj) / dbb
            bb.append((d, len(orb), math.degrees(math.acos(max(-1, min(1, cosu)))),
                       math.degrees(math.acos(max(-1, min(1, ci)))), math.degrees(math.acos(max(-1, min(1, cj))))))
    tot = 0
    for c, v in sorted(cat.items()):
        print('  %-42s : %4d esdegersiz konfig. (toplam %4d cift)' % (c, len(v), sum(v))); tot += sum(v)
    assert tot == 60 * 59 // 2, tot
    print('  toplam cift %d = C(60,2) OK; esdegersiz toplam %d' % (tot, sum(len(v) for v in cat.values())))
    print("  B+B' ayrintisi (d_VV = bosluk-bosluk uzakligi; aci_uu = iki yalin cift yonu arasi; aci_1, aci_2 = her yalin ciftin Bi_tet-Bi_tet ekseniyle acisi):")
    for d, m, a, c1, c2 in sorted(bb):
        print('    d_VV %6.3f A  cokluk %2d  aci_uu %6.1f  aci_1 %6.1f  aci_2 %6.1f' % (d, m, a, c1, c2))
    return ds.international

def part3():
    print('\n== (3) O60 -> O58 bosluk cifti sayimi ==')
    hexL = np.array([[1, -1, 0], [0, 1, -1], [.5, .5, .5]])
    bctL = np.array([[1, 0, 0], [0, 1, 0], [.5, .5, 1.5]])
    analyse('H (heksagonal, c || [111]; a_h = sqrt2 a, c = sqrt3 a/2)', hexL)
    analyse('T (bct ilkel: a, a, (1/2,1/2,3/2)a)', bctL)

if __name__ == '__main__':
    part1(); part2(); part3()
