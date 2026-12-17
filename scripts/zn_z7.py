#!/usr/bin/env python3
# zn_z7.py : ucuncu indeks-3 katyon duzeni (zn_z0 sinif "cokluk 6"; O60 C2 = mp-685869 ile ayni uzay grubu) - S60M relaks + sp, H/T ile karsilastirma
# Kullanim (dizin /arf/scratch/nparan/SilenitZn): uret | sp | k4 | oku
#   uret: 03_site/S60M/run.in (relax, k221, 80 Ry)  sp: sp_k332  k4: sp_k442 (yalniz |dE(M-H)| < 100 meV ise)  oku: E tablosu
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z1 as z, zn_z3 as z3
z.CELLS['M'] = ((-.5, .5, .5), (.5, -.5, .5), (1.5, 1.5, -.5))   # zn_z0.log: indirgenmis |a| 8.84 8.84 22.25 A (a_exp)
z.REFI['M'] = (.5, .5, .5)                                          # Bi-I temsilcisi; M'de Bi-I ve Bi-II simetriyle esdeger
z.KM.update({'k221': (2, 2, 1), 'k332': (3, 3, 2), 'k442': (4, 4, 2)})
z3.RK['M'], z3.EK['M'] = 'k221', 'k332'      # k yogunlugu: k221 >= H k112, k332 >= H k223 (en kisa k*L 17.98 / 26.97 A)
z3.CONF['S60M'] = ('O60', [], 'M')

def kontrol():
    import spglib
    r = z.kur('M'); A = [[q * z.A_PBE for q in v] for v in z.CELLS['M']]; Zn = {'Bi': 83, 'Zn': 30, 'O': 8}
    d = spglib.get_symmetry_dataset((A, [o[2] for o in r], [Zn[o[0]] for o in r]), symprec=1e-3)
    c = collections.Counter(r[e][0] for e in set(d.equivalent_atoms))
    lab = [o[1] for o in r]; esd = d.equivalent_atoms[lab.index('BiI')] == d.equivalent_atoms[lab.index('BiII')]
    print('S60M: %d atom, uzay grubu %s (#%d), esdegersiz %s, Bi-I == Bi-II: %s' % (len(r), d.international, d.number, dict(c), esd))
    if d.international != 'C2' or len(r) != 99: z.dur('beklenen C2 / 99 atom degil')

def oku():
    R = {}
    for a, k in (('S60', 'k223'), ('S60T', 'k332'), ('S60M', 'k332'), ('S60M', 'k442')):
        r, s = z3.rel_oku(a), z3.sp_oku(a, k)
        R[(a, k)] = s['E'] if s and s['jd'] else None
        print('%-5s rel JD %s BF %s E %s | sp_%s E %s Fmax %s' % (a, r and r['jd'], r and r['bf'], r and r['E'], k, s and s['E'], s and s['fmax']))
    h = R[('S60', 'k223')]
    for a, k in (('S60T', 'k332'), ('S60M', 'k332'), ('S60M', 'k442')):
        if h and R[(a, k)]: print('  %s(%s) - S60(H, k223) = %+.1f meV/99 atom' % (a, k, (R[(a, k)] - h) * z3.RY * 1e3))

if __name__ == '__main__':
    m = sys.argv[1:]
    if m == ['uret']: kontrol(); z3.uret(['S60M'])
    elif m == ['sp']: z3.sp('S60M', 'k332')
    elif m == ['k4']: z3.sp('S60M', 'k442')
    elif m == ['oku']: oku()
    elif m == ['kontrol']: kontrol()
    else: z.dur('kullanim: zn_z7.py uret | sp | k4 | oku')
