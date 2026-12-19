#!/usr/bin/env python3
# zn_z7b.py : C2 (M) hucresinde bosluk sinif kontrolu (19.12, secenek b) - 1 B+B' + 1 A+B, k111 on-relaks + sp k332 (tarama)
# BM1 = P3+Q0 : H'deki BB2 (P0+Q1) ile ayni geometri (d_VV 6.622 A, yalin cift acisi 109.5; M'de Bi-I == Bi-II)
# AM1 = Z1+P1 : H'deki en dusuk A+B AB10 (Z1+Q1) ile ayni geometri (d_VV 8.994 A, 0 / 180 derece)
# Kullanim (dizin /arf/scratch/nparan/SilenitZn): uret | devam AD | sp | oku
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z7, zn_z1 as z, zn_z3 as z3
z.KM['k111'] = (1, 1, 1)
z3.RK['M'] = 'k111'                       # yalniz bu paket: tarama relaksi (S60M k221 ile yapildi)
z3.CONF.update({'BM1': ("B+B'", ['P3', 'Q0'], 'M'), 'AM1': ('A+B', ['Z1', 'P1'], 'M')})
AD = ['BM1', 'AM1']
H = {'BB2': -7417.74021967}               # zn_z3_oku.log (BB2 sp_k223); H sinif farki AB10-BB2 +0.705 eV (zn_z6_oku.log)

def oku():
    E = {}
    for a in AD:
        r, s = z3.rel_oku(a), z3.sp_oku(a, 'k332')
        E[a] = s['E'] if s and s['jd'] else None
        print('%-4s rel JD %s BF %s adim %s sa %.1f E %s | sp_k332 E %s Fmax %s' % (a, r and r['jd'], r and r['bf'], r and r['ns'],
              (r['w'] / 3600) if r else 0, r and r['E'], s and s['E'], s and s['fmax']))
    if E['BM1'] and E['AM1']:
        print('  M sinif farki E(AM1) - E(BM1) = %+.3f eV   (H +0.705 [AB10-BB2], T +0.571 [AT1-BT5])' % ((E['AM1'] - E['BM1']) * z3.RY))
    if E['BM1']: print('  O58 duzen: E(BM1, M k332) - E(BB2, H k223) = %+.1f meV/97 atom' % ((E['BM1'] - H['BB2']) * z3.RY * 1e3))

if __name__ == '__main__':
    m = sys.argv[1:]
    if m == ['uret']: z3.uret(AD)
    elif len(m) == 2 and m[0] == 'devam': z3.devam(m[1])
    elif m == ['sp']: [z3.sp(a, 'k332') for a in AD]
    elif m == ['oku']: oku()
    else: z.dur('kullanim: zn_z7b.py uret | devam AD | sp | oku')
