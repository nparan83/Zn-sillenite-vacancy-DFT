#!/usr/bin/env python3
# zn_z7b3.py : z7b tarama sonucunun duzeltmesi (21.12) - BM1/AM1 k111 geometrisi k332'de Fmax ~0.008 Ry/bohr (esik 1e-3'un 8 kati)
# H ile ayni protokol: k111 relaks sonundan k332 relaks devami, forc_conv_thr 1e-3 (z3.k3; dizin adi rel_k223 eski ad)
# Kullanim (dizin /arf/scratch/nparan/SilenitZn): k3 | devam AD | oku
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z7b as b, zn_z1 as z, zn_z3 as z3
BB2_R3 = -7417.74032500                   # zn_z3_oku.log: "k223 devam BB2 ... E -7417.74032500" [r3]

def oku():
    E = {}
    for a in b.AD:
        r = z3.r3_oku(a)
        if r is None: print('%-4s rel_k223 yok' % a); continue
        E[a] = r['E'] if r.get('jd') and r.get('bf') else None
        print('%-4s r3(k332) JD %s BF %s adim %s sa %.1f E %s Fmax %s' % (a, r.get('jd'), r.get('bf'), r.get('ns'), (r.get('w') or 0) / 3600, r.get('E'), r.get('fmax')))
    if E.get('BM1') and E.get('AM1'):
        print('  M sinif farki [r3] E(AM1) - E(BM1) = %+.3f eV  (H +0.705, T +0.571; k111-tarama sp: +0.385)' % ((E['AM1'] - E['BM1']) * z3.RY))
    if E.get('BM1'): print('  O58 duzen [r3]: E(BM1, M) - E(BB2, H) = %+.1f meV/97 atom (tarama sp: +527.8)' % ((E['BM1'] - BB2_R3) * z3.RY * 1e3))

if __name__ == '__main__':
    m = sys.argv[1:]
    if m == ['k3']: [z3.k3(a) for a in b.AD]
    elif len(m) == 2 and m[0] == 'devam': z3.devam(m[1] + '/rel_k223')
    elif m == ['oku']: oku()
    else: z.dur('kullanim: zn_z7b3.py k3 | devam AD | oku')
