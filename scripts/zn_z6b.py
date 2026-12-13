#!/usr/bin/env python3
# zn_z6b.py : V1P3b = tarama C14'un son geometrisi (O1_24 boslugu gevsemede P3 boslugu + O2_02 -> Bi-II 2.28 A'ya donustu);
#   tam protokol (k112 relaks -> sp k223 -> Fmax > 1e-3 ise rel_k223) ile V1P1'in (ayni yorunge) daha dusuk yerel minimumu mu? Kullanim: uret | sp | k3 | oku
import sys, os, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z6 as z6
z3, z, z5 = z6.z3, z6.z, z6.z5; A = 'V1P3b'
z3.CONF[A] = ('O59', ['O1_24'])        # atom listesi C14 ile ayni (etiketler ideal kokenli; P3 atomu O1_24 konumunda)
def uret():
    r = z3.rel_oku('tarama/C14')
    if not r or not (r['jd'] and r['bf']) or r['X'] is None: z6.dur('tarama/C14 K1 degil')
    at, cv = z3.yapi(A)[:2]
    if [x[0] for x in r['X']] != [o[0] for o in at]: z6.dur('atom sirasi')
    t, ne, n = z.girdi(open(z.TPL).read(), A, r['X'], cv, 'relax', 80, 'k112')
    if ne != 944: z6.dur('elektron %d' % ne)
    z3.girdi_yaz('%s/%s' % (z3.SD, A), re.sub(r'(?i)(&control)', r'\1\n  max_seconds = %d' % z3.ESEC, t, count=1))
    print('yazildi: 03_site/%s/run.in (relax k112, baslangic tarama/C14 son konumlari)' % A)
def oku():
    e0 = z6.ebest('V1P0')[0]
    for a in ('V1P0', 'V1P1', A):
        e, st, fm, X = z6.ebest(a); s = z3.sp_oku(a, 'k223')
        pre = '' if s is None or not s['jd'] else ' (sp on-degeri %+.1f)' % ((s['E'] - e0) * z3.RY * 1e3)
        lab = [o[1] for o in z3.yapi(a)[0]]
        g = ' | '.join('%s %s' % (b, ' '.join('%.2f' % q for q in z5.mesafe(X, lab.index(b), lab)[:5])) for b in ('BiI', 'BiII')) if X else ''
        de = '%+.1f meV' % ((e - e0) * z3.RY * 1e3) if e is not None and st != 'k3' else 'nan'
        print('%-6s %-3s %s%s | %s' % (a, st, de, pre, g))
m = sys.argv[1:]
if m == ['uret']: uret()
elif m == ['sp']: z3.sp(A, 'k223')
elif m == ['k3']: z3.k3(A)
elif m == ['oku']: oku()
else: z6.dur('kullanim: zn_z6b.py uret | sp | k3 | oku')
