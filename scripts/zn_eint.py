#!/usr/bin/env python3
# zn_eint.py: O10a E_int + E_f (O-rich, isaret yorumlanmaz). Kullanim: zn_eint.py BB2
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z3 as z3
RY, O2 = 13.605693, -63.61024670   # O2: Bi25FeO39/06_referans (80 Ry)
def e3(a):
    q = z3.r3_oku(a); s = 'r3'
    if q is None: q = z3.sp_oku(a, 'k223'); s = 'sp'
    if not q or not q.get('jd') or (s == 'r3' and not q.get('bf')): sys.exit('### %s k223 enerjisi yok/K1 degil -> DUR' % a)
    if not q['fchk'] or q['fmax'] > 1e-3: sys.exit('### %s O3b: fchk %s Fmax %.5f -> once k3 -> DUR' % (a, q['fchk'], q['fmax']))
    print('%-5s [%s] E %.8f Ry | Fmax %.5f' % (a, s, q['E'], q['fmax'])); return q['E']
o58 = sys.argv[1]; v = z3.CONF[o58][1]
if len(v) != 2 or z3.CONF[o58][0] != "B+B'": sys.exit('### B+B\' O58 bekleniyor -> DUR')
a1, a2 = 'V1' + v[0], 'V1' + v[1]
E58, E60, E1, E2 = e3(o58), e3('S60'), e3(a1), e3(a2)
print('E_int(O10a) = E(%s) + E(S60) - E(%s) - E(%s) = %+.4f eV  (O12b esigi |E_int| >= 0.10)' % (o58, a1, a2, (E58 + E60 - E1 - E2) * RY))
for a, e in ((a1, E1), (a2, E2)): print('E_f1(%s) = %+.4f eV ; E_f2(%s -> %s) = %+.4f eV' % (a, (e - E60 + O2 / 2) * RY, a, o58, (E58 - e + O2 / 2) * RY))
print('E_f(2V_O, %s) = %+.4f eV | O-rich, PBE O2 duzeltmesi yok -> mutlak isaret YORUMLANMAZ (O10)' % (o58, (E58 - E60 + O2) * RY))
