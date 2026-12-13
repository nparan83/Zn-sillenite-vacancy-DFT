#!/usr/bin/env python3
# zn_z6_tani.py : (1) tarama: bosluk gevseme sirasinda yer degistirdi mi? bos kalan ideal O konumu, en cok kayan O, Bi_tet koordinasyonu
#                 (2) k3 bekleyenlerin sp_k223 on-degerleri (k223 devami enerjiyi yalniz dusurur)
import sys, os, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)))); import zn_z6 as z6
z3, z, z5 = z6.z3, z6.z, z6.z5; L = z.CELLS['H']; A = z.A_PBE; RY = z3.RY
def adlar(at):
    n = {}; out = []
    for o in at:
        if o[1] in ('O1', 'O2'): k = n.get(o[1], 0); n[o[1]] = k + 1; out.append('%s_%02d' % (o[1], k))
        else: out.append(o[1])
    return out
full = z.kur('H'); fad = adlar(full)
for a in ['CP0', 'CQ1', 'C01', 'C14', 'C02', 'C03']:
    r = z3.rel_oku('tarama/' + a)
    if not r or not r['X']: print(a, 'relaks yok'); continue
    X, ide = r['X'], z3.yapi(a)[0]; lab = [o[1] for o in ide]
    bos = sorted((min(z.mimg(full[i][2], X[j][2], L)[0] * A for j in range(len(X)) if X[j][0] == 'O'), fad[i]) for i in range(len(full)) if full[i][0] == 'O')[-2:]
    kay = sorted(((z.mimg(X[i][2], ide[i][2], L)[0] * A, lab[i]) for i in range(len(X)) if X[i][0] == 'O'), reverse=True)[:3]
    print('%-4s %-6s | en bos 2 ideal O: %s | en cok kayan O: %s ' % (a, z6.TAR[a][0],
          ', '.join('%s %.2f' % (s, d) for d, s in bos), ', '.join('%s %.2f' % (s, d) for d, s in kay)))
    print('      ' + ' | '.join('%s %s' % (b, ' '.join('%.2f' % q for q in z5.mesafe(X, lab.index(b), lab)[:5])) for b in ('BiI', 'BiII', 'Zn')))
e58, e59 = z6.ebest('BB2')[0], z6.ebest('V1P0')[0]
print('k3 bekleyenler, sp_k223 on-degeri (meV; BB2 / V1P0 = 0):')
for a in z6.C1C3:
    s = z3.sp_oku(a, 'k223')
    if s and s['jd']: print('  %-5s %-6s %8.1f  Fmax %.5f' % (a, '+'.join(z3.CONF[a][1]), (s['E'] - (e59 if a.startswith('V1') else e58)) * RY * 1e3, s['fmax']))
