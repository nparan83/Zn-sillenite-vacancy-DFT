#!/usr/bin/env python3
# zn_csv.py: sekil verisi -> 99_analiz/zn_veri.csv (enerji: oku ile ayni kaynak kurali; geometri: son relaks konumlari)
import sys, os, csv
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z3 as z3
RY = 13.605693; rows = []
def row(ad, tag, q, X, a=None, olcek=z3.SC):
    g, zno, yer, zd = z3.geo(ad, X, a); s, rr = g['bir']; s2, _ = g['iki']
    r = dict(ad=tag, hucre=z3.hc(ad), sinif=z3.CONF[ad][0], bosluk='+'.join(z3.CONF[ad][1]), kaynak=q.get('src', ''), E_Ry='%.8f' % q['E'],
             Fmax='%.5f' % q.get('fmax', float('nan')), a_A='%.4f' % (a or z3.z.A_PBE), olcek='%.4f' % olcek,
             kayma_ort='%.4f' % (olcek * sum(s) / len(s)) if s else '', kayma_iki='%.4f' % (olcek * sum(s2) / len(s2)) if s2 else '',
             O3_2a='%.4f' % (olcek * sum(rr) / len(rr)), Zn_d='%.4f' % zd[0])
    for bl in ('BiI', 'BiII'):
        ds, ang, h = yer[bl]; r[bl + '_BiO3'] = '%.4f' % (olcek * sum(ds[:3]) / 3); r[bl + '_aci'] = '%.2f' % ang; r[bl + '_h'] = '%.4f' % (olcek * h)
    rows.append(r)
for ad in z3.CONF:
    if not os.path.isdir('%s/%s' % (z3.SD, ad)): continue
    r3 = z3.r3_oku(ad); R = z3.rel_oku(ad)
    if r3 and not r3.get('eksik') and r3['jd'] and r3['bf']: q, X = dict(r3, src='r3'), r3['X']
    else:
        q = z3.sp_oku(ad, z3.EK[z3.hc(ad)]); X = R['X'] if R else None
        if not (q and q['jd'] and R and R['jd'] and R['bf']): continue
        q = dict(q, src='sp')
    if not q['fchk'] or q['fmax'] > 1e-3: continue          # yalniz O3b gecen yapilar
    row(ad, ad, q, X)
    if os.path.isdir('%s/%s/rel_aexp' % (z3.SD, ad)):
        A = z3.rel_oku(ad + '/rel_aexp')
        if A and A['jd'] and A['bf']: row(ad, ad + '@aexp', dict(A, src='aexp'), A['X'], z3.AEXP, 1.0)
k = list(rows[0].keys())
with open(z3.z.ZD + '/99_analiz/zn_veri.csv', 'w', newline='') as f: w = csv.DictWriter(f, fieldnames=k); w.writeheader(); w.writerows(rows)
print('yazildi: 99_analiz/zn_veri.csv, %d satir (%s)' % (len(rows), ' '.join(r['ad'] for r in rows)))
