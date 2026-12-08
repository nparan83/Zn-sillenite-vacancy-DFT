#!/usr/bin/env python3
# zn_s60_band.py : orbital character of the two narrow unoccupied bands at the CBM of S60 (bands 472-473, PAW),
# k-weighted average of the projwfc |psi|^2 decomposition (calculations/04_elek/S60/proj.out, weights from paw.out).
import os, re, gzip, collections
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'calculations', '04_elek', 'S60')
rd = lambda f: gzip.open(f, 'rt', errors='ignore').read()
t, po = rd(D + '/proj.out.gz'), rd(D + '/paw.out.gz')
BANDS = (472, 473); LAB = {37: 'Bi-I', 38: 'Bi-II', 39: 'Zn'}
wk = [float(x) for x in re.findall(r'k\(\s*\d+\) = \([^)]*\), wk =\s*([\d.]+)', po)]
blocks = re.split(r' k = ', t)[1:]; wk = wk[:len(blocks)]
st = {int(m.group(1)): (int(m.group(2)), m.group(3), int(m.group(4))) for m in re.finditer(r'state #\s*(\d+): atom\s+(\d+)\s+\((\w+)\s*\).*?l=(\d)', t)}
acc, W = collections.defaultdict(float), 0.0
for ik, b in enumerate(blocks):
    for m in re.finditer(r'==== e\(\s*(\d+)\) =\s*(-?[\d.]+) eV ====\s*\n(.*?)\|psi\|\^2 = ([\d.]+)', b, re.S):
        if int(m.group(1)) not in BANDS: continue
        W += wk[ik]
        for w, s in re.findall(r'([\d.]+)\*\[#\s*(\d+)\]', m.group(3)):
            a, el, l = st[int(s)]; acc[(LAB.get(a, 'framework ' + el if el == 'Bi' else el), 'spdf'[l])] += float(w) * wk[ik]
print('S60 bands %s, %d k points, weights %s' % (BANDS, len(blocks), wk))
for k, v in sorted(acc.items(), key=lambda x: -x[1]):
    if v / W >= 0.005: print('%-14s %s  %.3f' % (k[0], k[1], v / W))
print('O 2p %.3f | Bi_tet 6s %.3f | framework Bi %.3f | Zn %.3f' % (acc[('O', 'p')] / W, (acc[('Bi-I', 's')] + acc[('Bi-II', 's')]) / W,
      sum(v for k, v in acc.items() if k[0] == 'framework Bi') / W, sum(v for k, v in acc.items() if k[0] == 'Zn') / W))
