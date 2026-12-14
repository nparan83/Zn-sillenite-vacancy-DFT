#!/usr/bin/env python3
# zn_gap_final.py : Kohn-Sham gaps (electron counting) from the run that gives each configuration's energy (Tur 1, item A6):
# rel_k223 (continued relaxation; XML holds the eigenvalues of its last scf, i.e. the final geometry) when it exists, else sp_k223.
# The sp_k223 gap of the same configuration is printed beside it for comparison (Table 3 of v1.8 used sp_k223).
import os, glob, gzip, xml.etree.ElementTree as ET
S = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'calculations', '03_site'); H = 27.211386
def gap(d):
    f = glob.glob(d + '/out/*.save/data-file-schema.xml.gz')
    if len(f) != 1: return None
    bs = ET.parse(gzip.open(f[0])).getroot().find('.//band_structure')
    nb = int(round(float(bs.find('nelec').text))) // 2
    E = [[float(x) * H for x in k.find('eigenvalues').text.split()] for k in bs.iter('ks_energies')]
    return min(e[nb] for e in E) - max(e[nb - 1] for e in E), len(E)
print('%-5s %-8s %9s %4s | %9s | %8s' % ('conf', 'source', 'gap(eV)', 'nk', 'sp_k223', 'diff'))
for c in sorted(os.listdir(S)):
    if not os.path.isdir('%s/%s/sp_k223' % (S, c)) and not os.path.isdir('%s/%s/rel_k223' % (S, c)): continue
    sp = gap('%s/%s/sp_k223' % (S, c)) or gap('%s/%s/rel_k223/sp_k223' % (S, c))
    r3 = gap('%s/%s/rel_k223' % (S, c))
    g, src = (r3, 'rel_k223') if r3 else (sp, 'sp_k223')
    if g is None: print('%-5s no XML' % c); continue
    print('%-5s %-8s %9.4f %4d | %9s | %8s' % (c, src, g[0], g[1], '%.4f' % sp[0] if sp else '-', '%+.4f' % (g[0] - sp[0]) if sp and r3 else '-'))
