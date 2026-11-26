#!/usr/bin/env python3
# zn_gap.py: QE XML (nspin=1) -> elektron sayimiyla gap, kismi dolu durum sayisi. Kullanim: zn_gap.py dizin...
import sys, glob, xml.etree.ElementTree as ET
H = 27.211386
for d in sys.argv[1:]:
    f = glob.glob(d.rstrip('/') + '/out/*.save/data-file-schema.xml')
    if len(f) != 1: print('%-14s XML %d adet -> atlandi' % (d, len(f))); continue
    bs = ET.parse(f[0]).getroot().find('.//band_structure')
    if bs is None or bs.find('lsda').text.strip() != 'false': print('%-14s band_structure yok / nspin!=1 -> DUR' % d); continue
    ne = float(bs.find('nelec').text); nb = int(round(ne)) // 2
    ef = float(bs.find('fermi_energy').text) * H
    E, O = [], []
    for ks in bs.iter('ks_energies'):
        E.append([float(x) * H for x in ks.find('eigenvalues').text.split()])
        O.append([float(x) for x in ks.find('occupations').text.split()])
    if not E or abs(ne - 2 * nb) > 1e-6: print('%-14s k yok ya da tek elektron sayisi -> DUR' % d); continue
    om = max(max(o) for o in O); s = 2.0 if om > 1.5 else 1.0
    vbm = max(e[nb - 1] for e in E); cbm = min(e[nb] for e in E)
    kd = sum(1 for o in O for x in o if 0.01 < x / s < 0.99)
    nocc = 2 * sum(sum(x / s for x in o) for o in O) / len(O)
    print('%-14s nk %2d nelec %4.0f VBM-EF %+.3f CBM-EF %+.3f gap(sayim) %+.4f eV | kismi-dolu %d | maxocc %.3f' % (
        '/'.join(d.rstrip('/').split('/')[-2:]), len(E), ne, vbm - ef, cbm - ef, cbm - vbm, kd, om))
