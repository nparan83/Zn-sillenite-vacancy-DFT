#!/usr/bin/env python3
# zn_bands.py : lowest empty NC bands relative to the VBM (min..max over the k223 mesh) for S60, V1P0, BB2,
# from calculations/04_elek/AD/out/nc_AD.save/data-file-schema.xml.gz. A band is "narrow" if separated from the wide conduction band.
import os, gzip, xml.etree.ElementTree as ET
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'calculations', '04_elek'); H = 27.211386
for a in ('S60', 'V1P0', 'BB2'):
    r = ET.parse(gzip.open('%s/%s/out/nc_%s.save/data-file-schema.xml.gz' % (D, a, a))).getroot().find('.//band_structure')
    nb = int(round(float(r.find('nelec').text))) // 2
    E = [[float(x) * H for x in k.find('eigenvalues').text.split()] for k in r.iter('ks_energies')]
    vbm = max(e[nb - 1] for e in E)
    print('%-4s nk %d occupied %d | ' % (a, len(E), nb) + '  '.join('band %d %.3f..%.3f eV' % (nb + i + 1, min(e[nb + i] for e in E) - vbm,
          max(e[nb + i] for e in E) - vbm) for i in range(4)))
