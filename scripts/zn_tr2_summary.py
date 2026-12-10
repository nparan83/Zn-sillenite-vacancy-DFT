import csv, collections
R=list(csv.DictReader(open('data/zn_elf_tr2.csv'))); g=collections.defaultdict(list)
for r in R: g[(r['yapi'], r['Rm'], r['theta'], r['dr'])].append(r)
for k,v in g.items():
    tet=[r for r in v if r['ad']!='fw']; fw=[r for r in v if r['ad']=='fw']
    f=lambda x: '-' if x=='nan' else '%.3f'%float(x)
    print('%s Rm %s th %s dr %s | ' % k + ' | '.join('%s prominence %s r_max %s maxO %s' % (r['ad'], f(r['belirginlik']), f(r['r_maks']), f(r['maks_O'])) for r in tet) +
          ' | framework prominence %.3f-%.3f, r_max %.3f-%.3f, maxO %.2f-%.2f' % (min(float(r['belirginlik']) for r in fw), max(float(r['belirginlik']) for r in fw), min(float(r['r_maks']) for r in fw if r['r_maks']!='nan'), max(float(r['r_maks']) for r in fw if r['r_maks']!='nan'), min(float(r['maks_O']) for r in fw if r['maks_O']!='nan'), max(float(r['maks_O']) for r in fw if r['maks_O']!='nan')))
