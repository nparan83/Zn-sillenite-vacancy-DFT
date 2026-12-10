#!/usr/bin/env python3
# zn_z5.py : AI-hakem oncesi ek hesaplar (durum 08.12). Dizin: /arf/scratch/nparan/SilenitZn, betik 99_analiz/ altinda.
#   H1 (elektronlar nereye gidiyor?): AB1, BS1, BC1 son NC geometrisinde PAW scf + projwfc (Lowdin, PDOS) ve NC scf + ELF (Z4 ile ayni ayar)
#   H2 (P3 simetri kisiti eyer noktasi mi?): BB1 ve AB1 son geometri + rastgele sarsma (+-0.05 A, sabit tohum), nosym, relax k112 (forc 1e-4)
#   python3 99_analiz/zn_z5.py uret        -> 04_elek/{AB1,BS1,BC1}/{paw,nc,proj,elf}.in ; 03_site/{BB1,AB1}/rel_p1/run.in
#   python3 99_analiz/zn_z5.py k3p AD      -> 03_site/AD/rel_p1/k223/run.in (k112 bitince: k223 relaks devami, forc 1e-3, nosym; Z3 O3b kurali)
#   python3 99_analiz/zn_z5.py oku         -> H1: Lowdin n_6s, r (D0 = S60), gap, Bi_tet/Zn geometri; H2: enerji, sapma; 99_analiz/z5_elf.tgz
import sys, os, re, glob, math, random, tarfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z3 as z3, zn_z4 as z4
z = z3.z; ZD, SD, ED = z.ZD, z3.SD, z4.ED
H1 = {'AB1': 'AB1/rel_k223', 'BS1': 'BS1/rel_k223', 'BC1': 'BC1'}      # son geometri kaynagi (Tablo 3 enerjisinin geldigi relaks)
H2 = {'BB1': ('BB1', 11), 'AB1': ('AB1/rel_k223', 12)}                   # (kaynak, tohum)
AMP, NEP_O58 = 0.05, 930
def dur(m): sys.exit('### ' + m + ' -> DUR')
def son_X(src):
    r = z3.rel_oku(src)
    if r is None or not (r['jd'] and r['bf']) or r['X'] is None: dur('%s: K1 relaks yok' % src)
    return r
def nosym(t): return re.sub(r'(?i)(&system)', r'\1\n  nosym = .true.', t, count=1)
def uret():
    T = open(z.TPL).read()
    for a, src in H1.items():
        d = '%s/%s' % (ED, a); os.makedirs(d, exist_ok=True)
        if glob.glob(d + '/*.out'): dur('%s icinde cikti var' % d)
        r = son_X(src); at, cv = z3.yapi(a)[:2]
        if [x[0] for x in r['X']] != [o[0] for o in at]: dur('%s atom sirasi' % a)
        nc, ne, n = z.girdi(T, 'nc_' + a, r['X'], cv, 'scf', 80, 'k223')
        if ne != 938: dur('%s NC elektron %d' % (a, ne))
        nc = re.sub(r'(?im)^\s*tstress\s*=\s*\.true\.\s*,?\s*$\n?', '', nc)
        p = re.sub(r"(prefix\s*=\s*')[^']*'", r"\1paw_%s'" % a, nc, count=1)
        p = re.sub(r'ecutwfc\s*=\s*[0-9.dD]+', 'ecutwfc = 60.0', p); p = re.sub(r'ecutrho\s*=\s*[0-9.dD]+', 'ecutrho = 480.0', p)
        for e, u in z4.PAW.items(): p, k = re.subn(r'(?im)^(\s*%s\s+[0-9.]+\s+)\S+\s*$' % e, r'\g<1>%s' % u, p); k == 1 or dur('%s tur satiri' % e)
        p = re.sub(r'(?i)(&electrons[^\n]*\n)', r"\1  mixing_beta = 0.2\n  mixing_mode = 'local-TF'\n  electron_maxstep = 300\n", p, count=1)
        if re.search(r'nspin|ONCV', p): dur('PAW girdisinde nspin/ONCV kalintisi')
        open(d + '/paw.in', 'w').write(p); open(d + '/nc.in', 'w').write(nc)
        open(d + '/proj.in', 'w').write("&PROJWFC\n  prefix='paw_%s', outdir='./out'\n  ngauss=0, degauss=0.01, DeltaE=0.02, Emin=-25.0, Emax=15.0\n  filpdos='paw_%s'\n/\n" % (a, a))
        open(d + '/elf.in', 'w').write("&INPUTPP\n  prefix='nc_%s', outdir='./out', filplot='elf.dat', plot_num=8\n/\n&PLOT\n  nfile=1, filepp(1)='elf.dat', weight(1)=1.0, iflag=3, output_format=6, fileout='%s_elf.cube'\n/\n" % (a, a))
        print('H1 yazildi: 04_elek/%s/{paw,nc,proj,elf}.in  (kaynak 03_site/%s, son geometri)' % (a, src))
    L = [[q * z.A_PBE for q in v] for v in z.CELLS['H']]; Li = z.inv3(L)
    for a, (src, seed) in H2.items():
        r = son_X(src); at, cv = z3.yapi(a)[:2]; rnd = random.Random(seed); X = []
        for s, _, f in r['X']:
            c = [sum(f[i] * L[i][j] for i in range(3)) + rnd.uniform(-AMP, AMP) for j in range(3)]
            X.append([s, None, [sum(c[i] * Li[i][j] for i in range(3)) % 1.0 for j in range(3)]])
        t, ne, n = z.girdi(T, '%s_p1' % a, X, cv, 'relax', 80, 'k112')
        if ne != 938: dur('%s elektron %d' % (a, ne))
        t = re.sub(r'(?i)(&control)', r'\1\n  max_seconds = %d' % z3.ESEC, nosym(t), count=1)
        z3.girdi_yaz('%s/%s/rel_p1' % (SD, a), t)
        print('H2 yazildi: 03_site/%s/rel_p1/run.in (relax k112, nosym, sarsma +-%.2f A tohum %d, kaynak %s)' % (a, AMP, seed, src))
    z3.yazjob(); print('-> URETIM OK. Isler: sbatch -J znC_z5_AD job_z4.sh AD (H1) ; sbatch -J znC_p1_AD job_z3.sh AD/rel_p1 (H2)')
def k3p(a):
    r = son_X('%s/rel_p1' % a); at, cv = z3.yapi(a)[:2]
    t, ne, n = z.girdi(open(z.TPL).read(), '%s_p1k3' % a, r['X'], cv, 'relax', 80, 'k223')
    t = z.setk(t, 'forc_conv_thr', '1.0d-3')
    t = re.sub(r'(?i)(&control)', r'\1\n  max_seconds = %d' % z3.ESEC, nosym(t), count=1)
    z3.girdi_yaz('%s/%s/rel_p1/k223' % (SD, a), t); print('yazildi: 03_site/%s/rel_p1/k223/run.in -> sbatch -J znC_p1k3_%s job_z3.sh %s/rel_p1/k223' % (a, a, a))
def mesafe(X, i, lab):
    L = [[q * z.A_PBE for q in v] for v in z.CELLS['H']]; d = []
    for j, l in enumerate(lab):
        if l in ('Bi', 'BiI', 'BiII', 'Zn'): continue
        f = [X[j][2][k] - X[i][2][k] for k in range(3)]; f = [q - round(q) for q in f]
        d.append(math.sqrt(sum(sum(f[k] * L[k][m] for k in range(3)) ** 2 for m in range(3))))
    return sorted(d)[:5]
def oku():
    s60 = '%s/S60/proj.out' % ED
    if not os.path.exists(s60): dur('04_elek/S60/proj.out yok (D0 icin)')
    lab0 = [o[1] for o in z3.yapi('S60')[0]]; L0 = z4.lowdin(open(s60).read())
    sk0 = sum(L0[i + 1][1] for i, l in enumerate(lab0) if l == 'Bi') / lab0.count('Bi')
    D0 = sum(L0[lab0.index(b) + 1][1] - sk0 for b in ('BiI', 'BiII')) / 2; print('D0 (S60) = %+.5f  (makale -0.47165)' % D0)
    for a, src in H1.items():
        d = '%s/%s' % (ED, a); lab = [o[1] for o in z3.yapi(a)[0]]; X = son_X(src)['X']
        geo = ' | '.join('%s %s' % (b, ' '.join('%.3f' % q for q in mesafe(X, lab.index(b), lab))) for b in ('BiI', 'BiII', 'Zn'))
        print('%-4s geometri (5 en yakin O, A): %s' % (a, geo))
        if not os.path.exists(d + '/proj.out') or 'JOB DONE' not in open(d + '/proj.out').read(): print('     proj yok/JD yok'); continue
        Lw = z4.lowdin(open(d + '/proj.out').read()); ne, vbm, cbm = z4.kenar(d, 'paw_' + a)
        if len(Lw) != len(lab) or abs(ne - NEP_O58) > 1e-6: dur('%s Lowdin %d / elektron %g' % (a, len(Lw), ne))
        sk = sum(Lw[i + 1][1] for i, l in enumerate(lab) if l == 'Bi') / lab.count('Bi')
        print('     PAW gap %.3f eV | kafes n_6s %.4f | ' % (cbm - vbm, sk) + ' | '.join('%s n_6s %.4f r %.2f q %.3f' % (b, Lw[lab.index(b) + 1][1],
              (Lw[lab.index(b) + 1][1] - sk) / D0, Lw[lab.index(b) + 1][0]) for b in ('BiI', 'BiII')) + ' | Zn q %.3f' % Lw[lab.index('Zn') + 1][0])
        nc = d + '/nc.out'; print('     NC: JD %d, E %s Ry, cube %s' % ('JOB DONE' in open(nc).read() if os.path.exists(nc) else 0,
              z.son(r'^!\s+total energy\s+=\s+(-?[\d.]+)', open(nc).read()) if os.path.exists(nc) else '-', os.path.exists('%s/%s_elf.cube' % (d, a))))
    cub = [f for a in H1 for f in glob.glob('%s/%s/%s_elf.cube' % (ED, a, a))]
    if cub:
        with tarfile.open(ZD + '/99_analiz/z5_elf.tgz', 'w:gz') as tf:
            for f in cub: tf.add(f, arcname=os.path.basename(f))
        print('yazildi: 99_analiz/z5_elf.tgz (%d cube)' % len(cub))
    eB = z3.r3_oku('BB2')['E']
    for a, (src, seed) in H2.items():
        r0 = son_X(src); lab = [o[1] for o in z3.yapi(a)[0]]
        for tag in ('rel_p1', 'rel_p1/k223'):
            r = z3.rel_oku('%s/%s' % (a, tag))
            if r is None: print('%-4s %-11s yok' % (a, tag)); continue
            msg = 'JD %d bfgs %d adim %d E %s' % (r['jd'], r['bf'], r['ns'], r['E'])
            if r['X']:
                Lc = [[q * z.A_PBE for q in v] for v in z.CELLS['H']]; dv = []
                for x, y in zip(r['X'], r0['X']):
                    f = [x[2][k] - y[2][k] for k in range(3)]; f = [q - round(q) for q in f]
                    dv.append(math.sqrt(sum(sum(f[k] * Lc[k][m] for k in range(3)) ** 2 for m in range(3))))
                msg += ' | P3 sonuna gore RMS %.3f max %.3f A' % (math.sqrt(sum(q * q for q in dv) / len(dv)), max(dv))
                msg += ' | BiI ' + ' '.join('%.3f' % q for q in mesafe(r['X'], lab.index('BiI'), lab)[:4]) + ' | BiII ' + ' '.join('%.3f' % q for q in mesafe(r['X'], lab.index('BiII'), lab)[:4])
            if tag.endswith('k223') and r['E'] is not None: msg += ' | E - E(BB2) = %+.1f meV' % ((r['E'] - eB) * z3.RY * 1000)
            print('%-4s %-11s %s' % (a, tag, msg))
if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['uret']: uret()
    elif len(a) == 2 and a[0] == 'k3p' and a[1] in H2: k3p(a[1])
    elif a == ['oku']: oku()
    else: dur('kullanim: zn_z5.py uret | k3p BB1|AB1 | oku')
