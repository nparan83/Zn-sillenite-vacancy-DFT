#!/usr/bin/env python3
# zn_z4.py : Z4 elektronik yapi (durum 4a 25.11-Z4). Dizin: SilenitZn.
#   python3 99_analiz/zn_z4.py uret   -> 04_elek/<AD>/{paw.in, proj.in, nc.in, elf.in} + job_z4.sh
#   python3 99_analiz/zn_z4.py oku    -> Lowdin n_6s (Bi_tet, kafes Bi), r orani, Bi_tet 6s PDOS agirliklari (VBM'e gore), gap; 99_analiz/z4_pdos.csv
# PAW: pslibrary 1.0.0 (Bi.pbe-dn, Zn.pbe-dnl, O.pbe-n), 60/480 Ry (sablon Bi25FeO39/07_paw_pdos/pawB.in), NC relaks geometrisi; nspin = 1 (spin testi 5r).
import sys, os, re, glob, math, xml.etree.ElementTree as ET
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z3 as z3
ZD = z3.z.ZD; ED = ZD + '/04_elek'; H = 27.211386
YAP = {'S60': 'S60/rel_k223/sp_k223', 'V1P0': 'V1P0/sp_k223', 'BB2': 'BB2/rel_k223/sp_k223'}   # NC scf girdileri (son geometri, k223, 80 Ry)
PAW = {'Bi': 'Bi.pbe-dn-kjpaw_psl.1.0.0.UPF', 'Zn': 'Zn.pbe-dnl-kjpaw_psl.1.0.0.UPF', 'O': 'O.pbe-n-kjpaw_psl.1.0.0.UPF'}
NEP = {'S60': 942, 'V1P0': 936, 'BB2': 930}
def dur(m): sys.exit('### ' + m + ' -> DUR')
def uret():
    for a, src in YAP.items():
        f = '%s/03_site/%s/run.in' % (ZD, src)
        if not os.path.exists(f): dur('NC girdisi yok: %s (once: zn_z3.py sp %s k223)' % (f, src.rsplit('/sp_k223', 1)[0]))
        t = open(f).read(); d = '%s/%s' % (ED, a); os.makedirs(d, exist_ok=True)
        if glob.glob(d + '/*.out'): dur('%s icinde cikti var, uzerine yazilmaz' % d)
        nc = re.sub(r"(prefix\s*=\s*')[^']*'", r"\1nc_%s'" % a, t, count=1)
        nc = re.sub(r"(outdir\s*=\s*')[^']*'", r"\1./out'", nc, count=1); nc = re.sub(r'(?im)^\s*tstress\s*=\s*\.true\.\s*,?\s*$\n?', '', nc)
        p = re.sub(r"(prefix\s*=\s*')[^']*'", r"\1paw_%s'" % a, nc, count=1)
        p = re.sub(r'ecutwfc\s*=\s*[0-9.dD]+', 'ecutwfc = 60.0', p); p = re.sub(r'ecutrho\s*=\s*[0-9.dD]+', 'ecutrho = 480.0', p)
        for e, u in PAW.items(): p, n = re.subn(r'(?im)^(\s*%s\s+[0-9.]+\s+)\S+\s*$' % e, r'\g<1>%s' % u, p); n == 1 or dur('%s tur satiri' % e)
        p = re.sub(r'(?i)(&electrons[^\n]*\n)', r"\1  mixing_beta = 0.2\n  mixing_mode = 'local-TF'\n  electron_maxstep = 300\n", p, count=1)
        if re.search(r'nspin|ONCV', p): dur('PAW girdisinde nspin/ONCV kalintisi')
        open(d + '/paw.in', 'w').write(p); open(d + '/nc.in', 'w').write(nc)
        open(d + '/proj.in', 'w').write("&PROJWFC\n  prefix='paw_%s', outdir='./out'\n  ngauss=0, degauss=0.01, DeltaE=0.02, Emin=-25.0, Emax=15.0\n  filpdos='paw_%s'\n/\n" % (a, a))
        open(d + '/elf.in', 'w').write("&INPUTPP\n  prefix='nc_%s', outdir='./out', filplot='elf.dat', plot_num=8\n/\n&PLOT\n  nfile=1, filepp(1)='elf.dat', weight(1)=1.0, iflag=3, output_format=6, fileout='%s_elf.cube'\n/\n" % (a, a))
        print('yazildi: 04_elek/%s/{paw.in, nc.in, proj.in, elf.in}  (kaynak 03_site/%s)' % (a, src))
    open(ZD + '/job_z4.sh', 'w').write(JOB); print('yazildi: job_z4.sh  (kullanim: sbatch -J znC_z4_AD job_z4.sh AD)')
JOB = '''#!/bin/bash
#SBATCH -A nparan
#SBATCH -p hamsi
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=12:00:00
#SBATCH -o slurm-%j.out
export OMP_NUM_THREADS=1
module purge; module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0
cd ''' + ED + '''/$1 || exit 1
ok(){ grep -q 'JOB DONE' $1 && ! grep -qE 'convergence NOT achieved|Error in routine' $1; }
mpirun pw.x -npool 2 -in paw.in > paw.out 2>&1 && ok paw.out && mpirun projwfc.x -in proj.in > proj.out 2>&1
ok paw.out && ok proj.out && rm -f out/paw_$1.save/wfc* out/paw_$1.wfc*        # temizlik: yalniz basariyla bitince, yalniz wfc
mpirun pw.x -npool 2 -in nc.in > nc.out 2>&1 && ok nc.out && mpirun pp.x -in elf.in > elf.out 2>&1
ok nc.out && ok elf.out && rm -f out/nc_$1.save/wfc* out/nc_$1.wfc* elf.dat
echo "JD paw $(grep -c 'JOB DONE' paw.out) proj $(grep -c 'JOB DONE' proj.out) nc $(grep -c 'JOB DONE' nc.out) elf $(grep -c 'JOB DONE' elf.out)"
'''
def kenar(d, pre):
    bs = ET.parse(glob.glob('%s/out/%s.save/data-file-schema.xml' % (d, pre))[0]).getroot().find('.//band_structure')
    ne = float(bs.find('nelec').text); nb = int(round(ne)) // 2
    E = [[float(x) * H for x in k.find('eigenvalues').text.split()] for k in bs.iter('ks_energies')]
    return ne, max(e[nb - 1] for e in E), min(e[nb] for e in E)
def lowdin(t):
    L = {}
    for m in re.finditer(r'Atom #\s*(\d+): total charge =\s*([\d.]+), s =\s*([\d.]+)', t.split('Lowdin Charges')[-1]): L[int(m.group(1))] = (float(m.group(2)), float(m.group(3)))
    return L
def oku():
    Z = {}; rows = []
    for a in YAP:
        d = '%s/%s' % (ED, a)
        if not os.path.exists(d + '/proj.out') or 'JOB DONE' not in open(d + '/proj.out').read(): print('%-4s proj yok/JD yok' % a); continue
        at = z3.yapi(a)[0]; lab = [o[1] for o in at]
        bt = [i + 1 for i, l in enumerate(lab) if l in ('BiI', 'BiII')]; bk = [i + 1 for i, l in enumerate(lab) if l == 'Bi']
        L = lowdin(open(d + '/proj.out').read())
        if len(L) != len(lab): dur('%s Lowdin atom sayisi %d != %d' % (a, len(L), len(lab)))
        ne, vbm, cbm = kenar(d, 'paw_' + a)
        if abs(ne - NEP[a]) > 1e-6: dur('%s PAW elektron %g != %d' % (a, ne, NEP[a]))
        sk = sum(L[i][1] for i in bk) / len(bk); Z[a] = [L[i][1] - sk for i in bt]
        def agir(i):
            f = glob.glob('%s/paw_%s.pdos_atm#%d(Bi)_wfc#1(s)' % (d, a, i))[0]; x = [list(map(float, l.split()[:2])) for l in open(f) if not l.startswith('#')]
            dE = x[1][0] - x[0][0]; return sum(y for e, y in x if e <= vbm) * dE, sum(y for e, y in x if cbm <= e <= cbm + 5) * dE, x
        W = {i: agir(i) for i in bt + bk}
        print('%-4s PAW gap %.3f eV | kafes Bi n_6s ort %.4f | ' % (a, cbm - vbm, sk) + ' | '.join('%s n_6s %.4f D %+.4f, 6s agirlik VBM-alti %.3f CBM-ustu(5 eV) %.3f' % (
              lab[i - 1], L[i][1], L[i][1] - sk, W[i][0], W[i][1]) for i in bt))
        kw = [W[i] for i in bk]; print('     kafes Bi 6s agirlik ort: VBM-alti %.3f CBM-ustu %.3f' % (sum(w[0] for w in kw) / len(kw), sum(w[1] for w in kw) / len(kw)))
        for j, (e, _) in enumerate(W[bt[0]][2]):
            rows.append('%s,%.3f,%s,%.5f' % (a, e - vbm, ','.join('%.5f' % W[i][2][j][1] for i in bt), sum(w[2][j][1] for w in kw) / len(kw)))
    if 'S60' in Z:
        D0 = sum(Z['S60']) / 2; print('D0 (O60 Bi_tet - kafes Bi, ort) = %+.4f' % D0)
        for a in ('V1P0', 'BB2'):
            if a in Z and abs(D0) > 1e-3: print('%-4s r = %s  (<=0.3 kafes-Bi benzeri, >=0.7 O60-Bi_tet benzeri; PDOS ayni yonu gostermeli)' % (a, ' '.join('%.2f' % (x / D0) for x in Z[a])))
        if abs(D0) <= 1e-3: print('D0 ~ 0 -> olcut UYGULANAMAZ (4a 25.11-Z4)')
    open(ZD + '/99_analiz/z4_pdos.csv', 'w').write('yapi,E_VBM_eV,BiI_s,BiII_s,kafesBi_s_ort\n' + '\n'.join(rows) + '\n'); print('yazildi: 99_analiz/z4_pdos.csv (%d satir)' % len(rows))
if __name__ == '__main__':
    {'uret': uret, 'oku': oku}.get(sys.argv[1] if len(sys.argv) > 1 else '', lambda: dur('kullanim: zn_z4.py uret|oku'))()
