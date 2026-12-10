#!/usr/bin/env python3
# zn_z6.py : YZ hakem Tur 1 paketi (secenek 1, 10.12.2026). Dizin /arf/scratch/nparan/SilenitZn, betik 99_analiz/ altinda.
#  C1  H hucresi A+B kalan 9 (AB4-AB12; 8'i eksen-disi Z1)  C2  H B+B kalan 3 (BS2-BS4)  C3  O59 tek bosluk V1Z0, V1Z1, V1P1, V1Q0
#      -> Z3 protokolu aynen: relaks k112 (forc 1e-4) -> sp k223 -> Fmax > 1e-3 ise rel_k223 (forc 1e-3) -> enerji
#  C4  O59 kafes-O taramasi: 18 yorunge (O1 12, O2 6) + referans CP0 (=P0), CQ1 (=Q1): relaks k111 (forc 1e-3) -> sp k223
#      [03_site/tarama/AD]; tarama hatasi CP0/CQ1 <-> V1P0/V1Q1 (tam protokol) farkiyla olculur
#  C5  Bader (04_elek/AD, PAW yogunlugu: pp.x plot 0 + ref plot 21) ; ILDOS (S60, V1P0: dar bos bantlar, NC scf k223 + pp.x plot 10)
#  C6  O2 molekulu (SG15, 80/90 Ry, spinli, 12 x 12.5 x 13 A kutu, Gamma) -> E(BB2) + E(O2) - E(S60)
# Kullanim:  uret | sp AD | k3 AD | devam AD | ildos AD (is betigi cagirir) | oku
import sys, os, re, glob, math, tarfile, xml.etree.ElementTree as ET
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z3 as z3, zn_z4 as z4, zn_z5 as z5
z = z3.z; ZD, SD, ED = z.ZD, z3.SD, z4.ED; RY, H = z3.RY, 27.211386
z.KM['k111'] = (1, 1, 1)
NEW = {'AB4': ['Z0', 'Q1'], 'AB5': ['Z1', 'P0'], 'AB6': ['Z1', 'Q0'], 'AB7': ['Z1', 'P1'], 'AB8': ['Z1', 'P2'], 'AB9': ['Z1', 'P3'],
       'AB10': ['Z1', 'Q1'], 'AB11': ['Z1', 'Q2'], 'AB12': ['Z1', 'Q3'], 'BS2': ['P1', 'P2'], 'BS3': ['Q0', 'Q1'], 'BS4': ['Q1', 'Q2']}
SIN = lambda v: 'B+B' if v[0][0] == v[1][0] else 'A+B'
for a, v in NEW.items(): z3.CONF[a] = (SIN(v), v)          # yorunge temsilcileri spglib (P3, 3 islem) ile dogrulandi: A+B 12 / 32 cift, B+B 4 / 12
z3.CONF['V1Z0'] = ('O59', ['Z0']); z3.CONF['V1Z1'] = ('O59', ['Z1'])
C1C3 = list(NEW) + ['V1Z0', 'V1Z1', 'V1P1', 'V1Q0']
CREP = ['O1_00', 'O1_03', 'O2_00', 'O1_06', 'O2_01', 'O1_07', 'O1_10', 'O1_13', 'O1_17', 'O1_18', 'O2_02', 'O2_03',
        'O1_23', 'O1_24', 'O1_25', 'O1_26', 'O2_07', 'O2_08']        # kur('H') sirasinda O1/O2 indeksi; O2_02 = BC1'deki C0
TAR = {'CP0': ['P0'], 'CQ1': ['Q1']}; TAR.update({'C%02d' % (i + 1): [c] for i, c in enumerate(CREP)})
for a, v in TAR.items(): z3.CONF[a] = ('O59', v)
O58H = ['BB1', 'BB2', 'BB3', 'BB4', 'BB5', 'BB6', 'BS1', 'BS2', 'BS3', 'BS4', 'AB1', 'AB2', 'AB3'] + ['AB%d' % i for i in range(4, 13)] + ['AA1', 'AA2', 'BC1']
O59H = ['V1P0', 'V1Q1', 'V1P1', 'V1Q0', 'V1Z0', 'V1Z1']
BAD, ILD = ['S60', 'V1P0', 'BB2', 'AB1', 'BS1', 'BC1'], {'S60': 2, 'V1P0': 1}
def dur(m): sys.exit('### ' + m + ' -> DUR')

_taban0 = z3.taban
def taban6(vac, cell='H'):
    """kafes O bosluklari: etiket 'O1_nn' / 'O2_nn' = z.kur(cell) sirasinda nn. O1/O2 atomu; digerleri z3.taban ile ayni"""
    if not any(v[:3] in ('O1_', 'O2_') for v in vac): return _taban0(vac, cell)
    if cell != 'H': dur('kafes O bosluklari yalniz H')
    at, cnt, keep, bul = z.kur(cell), {}, [], []
    for o in at:
        if o[1] in ('O1', 'O2'):
            k = cnt.get(o[1], 0); cnt[o[1]] = k + 1
            if '%s_%02d' % (o[1], k) in vac: bul.append('%s_%02d' % (o[1], k)); continue
        keep.append(o)
    if cnt != {'O1': 36, 'O2': 12}: dur('O1/O2 sayisi %s' % cnt)
    for v in vac:
        if v[:3] in ('O1_', 'O2_'): v in bul or dur('kafes O etiketi yok: ' + v); continue
        if sum(1 for o in keep if o[1] == v) != 1: dur('bosluk etiketi yok/tek degil: ' + v)
        keep = [o for o in keep if o[1] != v]
    rank = lambda o: (['Bi', 'BiI', 'BiII', 'Zn', 'O1', 'O2'].index(o[1]) if o[1] in ('Bi', 'BiI', 'BiII', 'Zn', 'O1', 'O2') else 6, o[1], o[2])
    return sorted(keep, key=rank), [[q * z.A_PBE for q in v] for v in z.CELLS[cell]]
z3.taban = taban6

def kontrol():
    """oz-saglama: C temsilcilerinin en yakin Bi uzakligi (O1 2.10, O2 2.26 A ideal) ve O2_02 = C0"""
    at, n = z.kur('H'), {}
    for o in at:
        if o[1] in ('O1', 'O2'): k = n.get(o[1], 0); n[o[1]] = k + 1; o.append('%s_%02d' % (o[1], k))
    for c in CREP:
        o = [x for x in at if len(x) > 3 and x[3] == c][0]
        d = min(z.mimg(o[2], b[2], z.CELLS['H'])[0] * z.A_PBE for b in at if b[0] == 'Bi')
        if abs(d - {'O1': 2.10, 'O2': 2.26}[c[:2]]) > 0.02: dur('%s en yakin Bi %.3f' % (c, d))
    c0 = [o for o in _taban0(['C0'])[0]]
    if len(c0) != 98 or [x for x in taban6(['O2_02'])[0]] != c0: dur('O2_02 != C0')

def rel_yaz(ad, d, k, forc, pre):
    T = open(z.TPL).read(); at, cv, sinif, vac, kay, dmin = z3.yapi(ad)
    t, ne, n = z.girdi(T, pre, at, cv, 'relax', 80, k)
    if ne != z3.NEL.get(sinif, 938): dur('%s elektron %d' % (ad, ne))
    if forc: t = z.setk(t, 'forc_conv_thr', forc)
    z3.girdi_yaz(d, re.sub(r'(?i)(&control)', r'\1\n  max_seconds = %d' % z3.ESEC, t, count=1))
    return sinif, vac, ne, dmin, kay

def uret():
    kontrol()
    for a in C1C3:
        s, v, ne, dm, kay = rel_yaz(a, '%s/%s' % (SD, a), 'k112', None, a)
        print('C1-3 %-5s %-4s %-6s %d e dmin %.3f %s' % (a, s, '+'.join(v), ne, dm, '; '.join(kay) or '-'))
    for a in TAR:
        s, v, ne, dm, kay = rel_yaz(a, '%s/tarama/%s' % (SD, a), 'k111', '1.0d-3', 't' + a)
        print('C4   %-5s %-6s %d e dmin %.3f %s' % (a, '+'.join(v), ne, dm, '; '.join(kay) or '-'))
    for a in BAD:
        d = '%s/%s' % (ED, a)
        if not glob.glob(d + '/out/paw_%s.save/charge-density*' % a): dur('%s PAW yogunlugu yok' % a)
        for tag, pn in (('val', 0), ('ae', 21)):
            open('%s/bader_%s.in' % (d, tag), 'w').write("&INPUTPP\n  prefix='paw_%s', outdir='./out', filplot='b_%s.dat', plot_num=%d\n/\n"
                "&PLOT\n  nfile=1, filepp(1)='b_%s.dat', weight(1)=1.0, iflag=3, output_format=6, fileout='%s_%s.cube'\n/\n" % (a, tag, pn, tag, a, tag))
        print('C5   04_elek/%s/bader_{val,ae}.in' % a)
    for a in ILD:
        d = '%s/%s/ildos' % (ED, a); os.makedirs(d, exist_ok=True)
        if glob.glob(d + '/*.out'): dur('%s icinde cikti var' % d)
        t = open('%s/%s/nc.in' % (ED, a)).read()
        open(d + '/nc.in', 'w').write(re.sub(r"(prefix\s*=\s*')[^']*'", r"\1ild_%s'" % a, t, count=1))
        print('C5   04_elek/%s/ildos/nc.in (ILDOS penceresi is icinde XML\'den yazilir)' % a)
    T = open(z.TPL).read(); opp = re.search(r'(?im)^[ \t]*O[ \t]+[0-9.]+[ \t]+(\S+)[ \t]*$', T).group(1)
    for e in (80, 90):
        d = '%s/O2/e%03d' % (SD, e)
        z3.girdi_yaz(d, O2IN % (e, z.PSD, e, 4 * e, opp))
        print('C6   03_site/O2/e%03d/run.in' % e)
    open(ZD + '/job_z6b.sh', 'w').write(JOBB); open(ZD + '/job_z6i.sh', 'w').write(JOBI); z3.yazjob()
    print('-> URETIM OK (%d relaks C1-3, %d tarama, %d Bader, %d ILDOS, 2 O2)' % (len(C1C3), len(TAR), len(BAD), len(ILD)))

O2IN = """&CONTROL
  calculation = 'relax', prefix = 'o2_e%03d', outdir = './out', pseudo_dir = '%s'
  tprnfor = .true., etot_conv_thr = 1.0d-6, forc_conv_thr = 1.0d-4
/
&SYSTEM
  ibrav = 0, nat = 2, ntyp = 1, ecutwfc = %d.0, ecutrho = %d.0
  nspin = 2, starting_magnetization(1) = 0.5, tot_magnetization = 2
  occupations = 'smearing', smearing = 'gaussian', degauss = 0.002
/
&ELECTRONS
  conv_thr = 1.0d-9, mixing_beta = 0.3
/
&IONS
  ion_dynamics = 'bfgs'
/
ATOMIC_SPECIES
  O  15.999  %s
CELL_PARAMETERS angstrom
  12.0 0.0 0.0
  0.0 12.5 0.0
  0.0 0.0 13.0
ATOMIC_POSITIONS angstrom
O  6.000  6.250  5.890
O  6.000  6.250  7.110
K_POINTS gamma
"""
HEAD = """#!/bin/bash
#SBATCH -A nparan
#SBATCH -p hamsi
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=@T@
#SBATCH -o slurm-%j.out
export OMP_NUM_THREADS=1
module purge; module load comp/oneapi/2023 lib/hdf5/1.14.3-oneapi-2023.0 apps/espresso/7.2-oneapi-2023.0
ok(){ grep -q 'JOB DONE' $1 && ! grep -qE 'convergence NOT achieved|Error in routine' $1; }
cd /arf/scratch/nparan/SilenitZn/04_elek/$1 || exit 1
"""
JOBB = HEAD.replace('@T@', '04:00:00') + """mpirun pp.x -in bader_val.in > bader_val.out 2>&1 && ok bader_val.out && mpirun pp.x -in bader_ae.in > bader_ae.out 2>&1
B=$(command -v bader || echo /arf/scratch/nparan/SilenitZn/99_analiz/bader)
ok bader_val.out && ok bader_ae.out && [ -x "$B" ] && $B ${1}_val.cube -ref ${1}_ae.cube > bader.log 2>&1 && rm -f b_val.dat b_ae.dat
echo "JD val $(grep -c 'JOB DONE' bader_val.out) ae $(grep -c 'JOB DONE' bader_ae.out) ACF $(ls ACF.dat 2>/dev/null)"
"""
JOBI = HEAD.replace('@T@', '06:00:00') + """cd ildos || exit 1
mpirun pw.x -npool 2 -in nc.in > nc.out 2>&1 && ok nc.out && python3 /arf/scratch/nparan/SilenitZn/99_analiz/zn_z6.py ildos $1 && mpirun pp.x -in ildos.in > ildos.out 2>&1
ok nc.out && ok ildos.out && rm -f out/ild_$1.save/wfc* out/ild_$1.wfc* ildos.dat          # temizlik: yalniz basariyla bitince, yalniz wfc
echo "JD nc $(grep -c 'JOB DONE' nc.out) ildos $(grep -c 'JOB DONE' ildos.out 2>/dev/null)"
"""

def bantlar(xml):
    bs = ET.parse(xml).getroot().find('.//band_structure'); ne = float(bs.find('nelec').text)
    return int(round(ne)) // 2, [[float(x) * H for x in k.find('eigenvalues').text.split()] for k in bs.iter('ks_energies')]

def ildos(a):
    d = '%s/%s/ildos' % (ED, a); nb, E = bantlar(glob.glob(d + '/out/ild_%s.save/data-file-schema.xml' % a)[0]); n = ILD[a]
    lo, hi = min(e[nb] for e in E), max(e[nb + n - 1] for e in E); vbm, nxt = max(e[nb - 1] for e in E), min(e[nb + n] for e in E)
    if not (vbm < lo - 0.1 and hi + 0.1 < nxt): dur('%s dar bant penceresi ayrik degil: VBM %.3f [%.3f, %.3f] sonraki %.3f eV' % (a, vbm, lo, hi, nxt))
    open(d + '/ildos.in', 'w').write("&INPUTPP\n  prefix='ild_%s', outdir='./out', filplot='ildos.dat', plot_num=10, emin=%.4f, emax=%.4f\n/\n"
         "&PLOT\n  nfile=1, filepp(1)='ildos.dat', weight(1)=1.0, iflag=3, output_format=6, fileout='%s_ildos.cube'\n/\n" % (a, lo - 0.05, hi + 0.05, a))
    print('%s: bantlar %d-%d, pencere %.3f..%.3f eV (VBM %.3f, sonraki bant %.3f)' % (a, nb + 1, nb + n, lo - 0.05, hi + 0.05, vbm, nxt))

def sp(a):
    if a in TAR:
        r = z3.rel_oku('tarama/' + a)
        if r is None or not (r['jd'] and r['bf']) or r['X'] is None: dur('tarama/%s relaks K1 degil' % a)
        at, cv = z3.yapi(a)[:2]
        if [x[0] for x in r['X']] != [o[0] for o in at]: dur('atom sirasi')
        t, ne, n = z.girdi(open(z.TPL).read(), 't%s_sp' % a, r['X'], cv, 'scf', 80, 'k223')
        z3.girdi_yaz('%s/tarama/%s/sp_k223' % (SD, a), t); print('yazildi: 03_site/tarama/%s/sp_k223/run.in' % a)
    elif a in C1C3: z3.sp(a, 'k223')
    else: dur('bilinmeyen: ' + a)

def ebest(a, pre=''):
    """(E Ry, durum, Fmax, X). Oncelik: rel_k223 (K1) > sp_k223 (Fmax <= 1e-3). durum: r3 | sp | k3 | sp? | rel | yok"""
    r3 = z3.r3_oku(pre + a) if not pre else None
    if r3 and not r3.get('eksik') and r3['jd'] and r3['bf']: return r3['E'], 'r3', r3['fmax'], r3['X']
    r = z3.rel_oku(pre + a)
    if r is None: return None, 'yok', None, None
    if not (r['jd'] and r['bf']): return None, 'rel', None, None
    s = z3.sp_oku(pre + a, 'k223')
    if s is None or not s['jd']: return None, 'sp?', None, r['X']
    if s['fmax'] > 1e-3 and not pre: return s['E'], 'k3', s['fmax'], r['X']
    return s['E'], 'sp', s['fmax'], r['X']

def wall(p):
    w = 0.
    for f in glob.glob(p + '/run*.out') + glob.glob(p + '/*/run*.out') + glob.glob(p + '/*/*/run*.out'):
        w += z.sn((re.findall(r'PWSCF\s*:.*CPU\s+(.*?)\s*WALL', open(f, errors='ignore').read()) or [''])[-1])
    return w / 3600

def oku():
    print('== C1-C2: O58, H hucresi (E: rel_k223 > sp_k223; BB2 referans) ==')
    e0 = ebest('BB2')[0]; mn, yeni_w = {}, 0.
    for a in O58H:
        e, st, fm, X = ebest(a); s, v = z3.CONF[a][:2]
        g = ''
        if X:
            lab = [o[1] for o in z3.yapi(a)[0]]
            g = ' | ' + ' | '.join('%s %s' % (b, ' '.join('%.2f' % q for q in z5.mesafe(X, lab.index(b), lab)[:4])) for b in ('BiI', 'BiII', 'Zn'))
        de = (e - e0) * RY * 1e3 if e is not None and st != 'k3' else float('nan')
        if de == de: mn[s] = min(mn.get(s, (9e9, '')), (de, a))
        if a in NEW: yeni_w += wall('%s/%s' % (SD, a))
        print('%-5s %-5s %-6s %-3s %9.1f meV %s%s' % (a, s, '+'.join(v), st, de, '' if fm is None else 'Fmax %.5f' % fm, g))
    print('sinif minimumlari (meV, BB2 = 0): ' + ' | '.join('%s %.0f (%s)' % (k, v[0], v[1]) for k, v in sorted(mn.items(), key=lambda x: x[1])))
    print('\n== C3: O59 tek bosluk (V1P0 referans) ==')
    e1 = ebest('V1P0')[0]
    for a in O59H:
        e, st, fm, X = ebest(a); de = (e - e1) * RY * 1e3 if e is not None and st != 'k3' else float('nan')
        if a in C1C3: yeni_w += wall('%s/%s' % (SD, a))
        print('%-5s %-6s %-3s %9.1f meV' % (a, '+'.join(z3.CONF[a][1]), st, de))
    print('\n== C4: kafes-O taramasi (relaks k111 forc 1e-3 + sp k223; CP0 referans) ==')
    et = {a: ebest(a, 'tarama/') for a in TAR}; yeni_w += wall(SD + '/tarama')
    if et['CP0'][0] is not None:
        for a, b in (('CP0', 'V1P0'), ('CQ1', 'V1Q1')):
            if et[a][0] is not None and ebest(b)[0] is not None: print('tarama hatasi %s - %s (tam): %+.1f meV' % (a, b, (et[a][0] - ebest(b)[0]) * RY * 1e3))
        bmin = min(x[0] for k, x in et.items() if k in ('CP0', 'CQ1') and x[0] is not None)
        for a in TAR:
            e, st = et[a][:2]
            de = (e - et['CP0'][0]) * RY * 1e3 if e is not None else float('nan')
            fl = ' <-- B en dusugune 0.30 eV icinde: cift hesabi gerekli' if e is not None and a not in ('CP0', 'CQ1') and (e - bmin) * RY < 0.30 else ''
            print('%-4s %-6s %-3s %9.1f meV%s' % (a, TAR[a][0], st, de, fl))
    print('\n== C5: Bader (PAW; Q = Z_val - N) ==')
    for a in BAD:
        f = '%s/%s/ACF.dat' % (ED, a)
        if not os.path.exists(f): print('%-4s ACF.dat yok' % a); continue
        lab = [o[1] for o in z3.yapi(a)[0]]; N = [float(l.split()[4]) for l in open(f) if re.match(r'\s*\d+\s', l)]
        if len(N) != len(lab): dur('%s ACF %d atom' % (a, len(N)))
        pi = open('%s/%s/paw.in' % (ED, a)).read(); pd = re.search(r"pseudo_dir\s*=\s*'([^']+)'", pi).group(1)
        zv = {e: float(re.search(r'z_valence\s*=\s*"\s*([0-9.eE+-]+)', open('%s/%s' % (pd, u), errors='ignore').read()).group(1)) for e, u in z4.PAW.items()}
        el = [o[0] for o in z3.yapi(a)[0]]; Q = [zv[e] - n for e, n in zip(el, N)]
        fw = [q for q, l in zip(Q, lab) if l == 'Bi']; oo = [q for q, e in zip(Q, el) if e == 'O']
        print('%-4s BiI %+.3f BiII %+.3f Zn %+.3f | kafes Bi ort %+.3f (%+.3f..%+.3f) | O ort %+.3f | toplam %+.4f' % (a, Q[lab.index('BiI')], Q[lab.index('BiII')],
              Q[lab.index('Zn')], sum(fw) / len(fw), min(fw), max(fw), sum(oo) / len(oo), sum(Q)))
    print('\n== C5: ILDOS ==')
    cub = []
    for a in ILD:
        d = '%s/%s/ildos' % (ED, a)
        if os.path.exists(d + '/ildos.in'): print(a + ': ' + open(d + '/ildos.in').read().split('\n')[1].strip())
        cub += glob.glob('%s/%s_ildos.cube' % (d, a))
    if cub:
        with tarfile.open(ZD + '/99_analiz/z6_ildos.tgz', 'w:gz') as tf:
            for f in cub: tf.add(f, arcname=os.path.basename(f))
        print('yazildi: 99_analiz/z6_ildos.tgz (%d cube)' % len(cub))
    print('\n== C6: O2 ==')
    for e in (80, 90):
        f = '%s/O2/e%03d/run.out' % (SD, e)
        if not os.path.exists(f): print('e%03d yok' % e); continue
        t = open(f, errors='ignore').read(); yeni_w += wall('%s/O2/e%03d' % (SD, e))
        X = re.findall(r'O\s+(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)', t.split('ATOMIC_POSITIONS')[-1])[:2]
        dd = math.dist([float(q) for q in X[0]], [float(q) for q in X[1]]) if len(X) == 2 else float('nan')
        print('e%03d JD %d bfgs %d E %.8f Ry  d(O-O) %.4f A  M %s' % (e, 'JOB DONE' in t, 'bfgs converged' in t, z.son(r'^!\s+total energy\s+=\s+(-?[\d.]+)', t), dd,
              z.son(r'total magnetization\s+=\s+(-?[\d.]+)', t)))
        if e == 80 and 'bfgs converged' in t:
            es, eb = ebest('S60')[0], ebest('BB2')[0]; eo = z.son(r'^!\s+total energy\s+=\s+(-?[\d.]+)', t)
            print('     E(BB2) + E(O2) - E(S60) = %.3f eV (80 Ry, k223; O2 duzeltmesiz)' % ((eb + eo - es) * RY))
    print('\nyeni islerin duvar suresi %.1f sa x 56 = %.0f c-saat (sacct ile teyit et)' % (yeni_w, yeni_w * 56))

if __name__ == '__main__':
    a = sys.argv[1:]
    if a == ['uret']: uret()
    elif a == ['kontrol']: kontrol(); print('kontrol OK')
    elif len(a) == 2 and a[0] == 'sp': sp(a[1])
    elif len(a) == 2 and a[0] == 'k3' and a[1] in C1C3: z3.k3(a[1])
    elif len(a) == 2 and a[0] == 'devam': z3.devam(('tarama/' if a[1] in TAR else '') + a[1])
    elif len(a) == 2 and a[0] == 'ildos' and a[1] in ILD: ildos(a[1])
    elif a == ['oku']: oku()
    else: dur('kullanim: zn_z6.py uret | kontrol | sp AD | k3 AD | devam AD | ildos S60|V1P0 | oku')
