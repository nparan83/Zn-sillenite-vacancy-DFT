#!/usr/bin/env python3
# zn_z1.py : SilenitZn Z1/Z2 - Bi38ZnO60/59/58 yapi ureteci (H: P3, T: I222) + Z2 yakinsama paketi
# Kullanim (dizin /arf/scratch/nparan/SilenitZn):  python3 99_analiz/zn_z1.py uret | oku
# Sablon: SilenitB/03_site/gaB_rel/run.in (nspin=1). Yapi: Radaev 1991 Tablo 2 (Bi,Zn), ideal konumlar.
# Yalniz standart kutuphane. Baska betikler icin: import zn_z1 as z ; z.yapi('H', ['P0','Q0'])
import sys, re, os, math, itertools
ZD = os.environ.get('SILZ', '/arf/scratch/nparan/SilenitZn')
SB = os.environ.get('SILB', '/arf/scratch/nparan/SilenitB')
TPL, PSD = SB + '/03_site/gaB_rel/run.in', SB + '/00_pseudo'
ZNPP, OPP = 'Zn_ONCV_PBE-1.0.upf', 'O_ONCV_PBE-1.0.upf'
A_PBE = 10.3625 * 10.207 / 10.184      # Fe PBE hucresi x a_exp(Zn)/a_exp(Fe) = 10.3859 A (baslangic; olcut O5)
BI, O1, XO2, XO3 = (0.17655, 0.31821, 0.01379), (0.13539, 0.25132, 0.48631), 0.18757, 0.88989
CELLS = {'H': ((1., -1., 0.), (0., 1., -1.), (.5, .5, .5)), 'T': ((1., 0., 0.), (0., 1., 0.), (.5, .5, 1.5))}
REFI = {'H': (1., 0., 0.), 'T': (.5, .5, .5)}      # Bi-I sinifinin temsilcisi (a biriminde); digeri Bi-II
DIRS = [(-1, -1, -1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)]   # M -> O(3) yonleri; 0 = H hucresinde eksen ustu
KM = {'k112': (1, 1, 2), 'k222': (2, 2, 2), 'k223': (2, 2, 3)}
VAC = {'S60': [], 'X1': ['P0', 'Q0'], 'X2': ['Z0', 'P0']}   # X1: B+B' (eksen ustu), X2: A+B (eksen ustu); ikisi de P3
JA = [('X1', 80, 'k112'), ('X2', 80, 'k112'), ('S60', 80, 'k112'), ('X1', 90, 'k112'), ('X2', 90, 'k112'),
      ('X1', 100, 'k112'), ('X2', 100, 'k112')]
JB = [('X1', 80, 'k222'), ('X2', 80, 'k222'), ('X1', 80, 'k223'), ('X2', 80, 'k223')]
ZNO = (60, 80, 90, 100, 120)   # wurtzite ZnO: Kisi & Elcombe, Acta Cryst. C45 (1989) 1867: a 3.2501, c 5.2071 A, u 0.3817
NEL = {'S60': 950, 'X1': 938, 'X2': 938}
RY = 13.605693

def dur(m): sys.exit('### ' + m + ' -> DUR')
def ad(y, e, k): return '%s_e%03d%s' % (y, e, k)

def orbit(x):
    pts = []
    for s in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)):
        w = [s[i] * x[i] for i in range(3)]
        for k in range(3):
            for c in (0., .5):
                p = tuple((w[(k + i) % 3] + c) % 1.0 for i in range(3))
                if not any(all(abs((p[i] - q[i] + .5) % 1 - .5) < 1e-6 for i in range(3)) for q in pts): pts.append(p)
    return pts

def conv():
    at = [('Bi', 'Bi', p) for p in orbit(BI)] + [('M', 'M', p) for p in orbit((0., 0., 0.))]
    at += [('O', 'O1', p) for p in orbit(O1)] + [('O', 'O2', p) for p in orbit((XO2,) * 3)] + [('O', 'O3', p) for p in orbit((XO3,) * 3)]
    n = {}
    for s, l, p in at: n[l] = n.get(l, 0) + 1
    if n != {'Bi': 24, 'M': 2, 'O1': 24, 'O2': 8, 'O3': 8}: dur('I23 yorunge sayimi %s' % n)
    return at

def inv3(m):
    (a, b, c), (d, e, f), (g, h, i) = m
    D = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    return [[(e * i - f * h) / D, (c * h - b * i) / D, (b * f - c * e) / D],
            [(f * g - d * i) / D, (a * i - c * g) / D, (c * d - a * f) / D],
            [(d * h - e * g) / D, (b * g - a * h) / D, (a * e - b * d) / D]]

def frac(c, Li): return [sum(c[i] * Li[i][j] for i in range(3)) for j in range(3)]
def cart(f, L): return [sum(f[i] * L[i][j] for i in range(3)) for j in range(3)]
def same(f, g): return all(abs((f[i] - g[i] + .5) % 1 - .5) < 1e-6 for i in range(3))

def mimg(f, g, L):
    """g -> f en kisa goruntu vektoru (a biriminde, kartezyen)"""
    d = [(f[i] - g[i] + .5) % 1 - .5 for i in range(3)]; best = None
    for n in itertools.product((-1, 0, 1), repeat=3):
        v = cart([d[i] + n[i] for i in range(3)], L); r = math.sqrt(sum(q * q for q in v))
        if best is None or r < best[0]: best = (r, v)
    return best

def kur(cell):
    """ideal Bi38ZnO60 (99 atom): [el, etiket, kesirli]; etiketler: Bi, BiI, BiII, Zn, O1, O2, Z0-3 / P0-3 / Q0-3 (O3)"""
    L = CELLS[cell]; Li = inv3(L); out = []
    for n in itertools.product(range(-3, 4), repeat=3):
        for s, l, p in conv():
            f = frac([p[i] + n[i] for i in range(3)], Li)
            f = [round(q) if abs(q - round(q)) < 1e-7 else q for q in f]
            if all(-1e-9 <= q < 1 - 1e-9 for q in f) and not any(same(f, o[2]) for o in out): out.append([s, l, [q % 1.0 for q in f]])
    if len(out) != 99: dur('superhucre atom sayisi %d' % len(out))
    Ms = [o for o in out if o[1] == 'M']
    if len(Ms) != 3: dur('M sayisi %d' % len(Ms))
    fI = frac(REFI[cell], Li)
    for o in Ms:
        o[0], o[1] = ('Zn', 'Zn') if same(o[2], [0., 0., 0.]) else (('Bi', 'BiI') if same(o[2], fI) else ('Bi', 'BiII'))
    if sorted(o[1] for o in Ms) != ['BiI', 'BiII', 'Zn']: dur('M etiketleri %s' % [o[1] for o in Ms])
    for o in out:
        if o[1] != 'O3': continue
        dd = sorted((mimg(o[2], m[2], L), m[1]) for m in Ms)
        (r, v), who = dd[0]
        if r * 10.207 > 2.0 or dd[1][0][0] * 10.207 < 3.0: dur('O3 sahipligi belirsiz')
        o[1] = {'Zn': 'Z', 'BiI': 'P', 'BiII': 'Q'}[who] + str(DIRS.index(tuple(1 if q > 0 else -1 for q in v)))
    lab = [o[1] for o in out if o[0] == 'O' and o[1][0] in 'ZPQ']
    if sorted(lab) != sorted(a + str(i) for a in 'ZPQ' for i in range(4)): dur('O3 etiketleri %s' % sorted(lab))
    return out

def yapi(cell, vac):
    at = kur(cell)
    for v in vac:
        if sum(1 for o in at if o[1] == v) != 1: dur('bosluk etiketi yok/tek degil: ' + v)
    at = [o for o in at if o[1] not in vac]
    rank = lambda o: (['Bi', 'BiI', 'BiII', 'Zn', 'O1', 'O2'].index(o[1]) if o[1] in ('Bi', 'BiI', 'BiII', 'Zn', 'O1', 'O2') else 6, o[1], o[2])
    return sorted(at, key=rank), [[q * A_PBE for q in v] for v in CELLS[cell]]

def setk(t, key, val):
    pat = r"(\b" + re.escape(key) + r"\s*=\s*)('[^']*'|[^\s,/!]+)"
    t2, n = re.subn(pat, lambda m: m.group(1) + val, t, count=1, flags=re.I)
    if n != 1: dur('sablonda anahtar yok: ' + key)
    return t2

def zval(f):
    p = os.path.join(PSD, f)
    if not os.path.exists(p): dur('pseudo yok: ' + p)
    m = re.search(r'z_valence\s*=\s*"\s*([0-9.eE+-]+)', open(p, errors='ignore').read())
    if not m: dur('z_valence okunamadi: ' + f)
    return float(m.group(1))

def girdi(T, name, at, cellv, calc, ec, k):
    """sablon (Ga, kubik) -> Zn, ibrav=0 + CELL_PARAMETERS; yapi at/cellv'den"""
    t = re.sub(r'celldm\s*\(\s*\d\s*\)\s*=\s*[-+0-9.dDeE]+[ \t]*,?', '', T, flags=re.I)
    t = re.sub(r'\bnbnd\s*=\s*\d+[ \t]*,?', '', t, flags=re.I)
    if re.search(r'celldm|CELL_PARAMETERS|nspin|magnetiz', t, re.I): dur('sablonda beklenmeyen celldm/CELL_PARAMETERS/spin')
    t, c = re.subn(r'(?im)^[ \t]*Ga[ \t]+[0-9.]+[ \t]+\S+[ \t]*$', '  Zn   65.38  ' + ZNPP, t)
    if c != 1: dur('ATOMIC_SPECIES Ga satiri %d kez bulundu' % c)
    P = ['%-3s %14.10f %14.10f %14.10f' % (o[0], o[2][0], o[2][1], o[2][2]) for o in at]
    Ls = t.splitlines()
    i = [q for q, l in enumerate(Ls) if l.strip().upper().startswith('ATOMIC_POSITIONS')]
    if len(i) != 1 or 'crystal' not in Ls[i[0]].lower(): dur('ATOMIC_POSITIONS (crystal) tek degil/yok')
    i = i[0]; j = i + 1
    while j < len(Ls) and Ls[j].split() and Ls[j].split()[0] in ('Bi', 'Ga', 'O'): j += 1
    if j - i - 1 < 60: dur('sablon konum blogu okunamadi (%d satir)' % (j - i - 1))
    t = '\n'.join(Ls[:i + 1] + P + Ls[j:]) + '\n'
    m = re.search(r'(?im)^[ \t]*K_POINTS[^\n]*automatic[^\n]*\n[ \t]*(\d+)[ \t]+(\d+)[ \t]+(\d+)[ \t]+(\d+)[ \t]+(\d+)[ \t]+(\d+)', t)
    if not m: dur('K_POINTS automatic yok')
    t = t[:m.start(1)] + '%d %d %d 0 0 0' % KM[k] + t[m.end(6):]
    for key, val in (('calculation', "'%s'" % calc), ('prefix', "'%s'" % name), ('outdir', "'./out'"), ('pseudo_dir', "'%s'" % PSD),
                     ('ecutwfc', '%d.0' % ec), ('ecutrho', '%d.0' % (4 * ec)), ('nat', str(len(at))), ('ibrav', '0')):
        t = setk(t, key, val)
    for key in ('tprnfor', 'tstress'):
        if re.search(r'\b' + key + r'\s*=', t, re.I): t = setk(t, key, '.true.')
        else: t = re.sub(r'(?i)(&control)', r'\1\n  %s = .true.\n' % key, t, count=1)
    if calc == 'scf': t = re.sub(r'(?is)&(ions|cell)\b[^/]*/[ \t]*\n?', '', t)
    elif not re.search(r'(?i)&ions', t): dur('relax icin &IONS yok')
    t = re.sub(r',[ \t]*(\n[ \t]*/)', r'\1', t)      # namelist sonunda kalan virgul
    t = t.rstrip('\n') + '\nCELL_PARAMETERS angstrom\n' + ''.join('%16.10f %16.10f %16.10f\n' % tuple(v) for v in cellv)
    if [l for l in t.splitlines() if re.search(r'\b(Ga|Fe)\b', l)]: dur('Ga/Fe kalintisi')
    sp = dict(re.findall(r'(?im)^[ \t]*(Bi|Zn|O)[ \t]+[0-9.]+[ \t]+(\S+)[ \t]*$', t))
    if set(sp) != {'Bi', 'Zn', 'O'}: dur('ATOMIC_SPECIES eksik: %s' % sp)
    n = {e: sum(1 for o in at if o[0] == e) for e in ('Bi', 'Zn', 'O')}
    ne = sum(zval(sp[e]) * n[e] for e in n)
    if abs(ne - round(ne)) > 1e-6 or int(round(ne)) % 2: dur('%s elektron sayisi %.2f cift degil' % (name, ne))
    return t, int(round(ne)), n

ZNOIN = """&CONTROL
  calculation = 'scf', prefix = '@N@', outdir = './out', pseudo_dir = '@P@', tprnfor = .true., tstress = .true.
/
&SYSTEM
  ibrav = 4, celldm(1) = @A@, celldm(3) = @C@, nat = 4, ntyp = 2, ecutwfc = @E@.0, ecutrho = @R@.0
/
&ELECTRONS
  conv_thr = 1.0d-10
/
ATOMIC_SPECIES
  Zn   65.38   @ZP@
  O    15.999  @OP@
ATOMIC_POSITIONS crystal
Zn  0.3333333333  0.6666666667  0.0000000000
Zn  0.6666666667  0.3333333333  0.5000000000
O   0.3333333333  0.6666666667  0.3817000000
O   0.6666666667  0.3333333333  0.8817000000
K_POINTS automatic
8 8 6 0 0 0
"""
HEAD = """#!/bin/bash
#SBATCH -A nparan
#SBATCH -p hamsi
#SBATCH -J @J@
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=@T@
#SBATCH -o slurm-%j.out
export OMP_NUM_THREADS=1
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
R=@Z@/01_yakinsama
for n in @N@; do
  [ -s $R/$n/run.in ] || continue
  grep -q 'JOB DONE' $R/$n/run.out 2>/dev/null && continue
  np=2; case $n in ZnO*) np=4;; esac
  ( cd $R/$n && { mpirun pw.x -npool $np -in run.in > run.out || mpirun pw.x -npool 1 -in run.in > run.out; } )
  grep -q 'JOB DONE' $R/$n/run.out && rm -rf $R/$n/out/*.save/wfc* $R/$n/out/*.wfc*
done
"""

def yaz(d, t):
    os.makedirs(d, exist_ok=True)
    if os.path.exists(d + '/run.out'): dur('run.out zaten var, uzerine yazilmaz: ' + d)
    open(d + '/run.in', 'w').write(t)

def uret():
    T = open(TPL).read()
    S = {y: yapi('H', VAC[y]) for y in VAC}
    print('a_PBE(baslangic) = %.4f A | H hucresi: a_h = %.4f, c = %.4f A' % (A_PBE, A_PBE * math.sqrt(2), A_PBE * math.sqrt(3) / 2))
    print('%-12s %4s %5s %-5s %4s %5s  %s' % ('ad', 'ecut', 'rho', 'k', 'nat', 'nelec', 'Bi/Zn/O'))
    for y, e, k in JA + JB:
        t, ne, n = girdi(T, ad(y, e, k), S[y][0], S[y][1], 'scf', e, k)
        if ne != NEL[y]: dur('%s elektron %d, beklenen %d' % (y, ne, NEL[y]))
        yaz('%s/01_yakinsama/%s' % (ZD, ad(y, e, k)), t)
        print('%-12s %4d %5d %-5s %4d %5d  %d/%d/%d' % (ad(y, e, k), e, 4 * e, k, len(S[y][0]), ne, n['Bi'], n['Zn'], n['O']))
    for e in ZNO:
        t = ZNOIN
        for a, b in (('@N@', 'ZnO_e%03d' % e), ('@P@', PSD), ('@A@', '%.8f' % (3.2501 / 0.529177210903)), ('@C@', '%.8f' % (5.2071 / 3.2501)),
                     ('@E@', str(e)), ('@R@', str(4 * e)), ('@ZP@', ZNPP), ('@OP@', OPP)): t = t.replace(a, b)
        if zval(ZNPP) != 20 or zval(OPP) != 6: dur('ZnO pseudo z_valence beklenen degil')
        yaz('%s/01_yakinsama/ZnO_e%03d' % (ZD, e), t)
    for f, J, tm, lst in (('job_z2a.sh', 'znC_z2a', '04:00:00', [ad(*x) for x in JA] + ['ZnO_e%03d' % e for e in ZNO]),
                          ('job_z2b.sh', 'znC_z2b', '06:00:00', [ad(*x) for x in JB])):
        open(ZD + '/' + f, 'w').write(HEAD.replace('@J@', J).replace('@T@', tm).replace('@Z@', ZD).replace('@N@', ' '.join(lst)))
    print('yazildi: 01_yakinsama/ (%d superhucre scf + %d ZnO scf), job_z2a.sh, job_z2b.sh  -> URETIM OK' % (len(JA + JB), len(ZNO)))

def son(p, t, f=float):
    m = re.findall(p, t, re.M)
    return f(m[-1]) if m else float('nan')

def sn(w):
    s = 0.
    for v, u in re.findall(r'([\d.]+)\s*([dhms])', w): s += float(v) * {'d': 86400, 'h': 3600, 'm': 60, 's': 1}[u]
    return s

def oku1(n):
    f = '%s/01_yakinsama/%s/run.out' % (ZD, n)
    if not os.path.exists(f): return None
    t = open(f, errors='ignore').read()
    nat = son(r'number of atoms/cell\s*=\s*(\d+)', t)
    return dict(jd=int('JOB DONE' in t), E=son(r'^!\s+total energy\s+=\s+(-?[\d.]+)', t), P=son(r'P=\s*(-?[\d.]+)', t),
                F=son(r'Total force =\s+([\d.]+)', t), nit=son(r'convergence has been achieved in\s+(\d+)', t),
                nk=son(r'number of k points=\s*(\d+)', t), nsym=(1 if 'No symmetry found' in t else son(r'(\d+)\s+Sym\.\s*Ops\.', t)),
                nel=son(r'number of electrons\s*=\s*([\d.]+)', t), nat=nat,
                w=sn((re.findall(r'PWSCF\s*:.*CPU\s+(.*?)\s*WALL', t) or [''])[-1]))

def ok(r): return r is not None and r['jd'] and r['E'] == r['E']
def kar(x, lim): return 'EKSIK' if x != x else ('GECTI' if abs(x) <= lim else 'KALDI')

def oku():
    names = [ad(*x) for x in JA + JB] + ['ZnO_e%03d' % e for e in ZNO]
    R = {n: oku1(n) for n in names}; tw = 0.
    print('%-12s %2s %17s %8s %9s %4s %3s %4s %5s %4s %8s' % ('ad', 'JD', 'E(Ry)', 'P(kbar)', 'F(Ry/b)', 'nit', 'nk', 'nsym', 'nelec', 'nat', 'wall(dk)'))
    for n in names:
        r = R[n]
        if r is None: print('%-12s YOK' % n); continue
        tw += r['w']
        print('%-12s %2d %17.8f %8.2f %9.5f %4.0f %3.0f %4.0f %5.0f %4.0f %8.1f%s' % (n, r['jd'], r['E'], r['P'], r['F'], r['nit'], r['nk'], r['nsym'],
              r['nel'], r['nat'], r['w'] / 60, '' if ok(r) else '   <-- KULLANMA (K1)'))
    print('toplam wall %.2f sa x 56 = %.1f c-saat (sacct ile teyit et)' % (tw / 3600, tw / 3600 * 56))
    for y in ('S60', 'X1', 'X2'):
        for x in JA + JB:
            r = R[ad(*x)]
            if x[0] == y and ok(r) and (r['nel'] != NEL[y] or r['nsym'] != 3): print('### UYARI %s: nelec %.0f (beklenen %d), nsym %.0f (beklenen 3 = P3)' % (ad(*x), r['nel'], NEL[y], r['nsym']))
    def dE(e, k):
        a, b = R.get(ad('X2', e, k)), R.get(ad('X1', e, k))
        return (a['E'] - b['E']) * RY if ok(a) and ok(b) else float('nan')
    d = {e: dE(e, 'k112') for e in (80, 90, 100)}
    print('O1 kesme: dE(X2-X1) = %+.4f (80) %+.4f (90) %+.4f (100) eV | |80-100| = %.1f meV -> %s (olcut 5 meV) | |90-100| = %.1f meV -> %s'
          % (d[80], d[90], d[100], abs(d[80] - d[100]) * 1e3, kar((d[80] - d[100]) * 1e3, 5), abs(d[90] - d[100]) * 1e3, kar((d[90] - d[100]) * 1e3, 5)))
    for y in ('X1', 'X2'):
        p = {e: (R[ad(y, e, 'k112')]['P'] if ok(R[ad(y, e, 'k112')]) else float('nan')) for e in (80, 90, 100)}
        print('O2 basinc %s: P = %.2f (80) %.2f (90) %.2f (100) kbar | |80-100| = %.2f -> %s (olcut 1 kbar) | |90-100| = %.2f -> %s'
              % (y, p[80], p[90], p[100], abs(p[80] - p[100]), kar(p[80] - p[100], 1), abs(p[90] - p[100]), kar(p[90] - p[100], 1)))
    for k1, k2 in (('k112', 'k222'), ('k222', 'k223')):
        a, b = R.get(ad('X1', 80, k1)), R.get(ad('X1', 80, k2))
        de = (a['E'] - b['E']) * RY * 1e3 / 97 if ok(a) and ok(b) else float('nan')
        dd = (dE(80, k1) - dE(80, k2)) * 1e3
        print('O3 k %s -> %s: dE/atom(X1) = %+.3f meV -> %s (olcut 0.5) | d[dE(X2-X1)] = %+.1f meV -> %s (olcut 5) | dE(X2-X1) = %+.4f / %+.4f eV'
              % (k1, k2, de, kar(de, .5), dd, kar(dd, 5), dE(80, k1), dE(80, k2)))
    z = {e: R['ZnO_e%03d' % e] for e in ZNO}
    if ok(z[120]):
        print('O4 ZnO: ' + ' | '.join('e%d %+.3f meV/atom %s' % (e, (z[e]['E'] - z[120]['E']) * RY * 1e3 / 4, kar((z[e]['E'] - z[120]['E']) * RY * 1e3 / 4, 1))
                                     for e in ZNO[:-1] if ok(z[e])) + ' (ref e120; olcut 1 meV/atom)')
        print('   ZnO P(kbar): ' + ' '.join('e%d %.2f' % (e, z[e]['P']) for e in ZNO if ok(z[e])))
    else: print('O4 ZnO: e120 yok/JD yok')
    print('not: X1/X2 RELAKSSIZ ideal konumlar (yalniz yakinsama testi); dE(X2-X1) fiziksel sonuc DEGIL (K5).')

if __name__ == '__main__':
    if len(sys.argv) != 2 or sys.argv[1] not in ('uret', 'oku'): dur('kullanim: zn_z1.py uret | oku')
    uret() if sys.argv[1] == 'uret' else oku()
