#!/usr/bin/env python3
# zn_z3.py : SilenitZn Z3 - konfigurasyon relakslari (H hucresi) + E-agi tek-noktalari + analiz
# Kullanim (dizin /arf/scratch/nparan/SilenitZn):
#   python3 99_analiz/zn_z3.py uret AD [AD ...]      -> 03_site/AD/run.in (relax, k112, 80 Ry)
#   python3 99_analiz/zn_z3.py devam AD              -> zaman siniri sonrasi son konumlardan yeni run.in (eski run.out -> run_N.out)
#   python3 99_analiz/zn_z3.py sp AD [k223|k224|k333] [ecut] -> 03_site/AD/sp_kXXX[_eEEE]/run.in (relakse geometride scf)
#   python3 99_analiz/zn_z3.py k3 AD [AD ...]       -> 03_site/AD/rel_k223/run.in (O3b'de kalanlar: k223 relaks devami, forc 1e-3)
#   python3 99_analiz/zn_z3.py oku                   -> tablo, Delta E (sp_k223), O3b kuvvet, O7 geometri
import sys, os, re, math, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import zn_z1 as z
SD = z.ZD + '/03_site'
z.KM.update({'k224': (2, 2, 4), 'k333': (3, 3, 3), 'k334': (3, 3, 4), 'k221': (2, 2, 1), 'k332': (3, 3, 2), 'k442': (4, 4, 2)})
RK = {'H': 'k112', 'T': 'k221'}     # relaks aglari (T: 21.11 kurali, k yogunlugu H k112'ye esdeger; S60T olcumuyle teyit)
EK = {'H': 'k223', 'T': 'k332'}     # enerji aglari (T: 21.11 kurali; tk olcumu k332->k442 ve k332->k333 <= 5 meV ister)
RY, AEXP = 13.605693, 10.207
SC = AEXP / z.A_PBE                      # olcek a_exp/a_PBE
XM = 0.020                               # Radaev 1991 Tablo 2: x(Bi_M) = -0.020 -> M'den bosluga dogru 0.020 a (her kubik eksende)
RELK, ESEC = 'k112', 124200              # relaks agi (O3b, 13.11 karari); max_seconds = 34.5 sa (is siniri 36 sa)
CONF = {  # ad: (sinif, bosluk etiketleri)  -- etiketler zn_z1.kur(); B+B' 6 temsilci spglib ile secildi (13.11)
    'S60': ('O60', []),
    'BB1': ("B+B'", ['P0', 'Q0']), 'BB2': ("B+B'", ['P0', 'Q1']), 'BB3': ("B+B'", ['P1', 'Q0']),
    'BB4': ("B+B'", ['P1', 'Q1']), 'BB5': ("B+B'", ['P1', 'Q2']), 'BB6': ("B+B'", ['P1', 'Q3']),
    'BS1': ('B+B', ['P0', 'P1']), 'AB1': ('A+B', ['Z0', 'P0']),
    'BC1': ('B+C', ['P0', 'C0']),   # C0 = Bi-II'nin +[111] eksenindeki O(2) komsusu (3.37 A; Q0'a trans); P3 korunur (16.11 kurali)
    'AA1': ('A+A', ['Z0', 'Z1']), 'AA2': ('A+A', ['Z1', 'Z2']),   # 19.11: H'deki iki esdegersiz A+A (her biri cokluk 3, P1)
    'AB2': ('A+B', ['Z0', 'Q0']), 'AB3': ('A+B', ['Z0', 'P1']),   # 19.11: ek A+B (AB2: ikinci P3 A+B; AB3: BB2 deseni, Zn eksen ustu + Bi eksen disi)
    # T hucresi (O9; 21.11): O60 I222; B+B' alti yorunge temsilcisi (spglib), A+B: H'deki en dusuk iki A+B'nin etiket cifti
    'S60T': ('O60', [], 'T'),
    'BT1': ("B+B'", ['P0', 'Q0'], 'T'), 'BT2': ("B+B'", ['P0', 'Q1'], 'T'), 'BT3': ("B+B'", ['P0', 'Q2'], 'T'),
    'BT4': ("B+B'", ['P0', 'Q3'], 'T'), 'BT5': ("B+B'", ['P2', 'Q0'], 'T'), 'BT6': ("B+B'", ['P2', 'Q1'], 'T'),
    'AT1': ('A+B', ['Z0', 'P0'], 'T'), 'AT2': ('A+B', ['Z0', 'P1'], 'T'),
    'V1P0': ('O59', ['P0']), 'V1P1': ('O59', ['P1']), 'V1Q0': ('O59', ['Q0']), 'V1Q1': ('O59', ['Q1']),
}
NEL = {'O60': 950, 'O59': 944}
SHIFT = {'P': 'BiI', 'Q': 'BiII'}

def dur(m): sys.exit('### ' + m + ' -> DUR')
def hc(ad): return CONF[ad.split('/')[0]][2] if len(CONF.get(ad.split('/')[0], ())) > 2 else 'H'

def taban(vac, cell='H'):
    """ideal konumlar - bosluklar (kaydirmasiz). 'C0': Bi-II'den +(1,1,1) yonundeki O(2) (eksen ustu, ~3.37 A)"""
    at, cv = z.yapi(cell, [v for v in vac if v != 'C0'])
    if 'C0' in vac and cell != 'H': dur('C0 yalniz H')
    if 'C0' in vac:
        b = [o for o in at if o[1] == 'BiII'][0]; c = []
        for o in at:
            if o[1] != 'O2': continue
            r, v = z.mimg(o[2], b[2], z.CELLS['H'])
            if 3.2 < r * z.A_PBE < 3.5 and min(v) > 0 and max(v) - min(v) < 1e-6: c.append(o)
        if len(c) != 1: dur('C0 bulunamadi / tek degil (%d)' % len(c))
        at = [o for o in at if o is not c[0]]
    return at, cv

def yapi(ad):
    """ideal Radaev konumlari - bosluklar; tek O(3)'unu kaybeden Bi_tet bosluga dogru XM*a kaydirilir"""
    if ad not in CONF: dur('bilinmeyen konfigurasyon: %s (CONF: %s)' % (ad, ' '.join(CONF)))
    sinif, vac = CONF[ad][:2]; cell = hc(ad)
    at, cv = taban(vac, cell)
    Li = z.inv3(z.CELLS[cell])
    kay = []
    for c, bl in SHIFT.items():
        mis = [v for v in vac if v[0] == c]
        if len(mis) != 1: continue
        d = z.DIRS[int(mis[0][1])]
        df = z.frac([XM * q for q in d], Li)
        b = [o for o in at if o[1] == bl]
        if len(b) != 1: dur('%s bulunamadi' % bl)
        b[0][2] = [(b[0][2][i] + df[i]) % 1.0 for i in range(3)]
        kay.append('%s->%s %.3f A' % (bl, mis[0], XM * math.sqrt(3) * z.A_PBE))
    L = z.CELLS[cell]; dmin = 9.
    for i in range(len(at)):
        for j in range(i):
            dmin = min(dmin, z.mimg(at[i][2], at[j][2], L)[0] * z.A_PBE)
    if dmin < 1.8: dur('%s: en kisa atomlar arasi uzaklik %.3f A' % (ad, dmin))
    return at, cv, sinif, vac, kay, dmin

JOB = """#!/bin/bash
#SBATCH -A nparan
#SBATCH -p hamsi
#SBATCH -N 1
#SBATCH -n 56
#SBATCH --time=1-12:00:00
#SBATCH -o slurm-%j.out
export OMP_NUM_THREADS=1
module purge
module load comp/oneapi/2023
module load lib/hdf5/1.14.3-oneapi-2023.0
module load apps/espresso/7.2-oneapi-2023.0
cd @S@/$1 || exit 1
[ -s run.out ] && { echo "### run.out zaten var -> DUR"; exit 1; }
mpirun pw.x -npool ${2:-2} -in run.in > run.out
grep -q 'JOB DONE' run.out && grep -q 'bfgs converged\\|End of self-consistent' run.out && rm -rf out/*.save/wfc* out/*.wfc*
"""

def yazjob():
    f = z.ZD + '/job_z3.sh'
    if not os.path.exists(f): open(f, 'w').write(JOB.replace('@S@', SD))

def girdi_yaz(d, t):
    os.makedirs(d, exist_ok=True)
    if os.path.exists(d + '/run.out'): dur('run.out zaten var, uzerine yazilmaz: ' + d)
    open(d + '/run.in', 'w').write(t)

def uret(adlar):
    T = open(z.TPL).read()
    print('%-5s %-5s %-8s %4s %5s %6s  %s' % ('ad', 'sinif', 'bosluk', 'nat', 'nelec', 'dmin', 'Bi_tet kaydirma'))
    for ad in adlar:
        at, cv, sinif, vac, kay, dmin = yapi(ad)
        t, ne, n = z.girdi(T, ad, at, cv, 'relax', 80, RK[hc(ad)])
        if ne != NEL.get(sinif, 938): dur('%s elektron %d' % (ad, ne))
        t = re.sub(r'(?i)(&control)', r'\1\n  max_seconds = %d' % ESEC, t, count=1)
        girdi_yaz('%s/%s' % (SD, ad), t)
        print('%-5s %-5s %-8s %4d %5d %6.3f  %s' % (ad, sinif, '+'.join(vac) or '-', len(at), ne, dmin, '; '.join(kay) or '-'))
    yazjob()
    print('yazildi: 03_site/{%s}/run.in, job_z3.sh  -> URETIM OK' % ','.join(adlar))

def son_konum(t, nat):
    k = t.rfind('ATOMIC_POSITIONS')
    if k < 0: return None
    X = []
    for l in t[k:].splitlines()[1:]:
        w = l.split()
        if len(w) < 4 or w[0] not in ('Bi', 'Zn', 'O'): break
        X.append([w[0], None, [float(q) for q in w[1:4]]])
    return X if len(X) == nat else None

def konum_degistir(t, X):
    L = t.splitlines(); i = [q for q, l in enumerate(L) if l.strip().upper().startswith('ATOMIC_POSITIONS')]
    if len(i) != 1: dur('run.in ATOMIC_POSITIONS tek degil')
    i = i[0]; j = i + 1
    while j < len(L) and L[j].split() and L[j].split()[0] in ('Bi', 'Zn', 'O'): j += 1
    if j - i - 1 != len(X): dur('konum blogu %d satir, yeni %d' % (j - i - 1, len(X)))
    return '\n'.join(L[:i + 1] + ['%-3s %14.10f %14.10f %14.10f' % (x[0], *x[2]) for x in X] + L[j:]) + '\n'

def nat_in(t): return int(re.search(r'\bnat\s*=\s*(\d+)', t).group(1))

def devam(ad):
    d = '%s/%s' % (SD, ad); f = d + '/run.out'
    if not os.path.exists(f): dur('run.out yok: ' + f)
    t = open(f, errors='ignore').read()
    if 'bfgs converged' in t: dur('zaten yakinsamis: ' + ad)
    tin = open(d + '/run.in').read(); X = son_konum(t, nat_in(tin))
    if X is None: dur('run.out icinde tam ATOMIC_POSITIONS yok (ilk adimda mi kesildi?)')
    n = 1
    while os.path.exists('%s/run_%d.out' % (d, n)): n += 1
    os.rename(f, '%s/run_%d.out' % (d, n))
    open(d + '/run.in', 'w').write(konum_degistir(tin, X))
    print('%s: run.out -> run_%d.out; run.in son konumlarla guncellendi (%d adim tamamlanmisti)' % (ad, n, len(re.findall(r'^!', t, re.M))))

def sp(ad, k, e=80):
    if k not in z.KM: dur('ag ' + k)
    tag = k if e == 80 else '%s_e%03d' % (k, e)
    d = '%s/%s' % (SD, ad); r = rel_oku(ad)
    if r is None or not (r['jd'] and r['bf']): dur('%s relaks K1 degil (JOB DONE + bfgs converged gerekli)' % ad)
    T = open(z.TPL).read(); at, cv, sinif, vac, kay, dmin = yapi(ad.split('/')[0])
    if [x[0] for x in r['X']] != [o[0] for o in at]: dur('atom sirasi uyusmuyor')
    t, ne, n = z.girdi(T, '%s_sp%s' % (ad.replace('/rel_k223', '_r3'), tag), r['X'], cv, 'scf', e, k)
    girdi_yaz('%s/sp_%s' % (d, tag), t)
    print('yazildi: 03_site/%s/sp_%s/run.in (scf, %s, %d Ry, %d e)' % (ad, tag, k, e, ne))
    yazjob()

def rel_oku(ad):
    d = '%s/%s' % (SD, ad); f = d + '/run.out'
    if not os.path.exists(f): return None
    t = open(f, errors='ignore').read(); tin = open(d + '/run.in').read()
    eski = sorted(glob.glob(d + '/run_*.out'))
    ns = len(re.findall(r'^!', t, re.M)) + sum(len(re.findall(r'^!', open(e, errors='ignore').read(), re.M)) for e in eski)
    w = z.sn((re.findall(r'PWSCF\s*:.*CPU\s+(.*?)\s*WALL', t) or [''])[-1])
    for e in eski: w += z.sn((re.findall(r'PWSCF\s*:.*CPU\s+(.*?)\s*WALL', open(e, errors='ignore').read()) or [''])[-1])
    return dict(jd=int('JOB DONE' in t), bf=int('bfgs converged' in t), E=z.son(r'^!\s+total energy\s+=\s+(-?[\d.]+)', t),
                P=z.son(r'P=\s*(-?[\d.]+)', t), F=z.son(r'Total force =\s+([\d.]+)', t), ns=ns, nparca=len(eski) + 1, w=w,
                X=son_konum(t, nat_in(tin)) if 'bfgs converged' in t else None)

def kuvvet(t):
    """SON 'Forces acting on atoms' basligindan sonraki ILK kesintisiz 'atom N type T force =' blogu (toplam kuvvetler; katki bloklari disarida).
    Oz-saglama: satir sayisi = nat ve sqrt(sum F^2) = QE 'Total force' (son)."""
    F = []
    i = t.rfind('Forces acting on atoms')
    if i >= 0:
        for l in t[i:].splitlines()[1:]:
            m = re.match(r'\s*atom\s+\d+\s+type\s+\d+\s+force\s*=\s*(\S+)\s+(\S+)\s+(\S+)\s*$', l)
            if m: F.append([float(q) for q in m.groups()])
            elif F: break
    nat = z.son(r'number of atoms/cell\s*=\s*(\d+)', t); ftot = z.son(r'Total force =\s+([\d.]+)', t)
    rms = math.sqrt(sum(q * q for f in F for q in f)) if F else float('nan')
    fchk = bool(F) and len(F) == nat and abs(rms - ftot) <= max(2e-6, 1e-3 * ftot)
    return F, ftot, fchk, rms, [abs(q) for f in F for q in f]

def r3_oku(ad):
    """k223 devam relaksi (03_site/AD/rel_k223). None: dizin yok. Enerji = son scf (k223, 80 Ry)."""
    d = '%s/%s/rel_k223' % (SD, ad)
    if not os.path.isdir(d): return None
    r = rel_oku(ad + '/rel_k223')
    if r is None: return dict(jd=0, bf=0, eksik=1)
    t = open(d + '/run.out', errors='ignore').read()
    F, ftot, fchk, rms, fx = kuvvet(t)
    r.update(ftot=ftot, fchk=fchk, nF=len(F), rms=rms, fmax=max(fx) if fx else float('nan'), nk=z.son(r'number of k points=\s*(\d+)', t), eksik=0)
    return r

def k3(ad):
    """O3b'de kalan yapi: k112 relaks sonu konumlardan k223 relaks devami, forc_conv_thr = 1e-3 (O3b esigi; 4a 18.11)"""
    r = rel_oku(ad)
    if r is None or not (r['jd'] and r['bf']): dur('%s k112 relaks K1 degil' % ad)
    T = open(z.TPL).read(); at, cv, sinif, vac, kay, dmin = yapi(ad)
    if [x[0] for x in r['X']] != [o[0] for o in at]: dur('atom sirasi uyusmuyor')
    t, ne, n = z.girdi(T, '%s_r223' % ad, r['X'], cv, 'relax', 80, EK[hc(ad)])
    if ne != NEL.get(sinif, 938): dur('%s elektron %d' % (ad, ne))
    t = z.setk(t, 'forc_conv_thr', '1.0d-3')
    t = re.sub(r'(?i)(&control)', r'\1\n  max_seconds = %d' % ESEC, t, count=1)
    girdi_yaz('%s/%s/rel_k223' % (SD, ad), t)
    print('yazildi: 03_site/%s/rel_k223/run.in (relax, %s, 80 Ry, forc_conv_thr 1e-3, %d e)' % (ad, EK[hc(ad)], ne))
    yazjob()

def aexp(ad):
    """4a 19.11: AD'nin k223 devam (yoksa k112) son kesirli konumlari, kubik hucre a = 10.207 A (Radaev), PBE; relax k223, forc 1e-3 -> 03_site/AD/rel_aexp"""
    r = r3_oku(ad); src = 'rel_k223'
    if r is None or r.get('eksik') or not (r['jd'] and r['bf']): r = rel_oku(ad); src = 'k112'
    if r is None or not (r['jd'] and r['bf']) or r.get('X') is None: dur('%s K1 relaks yok' % ad)
    T = open(z.TPL).read(); at, cv, sinif, vac, kay, dmin = yapi(ad)
    cv = [[q * AEXP / z.A_PBE for q in v] for v in cv]
    t, ne, n = z.girdi(T, '%s_aexp' % ad, r['X'], cv, 'relax', 80, 'k223')
    t = z.setk(t, 'forc_conv_thr', '1.0d-3')
    t = re.sub(r'(?i)(&control)', r'\1\n  max_seconds = %d' % ESEC, t, count=1)
    girdi_yaz('%s/%s/rel_aexp' % (SD, ad), t)
    print('yazildi: 03_site/%s/rel_aexp/run.in (relax, k223, a = %.3f A, kaynak %s, %d e)' % (ad, AEXP, src, ne))
    yazjob()

TKM = ('k221', 'k332', 'k333', 'k442')
def tk():
    """O9 adim 1: ideal S60T (99 atom, kaydirmasiz) scf, dort agda -> 03_site/S60T/ideal_kXXX"""
    T = open(z.TPL).read(); at, cv = taban([], 'T')
    for k in TKM:
        t, ne, n = z.girdi(T, 'S60T_i%s' % k, at, cv, 'scf', 80, k)
        if ne != 950: dur('S60T elektron %d' % ne)
        girdi_yaz('%s/S60T/ideal_%s' % (SD, k), t)
    print('yazildi: 03_site/S60T/ideal_{%s}/run.in (scf, 80 Ry, 99 atom, 950 e)' % ','.join(TKM)); yazjob()

def tk_oku():
    E = {k: None for k in TKM}
    for k in TKM:
        f = '%s/S60T/ideal_%s/run.out' % (SD, k)
        if not os.path.exists(f): continue
        t = open(f, errors='ignore').read()
        E[k] = (int('JOB DONE' in t), z.son(r'^!\s+total energy\s+=\s+(-?[\d.]+)', t), z.son(r'number of k points=\s*(\d+)', t),
                z.sn((re.findall(r'PWSCF\s*:.*CPU\s+(.*?)\s*WALL', t) or [''])[-1]), z.son(r'(\d+)\s+Sym\.\s*Ops\.', t))
    if not any(E.values()): return
    print('O9 adim 1 (ideal S60T, 80 Ry): ' + ' | '.join('%s JD %d nk %.0f nsym %.0f %.1f dk E %.8f' % (k, *[E[k][i] for i in (0, 2, 4)], E[k][3] / 60, E[k][1]) for k in TKM if E[k]))
    for a, b in (('k221', 'k332'), ('k332', 'k442'), ('k332', 'k333')):
        if E[a] and E[b] and E[a][0] and E[b][0]:
            d = (E[b][1] - E[a][1]) * RY * 1e3; print('   %s -> %s: %+.1f meV/hucre %s' % (a, b, d, '(bilgi)' if a == 'k221' else z.kar(d, 5)))

def sp_oku(ad, k):
    f = '%s/%s/sp_%s/run.out' % (SD, ad, k)
    if not os.path.exists(f): return None
    t = open(f, errors='ignore').read()
    F, ftot, fchk, rms, fx = kuvvet(t)
    m = list(re.finditer(r'total\s+stress.*\n(.*)\n(.*)\n(.*)\n', t))
    st = [[float(x) for x in m[-1].group(i).split()[3:6]] for i in (1, 2, 3)] if m else None
    return dict(jd=int('JOB DONE' in t), st=st, ftot=ftot, fchk=fchk, nF=len(F), rms=rms, E=z.son(r'^!\s+total energy\s+=\s+(-?[\d.]+)', t), P=z.son(r'P=\s*(-?[\d.]+)', t),
                fmax=max(fx) if fx else float('nan'), nk=z.son(r'number of k points=\s*(\d+)', t),
                w=z.sn((re.findall(r'PWSCF\s*:.*CPU\s+(.*?)\s*WALL', t) or [''])[-1]))

def geo(ad, X, a=None):
    """O7: ideal orgu (birincil: 36 kafes Bi ortalama yer degistirmesi sifirlanir; ikincil: Zn'ye gore). Kartezyen, A."""
    at0, cv, sinif, vac, kay, dmin = yapi(ad)
    cell = hc(ad); ideal, _ = taban(vac, cell)   # kaydirmasiz ideal konumlar, ayni sira
    a = a or z.A_PBE
    L = [[q * a for q in v] for v in z.CELLS[cell]]
    def dv(i):
        df = [((X[i][2][c] - ideal[i][2][c]) + .5) % 1 - .5 for c in range(3)]
        return z.cart(df, L)
    lab = [o[1] for o in ideal]
    kaf = [i for i, l in enumerate(lab) if l == 'Bi']
    if len(kaf) != 36: dur('kafes Bi sayisi %d' % len(kaf))
    ort = [sum(dv(i)[c] for i in kaf) / 36 for c in range(3)]
    zi = lab.index('Zn'); zn = dv(zi)
    out = {}
    for ref, o in (('bir', ort), ('iki', zn)):
        s = []
        for c, bl in SHIFT.items():
            mis = [v for v in vac if v[0] == c]
            if len(mis) != 1: continue
            u = [q / math.sqrt(3) for q in z.DIRS[int(mis[0][1])]]
            b = dv(lab.index(bl)); s.append(sum((b[q] - o[q]) * u[q] for q in range(3)))
        r = []
        for i, l in enumerate(lab):
            if re.fullmatch(r'[ZPQ][0-3]', l):
                mi = lab.index({'Z': 'Zn', 'P': 'BiI', 'Q': 'BiII'}[l[0]])
                p = [ideal[mi][2][c] for c in range(3)]            # ideal 2a konumu (kesirli)
                df = [((X[i][2][c] - p[c]) + .5) % 1 - .5 for c in range(3)]
                v = z.cart(df, L); r.append(math.sqrt(sum((v[q] - o[q]) ** 2 for q in range(3))))
        out[ref] = (s, r)
    zno = sorted(z.mimg(X[zi][2], X[i][2], z.CELLS[cell])[0] * a for i in range(len(X)) if X[i][0] == 'O')[:5]
    yer = {}
    for bl in ('BiI', 'BiII'):
        bi = lab.index(bl)
        V = sorted(([q * a for q in z.mimg(X[i][2], X[bi][2], z.CELLS[cell])[1]] for i in range(len(X)) if X[i][0] == 'O'),
                   key=lambda v: sum(q * q for q in v))
        ds = [math.sqrt(sum(q * q for q in v)) for v in V[:5]]
        a3 = [math.degrees(math.acos(sum(V[i][q] * V[j][q] for q in range(3)) / ds[i] / ds[j])) for i, j in ((0, 1), (0, 2), (1, 2))]
        u = [V[1][q] - V[0][q] for q in range(3)]; w = [V[2][q] - V[0][q] for q in range(3)]
        nrm = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]
        h = abs(sum(V[0][q] * nrm[q] for q in range(3))) / math.sqrt(sum(q * q for q in nrm))
        yer[bl] = (ds, sum(a3) / 3, h)
    zd = [zn[q] - ort[q] for q in range(3)]
    mz = [v for v in vac if v[0] == 'Z']
    zp = sum(zd[q] * z.DIRS[int(mz[0][1])][q] / math.sqrt(3) for q in range(3)) if len(mz) == 1 else float('nan')
    return out, zno, yer, (math.sqrt(sum(q * q for q in zd)), zp)

def ozdeger(S):
    """3x3 simetrik tensorun ozdegerleri (Jacobi; numpy gerekmez), artan sirada"""
    A = [[(S[i][j] + S[j][i]) / 2 for j in range(3)] for i in range(3)]
    for _ in range(50):
        p, q = max(((i, j) for i in range(3) for j in range(i + 1, 3)), key=lambda x: abs(A[x[0]][x[1]]))
        if abs(A[p][q]) < 1e-12: break
        th = 0.5 * math.atan2(2 * A[p][q], A[q][q] - A[p][p]); c, s_ = math.cos(th), math.sin(th)
        for k in range(3):
            akp, akq = A[k][p], A[k][q]; A[k][p], A[k][q] = c * akp - s_ * akq, s_ * akp + c * akq
        for k in range(3):
            apk, aqk = A[p][k], A[q][k]; A[p][k], A[q][k] = c * apk - s_ * aqk, s_ * apk + c * aqk
    return sorted(A[i][i] for i in range(3))

def oku():
    ads = [a for a in CONF if os.path.isdir('%s/%s' % (SD, a))]
    if not ads: dur('03_site altinda konfigurasyon yok')
    print('%-5s %-5s %-6s %2s %2s %4s %3s %17s %7s %8s %7s | %-17s %8s %3s %7s' % ('ad', 'sinif', 'bosluk', 'JD', 'BF', 'adim', 'pr', 'E_rel(Ry)', 'P', 'F', 'sa',
          'E_sp_k223(Ry)', 'Fmax', 'nk', 'sp_dk'))
    R, S, tw = {}, {}, 0.
    for a in ads:
        r = rel_oku(a); s = sp_oku(a, EK[hc(a)]); R[a], S[a] = r, s
        if r is None: print('%-5s calismadi' % a); continue
        tw += r['w'] + (s['w'] if s else 0)
        ss = '%17.8f %8.5f %3.0f %7.1f Ftot %.5f%s%s' % (s['E'], s['fmax'], s['nk'], s['w'] / 60, s['ftot'], '' if s['fchk'] else ' FCHK!', '' if s['jd'] else ' JD0') if s else '-'
        print('%-5s %-5s %-6s %2d %2d %4d %3d %17.8f %7.2f %8.5f %7.2f | %s' % (a, CONF[a][0], '+'.join(CONF[a][1]) or '-', r['jd'], r['bf'], r['ns'], r['nparca'],
              r['E'], r['P'], r['F'], r['w'] / 3600, ss))
    print('toplam wall %.2f sa x 56 = %.1f c-saat (sacct ile teyit et)' % (tw / 3600, tw / 3600 * 56))
    E3 = {}
    for a in ads:
        q = r3_oku(a)
        if q is not None and not q['eksik'] and q['jd'] and q['bf']: q['src'] = 'r3'; E3[a] = q
        elif q is not None: print('%-5s rel_k223 var ama K1 degil (JD %s BF %s) -> siralamadan cikarildi' % (a, q.get('jd'), q.get('bf')))
        elif S[a]: S[a]['src'] = 'sp'; E3[a] = S[a]
    for a in ads:
        q = E3.get(a)
        if q and q['src'] == 'r3':
            print('k223 devam %-4s %3d adim %5.2f sa | E %.8f | sp_k223\'ye gore %+.1f meV | Fmax %.5f Total %.5f%s' % (a, q['ns'], q['w'] / 3600, q['E'],
                  (q['E'] - S[a]['E']) * RY * 1e3 if S[a] else float('nan'), q['fmax'], q['ftot'], '' if q['fchk'] else ' FCHK!'))
    S0, S = S, E3
    ok = {a for a in ads if R[a] and R[a]['jd'] and R[a]['bf'] and S.get(a) and S[a]['jd'] and S[a]['E'] == S[a]['E']}
    o58 = sorted((S[a]['E'], a) for a in ok if CONF[a][0] not in ('O60', 'O59') and hc(a) == 'H')
    k1 = sorted((R[a]['E'], a) for a in ads if R[a] and R[a]['jd'] and R[a]['bf'] and CONF[a][0] not in ('O60', 'O59') and hc(a) == 'H')
    if k1: print('ON SIRALAMA (k112 relaks enerjisi; TABLOYA GIRMEZ): ' + ' | '.join('%s %+.4f' % (a, (e - k1[0][0]) * RY) for e, a in k1))
    if o58:
        e0, a0 = o58[0]
        print('O58 Delta E (k223; [r3] = k223 devam relaksi son scf, [sp] = tek-nokta; en dusuge gore; yalniz K1):')
        for e, a in o58:
            f = S[a]['fmax']
            if not S[a]['fchk']: h = 'OLCUM TUTARSIZ (n=%d, rms %.5f vs Total force %.5f) -> K6, hukum yok' % (S[a]['nF'], S[a]['rms'], S[a]['ftot'])
            else: h = 'GECTI' if f <= 1e-3 else 'KALDI -> k223 relaksa devam'
            print('  %-4s %-5s %+8.4f eV [%s] | O3b Fmax %.5f Ry/b (Total %.5f) %s' % (a, CONF[a][0], (e - e0) * RY, S[a]['src'], f, S[a]['ftot'], h))
        dis = [(e, a) for e, a in o58 if CONF[a][0] != "B+B'"]
        if CONF[a0][0] == "B+B'" and dis: print('O6: en dusuk %s (B+B\'); B+B\' disi en dusuk %s %+.4f eV (esik 0.10)' % (a0, dis[0][1], (dis[0][0] - e0) * RY))
        elif CONF[a0][0] != "B+B'": print('O6: en dusuk %s sinifi %s -> notron modeli YENIDEN URETILMEDI' % (a0, CONF[a0][0]))
        bb = [(e, a) for e, a in o58 if CONF[a][0] == "B+B'"]
        if len(bb) == 6: print('O8: B+B\' yayilim %.1f meV; en dusuk-ikinci %.1f meV' % ((bb[-1][0] - bb[0][0]) * RY * 1e3, (bb[1][0] - bb[0][0]) * RY * 1e3))
        else: print('O8: %d/6 B+B\' hazir -> degerlendirilmedi' % len(bb))
    t58 = sorted((S[a]['E'], a) for a in ok if CONF[a][0] not in ('O60', 'O59') and hc(a) == 'T')
    if t58:
        print('T HUCRESI (O9; %s, [r3]/[sp] ayni kural):' % EK['T'])
        for e, a in t58:
            f = S[a]['fmax']; h = ('OLCUM TUTARSIZ -> K6' if not S[a]['fchk'] else ('GECTI' if f <= 1e-3 else 'KALDI -> k3'))
            print('  %-4s %-5s %+8.4f eV [%s] | O3b Fmax %.5f %s' % (a, CONF[a][0], (e - t58[0][0]) * RY, S[a]['src'], f, h))
        bt = [x for x in t58 if CONF[x[1]][0] == "B+B'"]; nt = [x for x in t58 if CONF[x[1]][0] != "B+B'"]
        bh = [x for x in o58 if CONF[x[1]][0] == "B+B'"]; nh = [x for x in o58 if CONF[x[1]][0] != "B+B'"]
        if bt and nt and bh and nh:
            gT, gH = (nt[0][0] - bt[0][0]) * RY, (nh[0][0] - bh[0][0]) * RY
            print('O9: en dusuk T = %s (%s) | fark(B+B\' disi - B+B\') T %+.4f eV, H %+.4f eV, T-H %+.4f -> %s (esik 0.10; T: %d/6 B+B\', %d/8 A+B hesaplandi)' % (
                t58[0][1], CONF[t58[0][1]][0], gT, gH, gT - gH, 'GECTI' if CONF[t58[0][1]][0] == "B+B'" and abs(gT - gH) <= 0.10 else 'KALDI',
                len(bt), sum(1 for x in nt if CONF[x[1]][0] == 'A+B')))
        if len(bt) == 6: print('   T B+B\' yayilim %.1f meV; en dusuk-ikinci %.1f meV (bilgi)' % ((bt[-1][0] - bt[0][0]) * RY * 1e3, (bt[1][0] - bt[0][0]) * RY * 1e3))
    tk_oku()
    for a in ads:
        if CONF[a][0] not in ('O60', 'O59') or not (S0[a] and S0[a]['jd']): continue
        for k in ('k224', 'k333'):
            q = sp_oku(a, k)
            if q and q['jd']: d = (q['E'] - S0[a]['E']) * RY * 1e3; print('O3c %s k223 -> %s: %+.1f meV/hucre %s (esik 5)' % (a, k, d, z.kar(d, 5)))
            else: print('O3c %s %s: yok / JD yok' % (a, k))
    print('geometri (relaks sonu; olcek x%.4f; O7: kayma 0.336-0.372 A, O(3) ort 1.889-2.005 A):' % SC)
    for a in ads:
        r = E3[a] if a in E3 and E3[a]['src'] == 'r3' else R[a]
        if not r or r.get('X') is None: continue
        if r is not R[a]: print('  %-4s (geometri: k223 devam sonu)' % a)
        g, zno, yer, zdz = geo(a, r['X'])
        for ref in ('bir', 'iki'):
            s, rr = g[ref]
            print('  %-4s [%s] Bi_tet kayma %s | ort olcekli %s | O(3)-2a ort %.3f (olcekli %.3f, n=%d)' % (a, ref, ' '.join('%+.3f' % q for q in s) or '-',
                  '%.3f' % (SC * sum(s) / len(s)) if s else '-', sum(rr) / len(rr), SC * sum(rr) / len(rr), len(rr)))
        for bl in ('BiI', 'BiII'):
            ds, ang, h = yer[bl]
            print('  %-4s %-4s 5 yakin O %s | 3 yakin O-Bi-O ort %.1f | h(O3 duzlemi) %.3f A' % (a, bl, ' '.join('%.3f' % q for q in ds), ang, h))
        print('  %-4s Zn yer degistirme (kafese gore) |d| %.3f A, Z-bosluk yonunde %+.3f A' % (a, zdz[0], zdz[1]))
        bg = [q for q in zno if q < 2.3]
        print('  %-4s Zn-O %s | <2.3 A: %d bag, olcekli ort %.3f' % (a, ' '.join('%.3f' % q for q in zno), len(bg), SC * sum(bg) / max(len(bg), 1)))
    for a in ads:
        q = sp_oku(a + '/rel_k223', 'k223_e090'); src = 'k223 devam geometrisi'
        if not q: q = sp_oku(a, 'k223_e090'); src = 'k112 relaks geometrisi'
        if not q: continue
        if not (q['jd'] and q['st']): print('O5 %s: sp_k223_e090 JD/stres yok' % a); continue
        ev = ozdeger(q['st']); fd = ev[2] - ev[0]; low = bool(o58) and a == o58[0][1]
        print('O5 %s (90 Ry; %s): P %.2f kbar | asal gerilmeler %s | asal fark %.2f kbar%s' % (a, src, q['P'], ' '.join('%.2f' % x for x in ev), fd,
              ' -> %s (en dusuk O58)' % ('GECTI' if abs(q['P']) <= 5 and fd <= 5 else 'KALDI') if low else ' (bilgi)'))
    for a in ads:
        if not os.path.isdir('%s/%s/rel_aexp' % (SD, a)): continue
        q = rel_oku(a + '/rel_aexp')
        if not q or not (q['jd'] and q['bf']): print('aexp %s: K1 degil (JD %s BF %s)' % (a, q and q['jd'], q and q['bf'])); continue
        g, zno, yer, zdz = geo(a, q['X'], AEXP); s, rr = g['bir']
        print('aexp %s (a = %.3f A, PBE; OLCEKSIZ): %d adim, P %.2f kbar | Bi_tet kayma %s ort %.3f A (O7i 0.336-0.372) | O(3)-2a ort %.3f (O7ii 1.889-2.005)' % (a, AEXP, q['ns'], q['P'],
              ' '.join('%+.3f' % x for x in s), sum(s) / len(s) if s else float('nan'), sum(rr) / len(rr)))
        for bl in ('BiI', 'BiII'):
            ds, ang, h = yer[bl]; print('  aexp %-4s %-4s 3 yakin Bi-O %s | O-Bi-O %.1f | h %.3f A' % (a, bl, ' '.join('%.3f' % x for x in ds[:3]), ang, h))
    print('not: O7 geometri olcutu yalniz en dusuk O58 icin hukum verir; tum satirlar bilgi. [iki] referansi Zn yer degistirdiginde anlamsizdir.')

if __name__ == '__main__':
    a = sys.argv[1:]
    if not a or a[0] not in ('uret', 'devam', 'sp', 'oku', 'k3', 'aexp', 'tk'): dur('kullanim: zn_z3.py uret AD.. | devam AD[/rel_k223] | sp AD[/rel_k223] [k] [ecut] | k3 AD.. | oku')
    if a[0] == 'uret' and len(a) > 1: uret(a[1:])
    elif a[0] == 'devam' and len(a) == 2: devam(a[1])
    elif a[0] == 'sp' and len(a) in (2, 3, 4): sp(a[1], a[2] if len(a) >= 3 else EK[hc(a[1])], int(a[3]) if len(a) == 4 else 80)
    elif a[0] == 'tk' and len(a) == 1: tk()
    elif a[0] == 'oku': oku()
    elif a[0] == 'aexp' and len(a) == 2: aexp(a[1])
    elif a[0] == 'k3' and len(a) > 1:
        for ad in a[1:]: k3(ad)
    else: dur('arguman hatasi')
