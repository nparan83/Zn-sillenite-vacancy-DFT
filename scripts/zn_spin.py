#!/usr/bin/env python3
# zn_spin.py : spin-polarized tests (calculations/03_site/SPIN, made by spin_in.py) against the spin-unpolarized scf at the same
# geometry, k-mesh and cutoff. The reference is the run whose positions, cell, k-mesh and ecutwfc are identical to the spin run's.
import os, re, gzip, glob
S = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'calculations', '03_site'); RY = 13.605693
rd = lambda f: (gzip.open(f, 'rt') if f.endswith('.gz') else open(f)).read()
def pos(t): return [(w[0], *(round(float(q), 8) for q in w[1:4])) for w in (l.split() for l in re.findall(r'(?m)^(?:Bi|Zn|O)\s+\S+\s+\S+\s+\S+', t.split('ATOMIC_POSITIONS')[1]))]
def kp(t): return ' '.join(t.split('K_POINTS')[1].split('\n')[1].split())
def ec(t): return re.search(r'ecutwfc\s*=\s*([\d.]+)', t).group(1)
def cel(t): return ' '.join(t.split('CELL_PARAMETERS')[1].split('ATOMIC')[0].split()) if 'CELL_PARAMETERS' in t else re.search(r'celldm\(1\)\s*=\s*\S+', t).group(0)
def en(t): return float(re.findall(r'(?m)^!\s+total energy\s+=\s+(-?[\d.]+)', t)[-1])
for s in ('V1P0', 'BB2'):
    refs = []                                   # (energy-bearing output, its text for positions/cell/k/ecut)
    for f in glob.glob('%s/%s/**/run.in' % (S, s), recursive=True):
        o = f.replace('run.in', 'run.out.gz')
        if not os.path.exists(o): continue
        ti_, to_ = rd(f), rd(o)
        if 'relax' in ti_:                       # final coordinates of a converged relaxation; energy of the last scf
            if 'Begin final coordinates' not in to_: continue
            ti_ = ti_.split('ATOMIC_POSITIONS')[0] + 'ATOMIC_POSITIONS' + to_.split('Begin final coordinates')[1].split('ATOMIC_POSITIONS')[1].split('End final')[0] + 'K_POINTS' + ti_.split('K_POINTS')[1]
        refs.append((o, ti_, to_))
    for m in ('free', 'M2'):
        d = '%s/SPIN/%s_%s' % (S, s, m); ti, to = rd(d + '/run.in'), rd(d + '/run.out.gz')
        hit = [r for r in refs if pos(r[1]) == pos(ti) and kp(r[1]) == kp(ti) and ec(r[1]) == ec(ti) and cel(r[1]) == cel(ti)]
        if len(hit) != 1: print(s, m, 'reference not unique:', [os.path.relpath(r[0], S) for r in hit]); continue
        ro, _, t0 = hit[0]
        M = re.findall(r'total magnetization\s+=\s+(-?[\d.]+)', to)[-1]; A = re.findall(r'absolute magnetization\s+=\s+(-?[\d.]+)', to)[-1]
        print('%-4s %-4s E-E0 = %+8.4f eV (%+.1f meV) | M %s, |M| %s | ref %s (k %s)' % (s, m, (en(to) - en(t0)) * RY, (en(to) - en(t0)) * RY * 1e3, M, A,
              os.path.relpath(ro, S), kp(ti)))
