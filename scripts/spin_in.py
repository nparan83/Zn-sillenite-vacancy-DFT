#!/usr/bin/env python3
# spin_in.py SABLON.in HEDEF_DIZIN free|M2 : non-spin scf girdisinden spin-polarize scf (ayni geometri, ayni ag/kesme)
# free: nspin=2, starting_magnetization Bi 0.3, Zn 0.0, O 0.1 (serbest moment) ; M2: ayrica tot_magnetization = 2 (triplet zorlamasi)
import sys, os, re
src, d, mode = sys.argv[1], sys.argv[2], sys.argv[3]
if mode not in ('free', 'M2'): sys.exit('### mod free|M2 -> DUR')
t = open(src).read()
if not re.search(r"calculation\s*=\s*'scf'", t): sys.exit('### sablon scf degil -> DUR')
if re.search(r'nspin|starting_magnetization|tot_magnetization', t, re.I): sys.exit('### sablonda spin anahtari var -> DUR')
sp = re.findall(r'(?im)^[ \t]*(Bi|Zn|O)[ \t]+[0-9.]+[ \t]+\S+[ \t]*$', t.split('ATOMIC_SPECIES')[1].split('ATOMIC_POSITIONS')[0])
if sorted(sp) != ['Bi', 'O', 'Zn']: sys.exit('### ATOMIC_SPECIES %s -> DUR' % sp)
mag = {'Bi': 0.3, 'Zn': 0.0, 'O': 0.1}
add = '  nspin = 2\n' + ''.join('  starting_magnetization(%d) = %.1f\n' % (i + 1, mag[s]) for i, s in enumerate(sp))
if mode == 'M2': add += '  tot_magnetization = 2\n'
t, n = re.subn(r'(?i)(&system[^\n]*\n)', lambda m: m.group(1) + add, t, count=1)
if n != 1: sys.exit('### &SYSTEM yok -> DUR')
t = re.sub(r"(prefix\s*=\s*')[^']*'", lambda m: m.group(1) + 'spin_' + os.path.basename(d.rstrip('/')) + "'", t, count=1)
os.makedirs(d, exist_ok=True)
if os.path.exists(d + '/run.out'): sys.exit('### %s/run.out var -> DUR' % d)
open(d + '/run.in', 'w').write(t); print('yazildi: %s/run.in (%s; turler %s)' % (d, mode, ' '.join(sp)))
