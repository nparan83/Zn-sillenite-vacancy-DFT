#!/usr/bin/env python3
# fig2_3_4_v191.py : Figs. 2-4 of manuscript v1.9.1 from data/*.log, *.csv. Usage: python3 fig2_3_4_v191.py [output_dir]
import os, re, sys, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data') + '/'; OUT = (sys.argv[1] if len(sys.argv) > 1 else '.') + '/'
RY = 13.605693; B2 = -7417.74032500; rd = lambda f: open(D + f).read()          # B2: BB2 r3 energy (Ry), zn_z3_oku.log
plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8.5, 'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
                     'legend.frameon': False, 'axes.spines.top': False, 'axes.spines.right': False, 'savefig.dpi': 400, 'savefig.bbox': 'tight'})
BL, GR, OR, TE = '#1f5fb4', '#555555', '#b8500f', '#00856b'; zig = lambda n, w: np.array([(-w if k % 2 == 0 else w) for k in range(n)]) if n > 1 else np.zeros(n)
z6 = rd('zn_z6_oku.log'); z7 = rd('zn_z7b3_oku.log'); cl = r"(B\+B'|A\+B|B\+B|A\+A|B\+C)"
H = {m[1]: (m[2], float(m[3]) / 1e3) for m in re.finditer(r"^(\w+)\s+" + cl + r"\s+\S+\s+(?:sp|r3)\s+(-?[\d.]+) meV", z6, re.M)}
T = {m[1]: (m[2], (float(m[3]) - B2) * RY) for m in re.finditer(r"^([BA]T\d)\s+" + cl + r"\s+\S+\s+1\s+1\s+\d+\s+\d+\s+-[\d.]+\s+\S+\s+\S+\s+\S+ \|\s+(-[\d.]+)", rd('zn_z3_oku.log'), re.M)}
M = {a: (c, (float(re.search(r'^%s .*? E (-[\d.]+)' % a, z7, re.M)[1]) - B2) * RY) for a, c in (('BM1', "B+B'"), ('AM1', 'A+B'))}
assert (len(H), len(T), len(M)) == (25, 8, 2); A = {**H, **T, **M}; hi = max(e for c, e in A.values() if c == "B+B'"); lo = min(e for c, e in A.values() if c == 'A+B')
print("B+B' max %.4f  A+B min %.4f  separation %.4f eV" % (hi, lo, lo - hi))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.7, 3.0), gridspec_kw=dict(width_ratios=[1.3, 1])); cls = ["B+B'", 'A+B', 'B+B', 'B+C', 'A+A']; tk = []
a1.axhspan(hi, lo, color='#eeeeee', lw=0, zorder=0); a1.text(4.45, (hi + lo) / 2, 'no B+B′ or A+B\n(%.2f eV)' % (lo - hi), ha='right', va='center', fontsize=7, color=GR)
for i, c in enumerate(cls):
    g = [sorted(e for k, e in S.values() if k == c) for S in (H, T, M)]
    for e, x, w, kw in zip(g, (-0.17, 0.13, 0.38), (0.06, 0.06, 0), (dict(s=22, color=BL, edgecolor='w', linewidth=0.6, label='H cell'), dict(s=20, marker='s', facecolor='w', edgecolor=GR, linewidth=0.9, label='T cell'), dict(s=30, marker='^', color=OR, edgecolor='w', linewidth=0.6, label='M cell'))):
        if e: a1.scatter(i + x + zig(len(e), w), e, zorder=3, **{**kw, 'label': kw['label'] if i == 0 else None})
    tk.append(c.replace("'", '′') + '\n' + '+'.join(str(len(e)) for e in g if e)); m = min((e, n) for n, (k, e) in H.items() if k == c); a1.annotate(m[1], (i - 0.38, m[0]), fontsize=7, ha='right', va='center')
a1.set_xticks(range(5)); a1.set_xticklabels(tk); a1.set(xlim=(-0.9, 4.5), ylim=(-0.08, 1.9), ylabel='Δ$E$ relative to BB2 (eV per cell)', xlabel='Vacancy-pair class and number of configurations'); a1.legend(loc='upper left')
a1.set_title('Pairs with one vacancy per Bi$_{tet}$ are lowest', loc='left'); a2.set_title('A single vacancy prefers a Bi$_{tet}$ O(3)', loc='left')
c3, c4 = z6.split('== C3')[1].split('== C4')[0], z6.split('== C4')[1].split('== C5')[0]
s1 = [(v[0] == 'Z', float(e) / 1e3) for v, e in re.findall(r'^V1\w+\s+(\w\d)\s+\w+\s+(-?[\d.]+) meV', c3, re.M)]; p3 = float(re.search(r'^V1P3b\s+sp\s+\+([\d.]+)', rd('zn_z6b_oku.log'), re.M)[1]) / 1e3
scr = [(o, float(e) / 1e3) for n, o, e in re.findall(r'^(C\d\d)\s+(O\d)_\d\d\s+sp\s+(-?[\d.]+) meV', c4, re.M) if n not in ('C01', 'C02', 'C14')]   # those three turned into O(3) vacancies
eB, eA = [e for z, e in s1 if not z], [e for z, e in s1 if z]; a2.scatter([0] * len(eB), eB, s=22, color=BL, edgecolor='w', linewidth=0.6); a2.scatter(1 + zig(len(eA), 0.07), eA, s=22, color=BL, edgecolor='w', linewidth=0.6)
a2.scatter([0.16], [p3], s=22, marker='D', color=BL, edgecolor='w', linewidth=0.6); a2.annotate('V1P3b (O(2) captured)', (0.16, p3), xytext=(0.3, 0.43), fontsize=7, arrowprops=dict(arrowstyle='-', lw=0.5)); n = []
for k, o in ((2, 'O2'), (3, 'O1')): e = sorted(x for q, x in scr if q == o); n.append(len(e)); a2.scatter(k + zig(len(e), 0.07), e, s=20, facecolor='w', edgecolor=BL, linewidth=0.9)
a2.text(2.12, 1.74, 'screening', ha='center', va='center', fontsize=7, color=GR); a2.set_xticks(range(4)); a2.set_xticklabels(['B\n%d' % (len(eB) + 1), 'A\n%d' % len(eA), 'O(2)\n%d' % n[0], 'O(1)\n%d' % n[1]])
a2.set(xlim=(-0.5, 3.5), ylim=(-0.08, 1.9), ylabel='Δ$E$ relative to V1P0 (eV per cell)', xlabel='Vacant site and number of configurations'); fig.tight_layout(); fig.savefig(OUT + 'Fig2_energies.png'); plt.close(fig)
b = pd.read_csv(D + 'zn_veri.csv'); b = b[b.sinif == "B+B'"]; fig, ax = plt.subplots(figsize=(3.35, 3.0)); x0 = 0; tx, tl = [], []
for m, s, c in ((0.354, 0.018, '#d9d9d9'), (0.359, 0.014, '#c0c0c0')): ax.axhspan(m - s, m + s, color=c, alpha=0.7, lw=0, zorder=0)       # Radaev 1991; Hu 2013
ax.text(5.9, 0.396, 'neutron: 0.354(18) Å, 0.359(14) Å', ha='center', va='center', fontsize=7, color=GR)
for cell, col, mk in (('H', BL, 'o'), ('T', TE, 's')):
    s = b[(b.hucre == cell) & (~b.ad.str.contains('@'))].sort_values('E_Ry'); xs = list(range(x0, x0 + len(s))); ax.scatter(xs, s.kayma_ort, s=26, marker=mk, color=col, edgecolor='w', linewidth=0.6, label=cell + ' cell, $a_{ref}$ (scaled)', zorder=3)
    tx += xs; tl += ['%s (%.0f)' % (a, e) for a, e in zip(s.ad, (s.E_Ry - s.E_Ry.min()) * RY * 1e3)]; x0 += len(s) + 1
    if cell == 'H': e = b[b.ad.str.endswith('@aexp')]; ax.scatter([dict(zip(s.ad, xs))[a[:-5]] for a in e.ad], e.kayma_ort, s=26, marker='D', color='#d95f0e', edgecolor='w', linewidth=0.6, label='H cell, $a_{exp}$ (unscaled)', zorder=4); ax.axvline(x0 - 1, color='#bbbbbb', lw=0.6, ls='--')
ax.set_xticks(tx); ax.set_xticklabels(tl, rotation=90); ax.set(ylim=(0.10, 0.42), ylabel='Bi$_{tet}$ offset toward vacancy (Å)', xlabel='Configuration (Δ$E$ in meV)'); ax.legend(loc='lower left', handletextpad=0.2); fig.tight_layout(); fig.savefig(OUT + 'Fig3_offset.png'); plt.close(fig)
p = pd.read_csv(D + 'z4_pdos.csv'); p = p[(p.E_VBM_eV > -12) & (p.E_VBM_eV < 5)]; fig, axs = plt.subplots(3, 1, figsize=(3.35, 4.7), sharex=True); q = ['kafesBi_s_ort', 'BiI_s', 'BiII_s']; ym = p[q].values.max() * 1.06
for a, (y, g, t) in zip(axs, (('S60', 1.062, 'O$_{60}$ (S60)'), ('V1P0', 1.129, 'O$_{59}$ (V1P0): vacancy on Bi-I'), ('BB2', 2.308, 'O$_{58}$ (BB2): one vacancy on each Bi$_{tet}$'))):   # PAW gaps, zn_z4_oku_rerun.log
    s = p[p.yapi == y]; a.axvspan(0, g, color='#e8e8e8', lw=0); a.axvline(0, color=GR, lw=0.6); a.set_title(t, loc='left', pad=3); a.set(ylim=(0, ym), yticks=[], xlim=(-12, 5))
    for k, c, ls, lb in zip(q, ('#777777', BL, '#d95f0e'), (':', '-', (0, (4, 1.5))), ('framework Bi (mean)', 'Bi-I$_{tet}$', 'Bi-II$_{tet}$')): a.plot(s.E_VBM_eV, s[k], color=c, lw=1.3, ls=ls, label=lb)
axs[0].legend(loc='center', bbox_to_anchor=(0.46, 0.6)); axs[1].set_ylabel('Bi 6$s$ PDOS (arb. units)'); axs[2].set_xlabel('$E - E_{VBM}$ (eV)'); fig.tight_layout(h_pad=0.5); fig.savefig(OUT + 'Fig4_pdos.png'); plt.close(fig)
