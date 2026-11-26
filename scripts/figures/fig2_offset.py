# === Şekil 2: Bi_tet kayması — B+B′ konfigürasyonları, H ve T hücresi, a_exp testi, deney ===
import os, pandas as pd, matplotlib.pyplot as plt
try:
    from google.colab import drive; drive.mount('/content/drive')
    D = '/content/drive/MyDrive/Research/DFT/Bi25FeO39/SillenitC'
except ImportError:
    D = os.environ.get('ZN_SEKIL', '.')
RY = 13.605693
EXP = [('Radaev et al. (1991)', 0.354, 0.018),   # Acta Cryst. B47, Tablo 2: x(Bi_M) = -0.020(1) -> 0.020*sqrt(3)*10.207
       ('Hu (2013)', 0.359, 0.014)]               # Sheffield tezi Tablo 4.2 (s. 107, teyit 26.11): x(Bi2) = -0.0203(8), a = 10.2086(2) -> 0.0203*sqrt(3)*10.2086
v = pd.read_csv(f'{D}/zn_veri.csv')
b = v[(v.sinif == "B+B'")].copy()
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.linewidth': 0.8})
fig, ax = plt.subplots(figsize=(3.4, 3.0), dpi=150)
x0, ticks, tl = 0, [], []
for cell, col, mk, name in (('H', '#257de0', 'o', 'H cell, $a_\\mathrm{PBE}$ (scaled)'), ('T', '#00b894', 's', 'T cell, $a_\\mathrm{PBE}$ (scaled)')):
    s = b[(b.hucre == cell) & (~b.ad.str.contains('@'))].copy()
    if s.empty: continue
    s['dE'] = (s.E_Ry - s.E_Ry.min()) * RY * 1000; s = s.sort_values('dE')
    xs = list(range(x0, x0 + len(s)))
    ax.scatter(xs, s.kayma_ort, s=30, marker=mk, color=col, edgecolor='white', linewidth=0.8, zorder=3, label=name)
    ticks += xs; tl += [f'{a}\n{d:.0f}' for a, d in zip(s.ad, s.dE)]
    if cell == 'H':
        e = b[b.ad.str.endswith('@aexp')]
        pos = {a: x for a, x in zip(s.ad, xs)}
        ex = [pos[a.split('@')[0]] for a in e.ad if a.split('@')[0] in pos]
        ax.scatter(ex, e.kayma_ort[:len(ex)], s=30, marker='D', color='#f47230', edgecolor='white', linewidth=0.8, zorder=4,
                   label='H cell, $a_\\mathrm{exp}$ (unscaled)')
    x0 += len(s) + 1
    if cell == 'H' and (b.hucre == 'T').any(): ax.axvline(x0 - 1, color='#bbbbbb', linewidth=0.6, linestyle='--')
for (n, m, e), al, (xx, dy, ha) in zip(EXP, (0.18, 0.10), ((ticks[0] - 0.4, -0.009, 'left'), (ticks[-1] + 0.4, 0.009, 'right'))):
    ax.axhspan(m - e, m + e, color='#888888', alpha=al, linewidth=0, zorder=1)
    ax.text(xx, m + dy, f'{n}: {m:.3f}({e*1000:.0f}) Å', fontsize=6, color='#444444', va='center', ha=ha)
ax.set_xticks(ticks); ax.set_xticklabels(tl, fontsize=6.5)
ax.set_ylabel('Bi$_\\mathrm{tet}$ offset toward vacancy (Å)'); ax.set_xlabel('Configuration and $\\Delta E$ (meV)', fontsize=8)
ax.set_ylim(0.10, 0.42); ax.grid(axis='y', color='#dddddd', linewidth=0.5, zorder=0); ax.set_axisbelow(True)
for s_ in ('top', 'right'): ax.spines[s_].set_visible(False)
ax.legend(fontsize=6.5, frameon=False, loc='lower left')
fig.tight_layout()
fig.savefig(f'{D}/Fig2_Zn_Bitet_offset.png', dpi=300); fig.savefig(f'{D}/Fig2_Zn_Bitet_offset.pdf')
print(b[['ad', 'hucre', 'kayma_ort', 'a_A', 'olcek']].to_string(index=False))
plt.show()
