# === Şekil 1: H hücresinde O58 konfigürasyon enerjileri (sınıfa göre) ===
import os, pandas as pd, matplotlib.pyplot as plt
try:
    from google.colab import drive; drive.mount('/content/drive')
    D = '/content/drive/MyDrive/Research/DFT/Bi25FeO39/SillenitC'
except ImportError:
    D = os.environ.get('ZN_SEKIL', '.')
RY = 13.605693
v = pd.read_csv(f'{D}/zn_veri.csv')
h = v[(v.hucre == 'H') & (~v.sinif.isin(['O60', 'O59'])) & (~v.ad.str.contains('@'))].copy()
h['dE'] = (h.E_Ry - h.E_Ry.min()) * RY
order = ["B+B'", 'A+B', 'B+C', 'B+B', 'A+A']
lab = {"B+B'": "B+B′", 'A+B': 'A+B', 'B+C': 'B+C', 'B+B': 'B+B', 'A+A': 'A+A'}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.linewidth': 0.8})
fig, ax = plt.subplots(figsize=(3.4, 3.0), dpi=150)
for i, c in enumerate(order):
    s = h[h.sinif == c].sort_values('dE')
    ax.scatter([i] * len(s), s.dE, s=28, color='#257de0', edgecolor='white', linewidth=0.8, zorder=3)
    for j, (_, r) in enumerate(s.iterrows()):           # etiketler: sola/sağa dönüşümlü, çakışmasın
        dx = 0.12 if j % 2 == 0 else -0.12
        ax.annotate(r.ad, (i, r.dE), xytext=(i + dx, r.dE), fontsize=6.5, color='#444444',
                    ha='left' if dx > 0 else 'right', va='center')
ax.set_xticks(range(len(order))); ax.set_xticklabels([lab[c] for c in order])
ax.set_xlim(-0.6, len(order) - 0.4); ax.set_ylim(-0.08, h.dE.max() + 0.12)
ax.set_xlabel('Vacancy-pair class'); ax.set_ylabel('$\\Delta E$ (eV per cell)')
ax.grid(axis='y', color='#dddddd', linewidth=0.5, zorder=0); ax.set_axisbelow(True)
for s_ in ('top', 'right'): ax.spines[s_].set_visible(False)
fig.tight_layout()
fig.savefig(f'{D}/Fig1_Zn_O58_energies.png', dpi=300); fig.savefig(f'{D}/Fig1_Zn_O58_energies.pdf')
print(h.sort_values('dE')[['ad', 'sinif', 'dE']].to_string(index=False, float_format='%.4f'))
plt.show()
