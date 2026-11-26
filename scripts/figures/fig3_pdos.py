# === Şekil 3: Bi_tet 6s PDOS (PAW) — O60 → O59 → O58; enerji sıfırı VBM ===
import os, pandas as pd, matplotlib.pyplot as plt
try:
    from google.colab import drive; drive.mount('/content/drive')
    D = '/content/drive/MyDrive/Research/DFT/Bi25FeO39/SillenitC'
except ImportError:
    D = os.environ.get('ZN_SEKIL', '.')
v = pd.read_csv(f'{D}/z4_pdos.csv')
GAP = {'S60': 1.062, 'V1P0': 1.129, 'BB2': 2.308}     # PAW gap (eV): zn_z4.py oku cikti satirlari, 26.11.2026
TIT = {'S60': 'O60 (S60)', 'V1P0': 'O59 (V1P0; vacancy on Bi-I)', 'BB2': 'O58 (BB2; one vacancy on each Bi$_\\mathrm{tet}$)'}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.linewidth': 0.8})
fig, axs = plt.subplots(3, 1, figsize=(3.4, 4.6), dpi=150, sharex=True)
ymax = v[(v.E_VBM_eV > -12) & (v.E_VBM_eV < 5)][['BiI_s', 'BiII_s', 'kafesBi_s_ort']].values.max() * 1.1
for ax, y in zip(axs, ('S60', 'V1P0', 'BB2')):
    s = v[(v.yapi == y) & (v.E_VBM_eV > -12) & (v.E_VBM_eV < 5)]
    ax.axvspan(0, GAP[y], color='#eeeeee', linewidth=0, zorder=0)
    ax.plot(s.E_VBM_eV, s.kafesBi_s_ort, color='#888888', linewidth=1.2, linestyle='--', label='framework Bi (mean)', zorder=2)
    ax.plot(s.E_VBM_eV, s.BiI_s, color='#257de0', linewidth=1.5, label='Bi-I$_\\mathrm{tet}$', zorder=3)
    ax.plot(s.E_VBM_eV, s.BiII_s, color='#f47230', linewidth=1.5, linestyle=(0, (4, 1.5)), label='Bi-II$_\\mathrm{tet}$', zorder=3)
    ax.axvline(0, color='#555555', linewidth=0.6)
    ax.text(0.98, 0.90, TIT[y], transform=ax.transAxes, fontsize=7, ha='right')
    ax.set_ylim(0, ymax); ax.set_yticks([])
    for s_ in ('top', 'right'): ax.spines[s_].set_visible(False)
axs[0].legend(fontsize=6.5, frameon=False, loc='center', bbox_to_anchor=(0.45, 0.5))
axs[1].set_ylabel('Bi 6$s$ PDOS (arb. units)')
axs[-1].set_xlabel('$E - E_\\mathrm{VBM}$ (eV)'); axs[-1].set_xlim(-12, 5)
fig.tight_layout(h_pad=0.4)
fig.savefig(f'{D}/Fig3_Zn_Bi6s_PDOS.png', dpi=300); fig.savefig(f'{D}/Fig3_Zn_Bi6s_PDOS.pdf')
plt.show()
