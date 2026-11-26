# === Şekil S1 (v2, 26.11): Bi_tet -> boşluk doğrultusunda ELF profili ===
# v1'de kübik spline (order=3) ELF'i sıfırın altına taşıyordu (S60, ~2.0 Å'da ≈ −0.01). v2: sayılar hem doğrusal (order=1, ham değerlerin dışına çıkmaz)
# hem kübik interpolasyonla basılır; şekil kübik ama [0, 1]'e kırpılmış; ızgara aralığı da basılır.
import os, tarfile, numpy as np, matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
try:
    from google.colab import drive; drive.mount('/content/drive')
    D = '/content/drive/MyDrive/Research/DFT/Bi25FeO39/SillenitC'; W = '/content/elf'
    if not os.path.exists(f'{W}/BB2_elf.cube'):
        os.makedirs(W, exist_ok=True); tarfile.open(f'{D}/z4_elf.tgz').extractall(W, filter='data')
except ImportError:
    D = W = os.environ.get('ZN_SEKIL', '.')
B = 0.529177210903
def oku_cube(f):
    L = open(f).read().split('\n'); n0 = L[2].split(); nat = int(n0[0]); o = np.array(n0[1:4], float)
    n = [int(L[3 + i].split()[0]) for i in range(3)]; V = np.array([L[3 + i].split()[1:4] for i in range(3)], float)
    at = np.array([L[6 + i].split() for i in range(nat)], float)
    d = np.array(' '.join(L[6 + nat:]).split(), float).reshape(n)
    return d, V * np.array(n)[:, None] * B, o * B, at[:, 0].astype(int), at[:, 2:5] * B
def mimg(r, Lc): f = r @ np.linalg.inv(Lc); return (f - np.round(f)) @ Lc
YON = {36: ('Bi-I', -np.ones(3) / np.sqrt(3)), 37: ('Bi-II', np.array([1., 1., -1.]) / np.sqrt(3))}   # Bi-I -> P0, Bi-II -> Q1 (BB2'nin bosluklari)
s = np.arange(0.30, 2.50, 0.01)
fig, axs = plt.subplots(1, 2, figsize=(6.0, 2.4), dpi=150, sharey=True)
for y, ls in (('S60', '-'), ('V1P0', '--'), ('BB2', ':')):
    d, Lc, o, Z, X = oku_cube(f'{W}/{y}_elf.cube')
    print(f'{y}: ham ELF aralığı {d.min():.4f} – {d.max():.4f} | ızgara {d.shape}, aralık ' + ' / '.join(f'{np.linalg.norm(Lc[i]) / d.shape[i]:.3f}' for i in range(3)) + ' Å')
    for ax, (ia, (ad, e)) in zip(axs, YON.items()):
        c = X[ia]; P = c + s[:, None] * e
        idx = ((P - o) @ np.linalg.inv(Lc) % 1.0) * np.array(d.shape)
        E1 = map_coordinates(d, idx.T, order=1, mode='grid-wrap'); E = map_coordinates(d, idx.T, order=3, mode='grid-wrap')
        r = mimg(X - c, Lc); k = (Z == 8); dO = r[k] @ e; perp = np.linalg.norm(r[k] - np.outer(dO, e), axis=1)
        q = (dO > 0) & (dO < 2.6) & (perp < 0.35); oO = dO[q].min() if q.any() else np.nan               # bu dogrultuda 2.6 A icinde O varsa uzakligi
        w = (s >= 0.6) & (s <= 1.8); m = np.argmax(E[w]); m1 = np.argmax(E1[w])
        print(f'   {ad}: 0.6–1.8 Å maks kübik {E[w][m]:.3f} @ {s[w][m]:.2f} Å | doğrusal {E1[w][m1]:.3f} @ {s[w][m1]:.2f} Å | profil min kübik {E.min():+.4f}, doğrusal {E1.min():+.4f} | O(3) {"yok" if np.isnan(oO) else f"{oO:.3f} Å"}')
        ax.plot(s, E.clip(0, 1), ls, color='#257de0' if ia == 36 else '#f47230', linewidth=1.3, label=y)
for ax, (ia, (ad, e)) in zip(axs, YON.items()):
    ax.set_title(f'{ad}$_\\mathrm{{tet}}$ → {"P0" if ia == 36 else "Q1"} direction', fontsize=8); ax.set_xlabel('distance from Bi (Å)', fontsize=8)
    ax.legend(fontsize=6.5, frameon=False); ax.tick_params(labelsize=7)
    for s_ in ('top', 'right'): ax.spines[s_].set_visible(False)
axs[0].set_ylabel('ELF', fontsize=8); fig.tight_layout()
fig.savefig(f'{D}/FigS_Zn_ELF_profile.png', dpi=300); plt.show()
