# === Şekil 4: ELF kesiti — Bi-I_tet'ten geçen, boşluk (P0) yönünü içeren düzlem; O60 → O59 → O58 ===
import os, tarfile, numpy as np, matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
try:
    from google.colab import drive; drive.mount('/content/drive')
    D = '/content/drive/MyDrive/Research/DFT/Bi25FeO39/SillenitC'; W = '/content/elf'
    if not os.path.exists(f'{W}/BB2_elf.cube'):
        os.makedirs(W, exist_ok=True); tarfile.open(f'{D}/z4_elf.tgz').extractall(W)
except ImportError:
    D = W = os.environ.get('ZN_SEKIL', '.')
B = 0.529177210903                                   # bohr -> Å
def oku_cube(f):                                     # Gaussian cube (QE pp.x output_format=6), birim bohr
    L = open(f).read().split('\n'); n0 = L[2].split(); nat = int(n0[0]); o = np.array(n0[1:4], float)
    n = [int(L[3 + i].split()[0]) for i in range(3)]; V = np.array([L[3 + i].split()[1:4] for i in range(3)], float)
    at = np.array([L[6 + i].split() for i in range(nat)], float)
    d = np.array(' '.join(L[6 + nat:]).split(), float).reshape(n)
    return d, V * np.array(n)[:, None] * B, o * B, at[:, 0].astype(int), at[:, 2:5] * B   # veri, hucre (Å), orijin, Z, konum (Å)
def mimg(r, Lc):                                     # en kisa goruntu vektoru
    f = r @ np.linalg.inv(Lc); return (f - np.round(f)) @ Lc
e1 = -np.ones(3) / np.sqrt(3)                        # Bi-I -> P0 (bosluk) yonu, kubik kartezyen cerceve (CELL_PARAMETERS)
u = np.array([1., 1., -1.]) / np.sqrt(3); e2 = u - (u @ e1) * e1; e2 /= np.linalg.norm(e2)   # Bi-I -> P1 (O(3)) dogrultusu, e1'e dik bilesen
nrm = np.cross(e1, e2); R = 4.0; N = 321
s = np.linspace(-R, R, N); S, T = np.meshgrid(s, s)
S60 = oku_cube(f'{W}/S60_elf.cube')
d0 = mimg(S60[4][S60[3] == 8] - S60[4][36], S60[1]); VO = S60[4][36] + d0[np.argmin(np.linalg.norm(d0 - 1.98 * e1, axis=1))]   # P0 O(3)'unun S60'taki mutlak yeri (bosluk sitesi)
TIT = {'S60': 'O60 (S60)', 'V1P0': 'O59 (V1P0)', 'BB2': 'O58 (BB2)'}
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.linewidth': 0.8})
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.65), dpi=150)
for ax, y in zip(axs, ('S60', 'V1P0', 'BB2')):
    d, Lc, o, Z, X = S60 if y == 'S60' else oku_cube(f'{W}/{y}_elf.cube')
    assert (Z[:38] == 83).all(), 'ilk 38 atom Bi degil (atom sirasi zn_z3.yapi ile uyusmuyor)'
    assert np.linalg.norm(mimg(X[36] - np.array([1., 0., 0.]) * np.linalg.norm(Lc[2]) / (np.sqrt(3) / 2), Lc)) < 0.8, 'atom 37 Bi-I degil'
    c = X[36]; P = c + S[..., None] * e1 + T[..., None] * e2
    fr = (P - o) @ np.linalg.inv(Lc); idx = (fr % 1.0) * np.array(d.shape)
    E = map_coordinates(d, idx.reshape(-1, 3).T, order=3, mode='grid-wrap').reshape(N, N).clip(0, 1)
    im = ax.imshow(E, origin='lower', extent=(-R, R, -R, R), cmap='Blues', vmin=0, vmax=1, interpolation='bilinear')
    ax.contour(S, T, E, levels=[0.75], colors='#333333', linewidths=0.5)
    r = mimg(X - c, Lc); h = r @ nrm; a1, a2 = r @ e1, r @ e2
    for z, mk, col, sz, lb in ((83, 'o', '#6a4ce2', 34, 'Bi'), (30, 's', '#00b894', 26, 'Zn'), (8, 'o', '#ec4647', 16, 'O')):
        k = (Z == z) & (np.abs(h) < 0.6) & (np.abs(a1) < R) & (np.abs(a2) < R)
        ax.scatter(a1[k], a2[k], s=sz, marker=mk, facecolor=col, edgecolor='white', linewidth=0.6, zorder=3)
    vP0 = mimg(VO - c, Lc)                           # bosluk sitesinin bu yapidaki Bi-I'e gore yeri (Bi-I kaymasi dahil)
    if y != 'S60':
        ax.scatter([vP0 @ e1], [vP0 @ e2], s=40, marker='s', facecolor='none', edgecolor='#ec4647', linewidth=1.0, zorder=3)
        ax.annotate('V$_\\mathrm{O}$', (vP0 @ e1, vP0 @ e2), xytext=(4, 4), textcoords='offset points', fontsize=7)
    ax.annotate('Bi-I$_\\mathrm{tet}$', (0, 0), xytext=(-4, -11), textcoords='offset points', fontsize=7, ha='right')
    ax.set_title(TIT[y], fontsize=8.5); ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_aspect('equal')
    ax.set_xlabel('along Bi–V$_\\mathrm{O}$ (Å)', fontsize=7.5); ax.tick_params(labelsize=7)
axs[0].set_ylabel('in-plane (Å)', fontsize=7.5)
cb = fig.colorbar(im, ax=axs, fraction=0.025, pad=0.02); cb.set_label('ELF', fontsize=8); cb.ax.tick_params(labelsize=7)
fig.savefig(f'{D}/Fig4_Zn_ELF_BiI.png', dpi=300, bbox_inches='tight'); fig.savefig(f'{D}/Fig4_Zn_ELF_BiI.pdf', bbox_inches='tight')
plt.show()
