# === Şekil S2 + ölçüm: TR2 radyal-profil belirginliği (prominence), Zn silenit Bi_tet ve kafes Bi ===
# Tanım (TR2 v2, Yöntem 2.3): Bi'den O komşularına (en kısa görüntü; 27 hücre) Rm içindeki her O yönü çevresinde yarı açısı
# theta olan koni maskelenir. Maskelenmemiş noktalar 0.8-2.6 Å arasında dr genişliğinde kutulara ayrılır; her kutunun maks ELF'i
# profil. 1.05-1.65 Å arasındaki en yüksek yerel maksimumun belirginliği = yüksekliği - (0.9 Å ile maksimum arasındaki en düşük
# profil değeri). Yerel maksimum yoksa 0. Kabuk maksimumu: 1.5-2.5 Å, maskelenmemiş en büyük ELF.
import os, tarfile, numpy as np, matplotlib.pyplot as plt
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
IMG = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], float)
def komsu(X, Z, c, Lc, zsec, rmax):                 # c'ye rmax icindeki zsec atomlarinin vektorleri (27 goruntu)
    r = []
    for x in X[Z == zsec]:
        f = (x - c) @ np.linalg.inv(Lc); f -= np.round(f)
        v = (f + IMG) @ Lc; dd = np.linalg.norm(v, axis=1); r += list(v[(dd < rmax) & (dd > 1e-3)])
    return np.array(r)
def nokta(d, Lc, o, c, R):                           # c cevresinde R icindeki izgara noktalari: (yer vektoru, ELF)
    N = np.array(d.shape); Bm = np.linalg.inv(Lc).T; f0 = (c - o) @ np.linalg.inv(Lc) * N
    m = np.ceil(R * np.linalg.norm(Bm, axis=1) * N).astype(int) + 1; i0 = np.floor(f0).astype(int)
    I = np.stack(np.meshgrid(*[np.arange(i0[k] - m[k], i0[k] + m[k] + 1) for k in range(3)], indexing='ij'), -1).reshape(-1, 3)
    v = ((I - f0) / N) @ Lc; dd = np.linalg.norm(v, axis=1); s = (dd > 0.3) & (dd <= R)
    I = I[s] % N; return v[s], dd[s], d[I[:, 0], I[:, 1], I[:, 2]]
def olc(d, Lc, o, Z, X, ia, Rm=2.6, th=45.0, dr=0.05):
    c = X[ia]; v, dd, E = nokta(d, Lc, o, c, 2.6); O = komsu(X, Z, c, Lc, 8, 3.8)
    u = v / dd[:, None]; maske = np.zeros(len(v), bool)
    for w in O[np.linalg.norm(O, axis=1) < Rm]: maske |= (u @ (w / np.linalg.norm(w))) > np.cos(np.radians(th))
    ok = ~maske; ed = np.arange(0.8, 2.6 + 1e-9, dr); rc = 0.5 * (ed[1:] + ed[:-1]); P = np.full(len(rc), np.nan); kb = np.digitize(dd, ed) - 1
    for b in range(len(rc)):
        s = ok & (kb == b)
        if s.any(): P[b] = E[s].max()
    w = np.where((rc >= 1.05) & (rc <= 1.65))[0]; loc = [b for b in w if 0 < b < len(P) - 1 and P[b] > P[b - 1] and P[b] > P[b + 1]]
    pr, rmx, dO = 0.0, np.nan, np.nan
    if loc:
        b = max(loc, key=lambda q: P[q]); lo = np.nanmin(P[(rc >= 0.9) & (rc <= rc[b])]); pr, rmx = P[b] - lo, rc[b]
        s = np.where(ok & (kb == b))[0]; j = s[np.argmax(E[s])]; dO = np.linalg.norm(O - v[j], axis=1).min()   # profil maks noktasinin en yakin O'ya uzakligi
    sh = ok & (dd >= 1.5) & (dd <= 2.5)
    return dict(pr=pr, r=rmx, dO=dO, shell=E[sh].max() if sh.any() else np.nan, acik=sh.sum() / max(((dd >= 1.5) & (dd <= 2.5)).sum(), 1), P=P, rc=rc)
SET = [(2.6, 45, 0.05), (2.8, 45, 0.05), (3.4, 45, 0.05), (2.6, 45, 0.10), (2.6, 45, 0.20), (2.6, 30, 0.05), (2.6, 60, 0.05)]
sat, PR = [], {}
for y in ('S60', 'V1P0', 'BB2'):
    d, Lc, o, Z, X = oku_cube(f'{W}/{y}_elf.cube')
    assert (Z[:38] == 83).all(), 'ilk 38 atom Bi degil'
    for ia in range(38):
        ad = 'Bi-I' if ia == 36 else 'Bi-II' if ia == 37 else 'fw'
        for (Rm, th, dr) in SET:
            q = olc(d, Lc, o, Z, X, ia, Rm, th, dr)
            sat.append((y, ia, ad, Rm, th, dr, q['pr'], q['r'], q['dO'], q['shell'], q['acik']))
            if (Rm, th, dr) == SET[0]: PR[(y, ia)] = q
print('yapi  site   Rm  th   dr  | belirginlik  r_maks  maks-O  | kabuk-maks  acik-oran   (Bi_tet satirlari; kafes Bi ozet asagida)')
for s in sat:
    if s[2] != 'fw': print('%-5s %-6s %.1f %3d %.2f | %.3f  %5.2f  %5.2f | %.3f  %.3f' % ((s[0], s[2]) + s[3:]))
for y in ('S60', 'V1P0', 'BB2'):
    for (Rm, th, dr) in SET[:5]:
        p = np.array([s[6] for s in sat if s[0] == y and s[2] == 'fw' and s[3:6] == (Rm, th, dr)])
        g = np.array([s[8] for s in sat if s[0] == y and s[2] == 'fw' and s[3:6] == (Rm, th, dr)])
        print('%-5s kafes Bi (36) Rm %.1f dr %.2f: belirginlik %.3f-%.3f (ort %.3f), maks-O %.2f-%.2f Å' % (y, Rm, dr, p.min(), p.max(), p.mean(), np.nanmin(g), np.nanmax(g)))
open(f'{D}/zn_elf_tr2.csv', 'w').write('yapi,site,ad,Rm,theta,dr,belirginlik,r_maks,maks_O,kabuk_maks,acik_oran\n' + '\n'.join(','.join(str(x) for x in s) for s in sat) + '\n')
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.5), sharey=True)
for ax, y in zip(axs, ('S60', 'V1P0', 'BB2')):
    rc = PR[(y, 36)]['rc']; F = np.array([PR[(y, i)]['P'] for i in range(36)])
    ax.axvspan(1.05, 1.65, color='#eeeeee', lw=0); ax.fill_between(rc, np.nanmin(F, 0), np.nanmax(F, 0), color='#999999', alpha=0.35, lw=0, label='framework Bi (range)')
    ax.plot(rc, PR[(y, 36)]['P'], color='#257de0', lw=1.4, label='Bi-I$_\\mathrm{tet}$'); ax.plot(rc, PR[(y, 37)]['P'], color='#f47230', lw=1.4, ls='--', label='Bi-II$_\\mathrm{tet}$')
    ax.set_title({'S60': 'O60 (S60)', 'V1P0': 'O59 (V1P0)', 'BB2': 'O58 (BB2)'}[y], fontsize=8.5); ax.set_xlabel('distance from Bi (Å)', fontsize=8); ax.tick_params(labelsize=7)
    ax.set_ylim(0, 1); [ax.spines[s_].set_visible(False) for s_ in ('top', 'right')]
axs[0].set_ylabel('max unmasked ELF', fontsize=8); h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, fontsize=7, frameon=False, loc='upper center', ncol=3, bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(rect=(0, 0, 1, 0.9)); fig.savefig(f'{D}/FigS2_Zn_ELF_TR2.png', dpi=300); plt.show()
