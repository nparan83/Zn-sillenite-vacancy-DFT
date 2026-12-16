# assemble.py : 2x2 figure from the cleaned VESTA renders (v2/*_clean.png)
# (a) S60 ILDOS  (b) V1P0 ILDOS  (c) BB2 ELF  (d) AB1 ELF ; Bi-I left, Bi-II right (projected x from the cubes)
import cv2, numpy as np, sys
SRC = sys.argv[1] if len(sys.argv) > 1 else 'v2'   # v3 = VESTA re-export with unit cell hidden (no cleaning needed)
from PIL import Image, ImageDraw, ImageFont

P = [('S60', '(a)', 'S60, ILDOS'), ('V1P0', '(b)', 'V1P0, ILDOS'),
     ('BB2', '(c)', 'BB2, ELF'), ('AB1', '(d)', 'AB1, ELF')]
X0, X1, Y0, Y1 = 1610, 3400, 1203, 2148          # union content box (+40 px margin)
TOP, BOT, GAP = 120, 110, 40
FB = ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf', 84)
FR = ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf', 72)
# FS = ImageFont.truetype('/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf', 50)

def bi_x(img):
    h = cv2.cvtColor(img, cv2.COLOR_BGR2HSV)
    m = ((h[..., 0] > 135) & (h[..., 0] < 160) & (h[..., 1] > 120) & (h[..., 2] > 120)).astype(np.uint8)
    m = cv2.morphologyEx(m, cv2.MORPH_OPEN, np.ones((25, 25), np.uint8))   # drop thin bonds
    n, lab, st, c = cv2.connectedComponentsWithStats(m)
    big = sorted(range(1, n), key=lambda i: -st[i, 4])[:2]
    return sorted(c[i][0] for i in big)

tiles = []
for key, let, lab in P:
    im = cv2.imread('%s/%s_clean.png' % (SRC, key))[Y0:Y1, X0:X1]
    nw = (im.min(2) < 240).astype(np.uint8)                      # drop isolated specks (cell-corner leftovers)
    n, cc, st, _ = cv2.connectedComponentsWithStats(nw, connectivity=8)
    small = np.isin(cc, [i for i in range(1, n) if st[i, 4] < 400]); im[small] = 255
    print(key, 'specks removed:', int(small.sum()), 'px')
    xs = bi_x(im)
    t = Image.new('RGB', (X1 - X0, TOP + (Y1 - Y0) + BOT), 'white')
    t.paste(Image.fromarray(im[..., ::-1]), (0, TOP))
    d = ImageDraw.Draw(t)
    d.text((10, 10), let, fill='black', font=FB)
    d.text((150, 16), lab, fill='black', font=FR)
    for x, s in zip(xs, ('Bi-I', 'Bi-II')):
        d.text((x - d.textlength(s, font=FR) / 2, TOP + (Y1 - Y0) + 10), s, fill='black', font=FR)
    print(key, 'Bi sphere x:', ['%.0f' % v for v in xs])
    tiles.append(t)

w, h = tiles[0].size
F = Image.new('RGB', (2 * w + GAP, 2 * h + GAP), 'white')
for i, t in enumerate(tiles):
    F.paste(t, ((i % 2) * (w + GAP), (i // 2) * (h + GAP)))
F.save('Fig_ILDOS_ELF.png', dpi=(600, 600))
F.convert('RGB').save('Fig_ILDOS_ELF.jpg', quality=92, dpi=(600, 600))
print('size', F.size)
