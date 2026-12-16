import numpy as np, cv2
D = '/home/claude/fig/v2/'
im = {a: cv2.imread(D + a + '.png') for a in ('S60', 'V1P0', 'BB2', 'AB1')}
def neutral_dark(x):
    x = x.astype(int); mx, mn = x.max(2), x.min(2)
    return ((mx < 170) & (mx - mn < 18)).astype(np.uint8) * 255
# line geometry from the image with least content
m = neutral_dark(im['AB1'])
L = cv2.HoughLinesP(m, 1, np.pi / 1440, threshold=400, minLineLength=600, maxLineGap=40)
L = np.array(L).reshape(-1, 4); segs = [tuple(int(v) for v in l) for l in L]
# merge near-duplicates by (angle, offset)
lines = []
for x1, y1, x2, y2 in segs:
    th = np.arctan2(y2 - y1, x2 - x1) % np.pi; n = np.array([-np.sin(th), np.cos(th)]); r = n @ np.array([x1, y1])
    for k in lines:
        if abs(((k['th'] - th + np.pi / 2) % np.pi) - np.pi / 2) < 0.01 and abs(k['r'] - r) < 8:
            k['pts'] += [(x1, y1), (x2, y2)]; break
    else: lines.append(dict(th=th, r=r, pts=[(x1, y1), (x2, y2)]))
print(len(segs), 'segments ->', len(lines), 'lines')
band = np.zeros(m.shape, np.uint8)
for k in lines:
    P = np.array(k['pts']); d = np.array([np.cos(k['th']), np.sin(k['th'])]); t = P @ d; c = P[np.argmin(t)], P[np.argmax(t)]
    c0 = c[0] - 30 * d; c1 = c[1] + 30 * d
    cv2.line(band, tuple(int(v) for v in c0), tuple(int(v) for v in c1), 255, 11)
    k['n'] = np.array([-np.sin(k['th']), np.cos(k['th'])])
for a, x in im.items():
    g = cv2.cvtColor(x, cv2.COLOR_BGR2GRAY).astype(float)
    mask = np.zeros(g.shape, np.uint8); out = x.copy()
    ys, xs = np.nonzero(band)
    for k in lines:
        n = k['n']; dist = np.abs(xs * n[0] + ys * n[1] - k['r'])
        sel = dist < 8; yy, xx = ys[sel], xs[sel]
        hsv = cv2.cvtColor(x[yy, xx][None], cv2.COLOR_BGR2HSV)[0].astype(int); hh, ss, vv = hsv[:, 0], hsv[:, 1], hsv[:, 2]
        opaque = (ss > 110) & (vv > 60) & ((hh < 8) | (hh > 168) | ((hh > 130) & (hh < 162)) | ((hh > 92) & (hh < 118)))
        dark = (dist[sel] < 6.5) & ~opaque     # whole line band, except opaque atoms/bonds/ELF that hide the line
        yy, xx = yy[dark], xx[dark]; s = (xx * n[0] + yy * n[1] - k['r'])          # signed distance to line
        o = 8.0
        def at(dx, dy):
            X = np.clip(np.round(xx + dx).astype(int), 0, g.shape[1] - 1); Y = np.clip(np.round(yy + dy).astype(int), 0, g.shape[0] - 1); return out[Y, X].astype(float)
        pa, pb = at(-(o + s) * n[0], -(o + s) * n[1]), at((o - s) * n[0], (o - s) * n[1])   # band edges along the normal
        w = ((s + o) / (2 * o))[:, None]
        out[yy, xx] = np.clip((1 - w) * pa + w * pb, 0, 255).astype(np.uint8)       # transverse linear interpolation
        mask[yy, xx] = 255
    cv2.imwrite(D + a + '_clean.png', out); print(a, 'masked px', int((mask > 0).sum()), 'left neutral-dark px', int((neutral_dark(out) > 0).sum()))
