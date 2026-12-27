"""Digitize Fig. 2(e) of arXiv:2605.16723v1 from the embedded raster."""
import argparse
import csv
from io import BytesIO
from pathlib import Path

import fitz
import numpy as np
from PIL import Image
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

# (Pe, left edge) and (nL^3, MATLAB line color), in painting order.
PANELS = ((100, 202.27), (10000, 589.5), (1000000, 976.45))
COLORS = ((0, (0, 0, 0)), (1.11, (0, 114, 189)), (2.22, (217, 83, 25)),
          (4.44, (237, 177, 32)), (8.89, (126, 173, 48)))
# Pixel distances per unit on each axis and row at y=0 from the tick marks.
XUNIT, YUNIT, BASE = 110.59, 512.18, 800.85
# Starting guesses from inspection, in pixels. The optimizer fits both the
# knot spacing and every ordinate. Use explicit seeds near the steep peaks.
H = [[19.2, 22.10, 24.7, 28.9, 35.2],
     [12.49, 21.5, 29.3, 28.1, 30.25],
     [13.43, 11.60, 13.03, 10.79, 16.92]]
INIT = [
    [[762, 674, 365, 257, 350, 470], [767, 675, 407, 296], [770, 699, 420, 325],
     [770, 692, 411, 337], [778, 685, 384, 400]],
    [[795, 795, 748, 476, 225, 205], [796, 777, 677, 404, 312], [796, 778, 562, 309],
     [796, 786, 681, 351, 255, 417], [795, 774, 583, 211, 303]],
    [[798, 789, 690, 460, 155, 254], [798, 794, 777, 733, 621, 502, 426, 347, 335],
     [799, 796, 783, 747, 617, 481, 360, 277], [799, 796, 792, 783, 762, 708, 553, 402, 279, 186, 176],
     [798, 786, 768, 638, 304, 85, 187, 263]]]


def raster(pdf):
    with fitz.open(pdf) as doc:
        refs = [it[0] for it in doc[2].get_images() if it[2:4] == (4216, 2062)]
        if len(refs) != 1:
            raise ValueError('Expected the original page 3 raster from arXiv:2605.16723v1')
        im = Image.open(BytesIO(doc.extract_image(refs[0])['image']))
        return np.asarray(im.convert('RGB').crop((2700, 1070, 4216, 2062)))


def pixels(rgb, panel, curve, tolerance=50):
    """Exclude frames, text and black tick marks before fitting."""
    _, x0 = PANELS[panel]
    _, color = COLORS[curve]
    a = round(x0 + H[panel][curve]*.5) - 3
    b = round(x0 + 3.5*XUNIT) - 4
    region = rgb[70:799, a:b, :].astype(float)
    if curve:
        ink = np.sum((region-color)**2, axis=2) < tolerance**2
    else:
        ink = region.max(axis=2) < tolerance + 30
    y, x = np.nonzero(ink)
    x, y = x+a, y+70
    if not curve:
        side = (x < x0+9) | (x > x0+3.5*XUNIT-9)
        yticks = np.abs((y-BASE+.1*YUNIT) % (.2*YUNIT) - .1*YUNIT) < 2
        xticks = np.abs((x-x0+XUNIT/2) % XUNIT - XUNIT/2) < 2
        valid = ~(side & yticks | (y > 790) & xticks)
        x, y = x[valid], y[valid]
    if len(x) < 1000:
        raise ValueError('Unexpected plot location or color')
    return np.column_stack((x, y))


def project(params, x, y):
    """Local orthogonal projection onto the nearest of three segments."""
    x0, h = params[:2]
    ys = params[2:]
    j = np.floor((x-x0)/h-.5).astype(int)
    i = np.clip(j[:, None]+[-1, 0, 1], 0, len(ys)-2)
    dy = ys[i+1] - ys[i]
    rx = x[:, None]-x0-(i+.5)*h
    ry = y[:, None]-ys[i]
    alpha = np.clip((rx*h+ry*dy)/(h*h+dy**2), 0, 1)
    rx -= alpha*h
    ry -= alpha*dy
    k = np.arange(x.size), np.argmin(rx**2+ry**2, axis=1)
    return i[k], alpha[k], rx[k], ry[k]


def fit(points, panel, curve):
    _, x0 = PANELS[panel]
    h = H[panel][curve]
    x, y = points.T
    # Extend the last segment past the clipping frame during the fit only.
    xx = x0+h*(np.arange(int(3.5*XUNIT/h)+2)+.5)
    u, n = np.unique(x, return_counts=True)
    yy = np.interp(xx, u, np.bincount(x, weights=y)[u]/n)
    seed = INIT[panel][curve]
    yy[:len(seed)] = seed
    init = np.r_[x0, h, yy]
    # Anchor the origin to the ticks and weakly regularize undetermined nodes.
    prior = np.r_[8., .1, np.full_like(yy, .10)]

    def objective(p, jac=False):
        i, t, rx, ry = project(p, x, y)
        d = np.hypot(rx, ry)
        if not jac:
            return np.r_[d, (p-init)*prior]
        d = np.maximum(d, 1.e-8)
        a = np.zeros((x.size, p.size))
        a[:, 0] = -rx/d
        a[:, 1] = -(i+.5+t)*rx/d
        a[np.arange(x.size), i+2] = -(1-t)*ry/d
        a[np.arange(x.size), i+3] = -t*ry/d
        return np.vstack((a, np.diag(prior)))

    bounds = (np.r_[x0-1, h*.95, yy*0-19], np.r_[x0+1, h*1.05, yy*0+BASE])
    sol = least_squares(objective, init, lambda p: objective(p, True), bounds,
                        loss='soft_l1', f_scale=2, x_scale='jac', ftol=1e-7)
    if not sol.success:
        raise RuntimeError(sol.message)
    # A sensitivity diagnostic only. Pixel residuals are not independent.
    sensitivity = np.sqrt(np.diag(np.linalg.inv(sol.jac.T @ sol.jac)))[2:]
    return sol.x, sensitivity


def read(layers, panel, curve):
    """Flag hidden nodes. Require evidence on both sides for weak knots."""
    points = layers[curve]
    p, sensitivity = fit(points, panel, curve)
    x0, h = p[:2]
    yy = p[2:]
    k = np.arange(len(yy))
    xx = x0+(k+.5)*h
    lag = (k+.5)*h/XUNIT
    keep = lag < 3.5
    supported = keep & (sensitivity < 4)
    lo, hi = np.flatnonzero(supported)[[0, -1]]
    status = np.full(len(yy), 'unresolved', dtype='U10')
    status[lo:hi+1] = 'overlap'

    # For internal gaps with little direct support, the trace should run
    # under later strokes. Use those pixels to constrain the two segments.
    weak = np.flatnonzero(~supported & (k > lo) & (k < hi))
    if weak.size:
        cover = cKDTree(np.vstack(layers[curve:]))
        for j in weak:
            q = np.linspace(-1, 1, 81)
            candidates = np.arange(-40, 40.1, .5)
            y = np.interp(q+j, k, yy) + candidates[:, None]*(1-np.abs(q))
            x = np.broadcast_to(xx[j]+q*h, y.shape)
            dist = cover.query(np.stack((x, y), axis=2))[0]
            score = np.mean(dist**2, axis=1) + (candidates/20)**2
            yy[j] += candidates[np.argmin(score)]

    tree = cKDTree(points)
    c = np.clip(k[:, None] + np.linspace(-.5, .5, 31), 0, len(k)-1)
    path = np.stack((x0+(c+.5)*h, np.interp(c, k, yy)), axis=2)
    coverage = (tree.query(path)[0] < 2.5).mean(axis=1)
    near = tree.query(np.c_[xx, yy])[0]
    direct = (coverage >= .80) & (near <= 2) & (sensitivity < 2)
    status[direct & keep] = 'visible'
    pdf = (BASE-yy)/YUNIT
    pdf[status == 'unresolved'] = np.nan
    _, _, rx, ry = project(p, *points.T)
    p97 = np.percentile(np.hypot(rx, ry), 97)
    width = h/XUNIT
    area = np.nansum(pdf)*width
    if p97 > 3 or not .92 < area < 1.06 or np.nanmax(pdf) > 1.6:
        raise ValueError(f'Check digitization at {panel=}, {curve=}, {p97=}, {area=}')
    return lag[keep], pdf[keep], status[keep], width, p97


def extract(pdf, check=False):
    rgb = raster(pdf)
    rows = []
    diffs = []
    print('Pe nL3 width visible overlap unresolved AUC peak_x peak_y p97_px')
    for panel, (pe, _) in enumerate(PANELS):
        trials = [[pixels(rgb, panel, c, tol) for c in range(len(COLORS))]
                  for tol in ((50, 40, 60) if check else (50,))]
        layers = trials[0]
        for curve, (nl3, _) in enumerate(COLORS):
            lag, y, status, width, p97 = read(layers, panel, curve)
            counts = [sum(status == s) for s in ('visible', 'overlap', 'unresolved')]
            for alternative in trials[1:]:
                t2, y2, _, _, _ = read(alternative, panel, curve)
                # Compare like knot indices only, with no extrapolation.
                for t, z, flag, t_alt, z_alt in zip(lag, y, status, t2, y2):
                    if np.isfinite(z) and np.isfinite(z_alt):
                        diffs.append((flag, abs(t-t_alt), abs(z-z_alt)))
            peak = np.nanargmax(y)
            print(pe, nl3, f'{width:.5f}', *counts, f'{np.nansum(y)*width:.4f}',
                  f'{lag[peak]:.3f}', f'{y[peak]:.3f}', f'{p97:.2f}')
            for t, value, flag in zip(lag, y, status):
                density = '' if np.isnan(value) else f'{value:.6f}'
                rows.append([pe, nl3, f'{t:.6f}', density, flag, f'{width:.7f}'])
    if check:
        for criterion in ('visible', 'overlap'):
            errors = [(dt, dz) for flag, dt, dz in diffs if flag == criterion]
            print(criterion, 'p95 and max absolute changes in x and y',
                  np.percentile(errors, [95, 100], axis=0))
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdf', type=Path)
    parser.add_argument('out', type=Path, help='new .csv file')
    parser.add_argument('--check', action='store_true', help='also test adjusted RGB thresholds')
    args = parser.parse_args()
    rows = extract(args.pdf, args.check)
    with args.out.open('x', encoding='utf-8', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(['Pe', 'nL3', 'tau_star', 'pdf', 'status', 'bin_width'])
        writer.writerows(rows)
