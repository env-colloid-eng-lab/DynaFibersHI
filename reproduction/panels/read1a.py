"""Digitize Fig. 1(a) of arXiv:2605.16723v1 as relative density on a disk.

Only the numbers and calibration metadata are saved. No original images or PDF
are included. A right-handed orthographic camera maps the paper's x,y,z onto
screen right, screen up and the direction toward the observer.
"""
import argparse
from io import BytesIO
from pathlib import Path

import fitz
import numpy as np
from PIL import Image
from scipy.ndimage import label, map_coordinates
from scipy.optimize import minimize
from scipy.spatial import cKDTree

PE = np.array([10, 1000, 1000000])
NL3 = np.array([0., 1.11, 4.44])
ANGLES = np.array([40., 30.])
RMAX = 0.97
CROP = 145


def camera(azimuth, elevation):
    a, e = np.deg2rad([azimuth, elevation])
    return np.array([[np.sin(a), 0, -np.cos(a)],
                     [-np.cos(a)*np.sin(e), np.cos(e), -np.sin(a)*np.sin(e)],
                     [np.cos(a)*np.cos(e), np.sin(e), np.sin(a)*np.cos(e)]])


def raster(pdf):
    with fitz.open(pdf) as doc:
        refs = [item[0] for item in doc[1].get_images() if item[2:4] == (2768, 2268)]
        if len(refs) != 1:
            raise ValueError('Expected the original embedded page 2 image from arXiv:2605.16723v1')
        im = Image.open(BytesIO(doc.extract_image(refs[0])['image']))
        return np.asarray(im.convert('RGB'))


def inverse_bar(rgb):
    # Border lines at x=307 and 1330. Avoid them and the ticks at the bottom.
    pos = np.arange(309, 1329)
    lut = rgb[1243:1262, pos, :].mean(axis=0)
    if not (lut[0, 2] > 120 and lut[-1, 0] > 120 and lut[len(pos)//2, 1] > 240):
        raise ValueError('Color scale not found')
    # A 3-pixel smooth reduces JPEG noise on the one-dimensional color bar.
    lut[1:-1] = (lut[:-2]+lut[1:-1]+lut[2:])/3
    tree = cKDTree(lut)
    log10_ratio = 3*((pos-307)/1023-1)

    def convert(colors):
        error, index = tree.query(colors)
        return log10_ratio[index], error
    return convert


def disk(patch):
    """Fit center and radius via chromatic connected-component area."""
    components, _ = label(np.ptp(patch, axis=2) > 62)
    index = components[CROP, CROP]
    y, x = np.where(components == index)
    radius = np.sqrt(len(x)/np.pi)
    if not index or not 130 < radius < 134:
        raise ValueError('Unexpected circle mask or dimensions')
    return x.mean(), y.mean(), radius


def read(rgb, x0, y0, screen, convert):
    """Bilinear RGB sampling at regular positions, then color-bar inversion."""
    col, row = x0-CROP, y0-CROP
    patch = rgb[row:row+2*CROP+1, col:col+2*CROP+1].astype(float)
    x, y, r = disk(patch)

    def sample(u, v):
        coords = [y-r*v, x+r*u]
        colors = np.column_stack([map_coordinates(ch, coords, order=1)
                                  for ch in patch.transpose(2, 0, 1)])
        return convert(colors)

    ratio, residual = sample(screen[:, 0], screen[:, 1])
    if np.percentile(residual, 95) > 15:
        raise ValueError('Unexpected color mismatch')

    # Independent geometric check, without modifying the reported densities.
    # Assuming the ensemble is symmetric under z reflection and p -> -p,
    # compare grid points and their reflected partners on the visible side.
    def loss(angles):
        basis = camera(*angles)
        reflected = (screen @ basis) * [1, 1, -1]
        u, v, w = (reflected @ basis.T).T
        valid = w*w >= 1-RMAX**2
        sign = np.sign(w[valid])
        mirror, _ = sample(u[valid]*sign, v[valid]*sign)
        return np.mean(np.abs(ratio[valid]-mirror))

    # Independent fits serve as rough diagnostics, not per-panel reorientation.
    fit = minimize(loss, ANGLES, method='Nelder-Mead',
                   options=dict(xatol=.02, fatol=1.e-5, maxiter=100))
    if not fit.success:
        raise ValueError('Camera diagnostic failed')
    return (10**ratio, residual, [col+x, row+y], r, fit.x, loss(ANGLES))


def extract(pdf):
    rgb = raster(pdf)
    convert = inverse_bar(rgb)
    u = np.linspace(-1, 1, 61)
    v = u.copy()
    U, V = np.meshgrid(u, v)
    r2 = U*U+V*V
    valid = r2 <= RMAX**2
    screen = np.stack([U, V, np.sqrt(np.clip(1-r2, 0, 1))], axis=-1)
    basis = camera(*ANGLES)
    xyz = screen @ basis
    xyz[r2 > 1 + 1.e-12] = np.nan
    shape = (len(NL3), len(PE))
    psi = np.full(shape+U.shape, np.nan)
    errors = psi.copy()
    centers = np.zeros(shape+(2,))
    radii = np.zeros(shape)
    fits = np.zeros_like(centers)
    mae = np.zeros(shape)
    for i, y in enumerate([242, 621, 997]):
        for j, x in enumerate([390, 795, 1196]):
            val, err, centers[i,j], radii[i,j], fits[i,j], mae[i,j] = read(
                rgb, x, y, screen[valid], convert)
            psi[i,j][valid] = val
            errors[i,j][valid] = err
    return dict(psi=psi, u=u, v=v, Pe=PE, nL3=NL3, xyz=xyz, basis=basis,
                angles_deg=ANGLES, center_px=centers, radius_px=radii,
                rgb_error=errors, fitted_deg=fits, symmetry_log10_mae=mae)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdf', type=Path)
    parser.add_argument('out', type=Path, help='new .npz file')
    args = parser.parse_args()
    result = extract(args.pdf)
    with args.out.open('xb') as out:
        np.savez_compressed(out, **result)
    print('Valid samples per disk:', np.isfinite(result['psi'][0, 0]).sum())
    print('Median camera diagnostic in degrees:', np.median(result['fitted_deg'], axis=(0, 1)))
    print('RGB residual, median and p95:', np.nanpercentile(result['rgb_error'], [50, 95]))
