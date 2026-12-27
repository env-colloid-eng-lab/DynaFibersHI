"""Replay the Fig. 2c symbol readings for Cunha et al., arXiv:2605.16723v1.

    python3 read2c.py article.pdf [--dest DIR]

Coordinates are native image pixel centres after moving the origin to
(0, 1020). The adopted readings are independent of the model curves.
"""
import argparse
import csv
import io
from math import log, log10
from pathlib import Path

import fitz
import numpy as np
from PIL import Image

CONCENTRATIONS = [1.11, 2.22, 4.44, 8.89]
SCALE = 3 * log(5) / 4


def partial(y, half=4):
    return y, half, 'partial'


def pool(y, half=8):
    return y, half, 'pooled'


# From left to right. Plain entries use +/- 2 native pixels. The decade
# readings at 100 ... 1e6 are shared with ../draw12.py after visual review.
# Pooled entries only locate a cluster, never a resolved symbol.
# The integers on the left are indices into CONCENTRATIONS.
MAIN = [
    ('dilute', None, [pool(841, 12), partial(801, 6), partial(759, 6),
                      partial(711, 4), partial(663.5), partial(616, 3),
                      568, 520, 471.5, 423, 375]),
    ('HI', 0, [pool(841, 12), pool(800, 10), pool(757, 10), partial(707, 6),
               partial(655, 5), partial(603, 4), partial(549, 3),
               491.5, 430, 364.5, 297]),
    ('HI', 1, [partial(832, 6), partial(799, 5), partial(754, 4),
               partial(702, 3), partial(648, 4), 592, 531.5, 468, 401.5, 332.5, 261.5]),
    ('HI', 2, [partial(830, 6), partial(796, 6), partial(749, 5), partial(695, 5),
               partial(638, 4), partial(575, 3), partial(509, 3), 441, 371, 301, 230]),
    ('HI', 3, [partial(818, 4), partial(789, 3), partial(740.5),
               679, 612.5, 548, 480, 409, 338, 266.5, 195.5]),
    ('FD', 0, [pool(837, 12), pool(757, 10), pool(663, 9), pool(567),
               pool(469), pool(373)]),
    ('FD', 1, [partial(837, 6), partial(753, 5), partial(660, 5),
               partial(563, 5), partial(466.5, 4), partial(370, 4)]),
    ('FD', 2, [pool(837, 12), partial(757, 5), partial(664, 5),
               partial(566, 5), partial(468, 5), partial(372, 5)]),
    ('FD', 3, [partial(837, 4), partial(759, 3), 665, 568.5, 471, 374.5]),
]

# Native x,y, estimated uncertainty (+/- pixels) and visibility. Do not
# infer stars hidden under the four coloured markers from Eq. 1 or Fig. 5.
INSET = [
    ('HI', 10, [(428.5, 340, 2), (523.5, 279.5, 2),
                (618, 222, 4, 'partial'), (713, 163.5, 2)]),
    ('NB', 10, [(334, 422, 3, 'partial'), (381, 382, 3, 'partial'),
                (475, 313, 3, 'partial'), (570, 252, 4, 'partial'),
                (665.5, 191, 3, 'partial'), (760, 124, 2)]),
    ('NB', 16, [(298.5, 447, 3), (345.5, 411, 3, 'partial'),
                (393.5, 374, 3, 'partial'), (440, 339, 5, 'partial'),
                (488.5, 305, 3, 'partial'), (534.5, 273, 4, 'partial'),
                (583, 242, 3, 'partial'), (631, 208, 3, 'partial'),
                (678.5, 172, 3, 'partial')]),
    ('NB', 25, [(272.5, 478, 3, 'partial'), (318.5, 431, 3, 'partial'),
                (367.5, 393, 3, 'partial'), (413.5, 353, 3, 'partial'),
                (461.5, 324, 3, 'partial'), (507.5, 292, 3, 'partial'),
                (556.5, 258, 4, 'partial'), (604, 224, 4, 'partial')])
]


def log_axis(gray, ticks, values):
    """Locate tick centres and regress pixels on log10(axis value)."""
    centres = []
    for tick in ticks:
        p = np.arange(tick - 2, tick + 3)
        weight = 255 - gray[p]
        if weight.max() < 70:
            raise ValueError(f'Missing tick near pixel {tick}')
        centres.append(np.average(p, weights=weight))
    powers = np.log10(values)
    scale, intercept = np.polyfit(powers, centres, 1)
    if np.max(np.abs(scale * powers + intercept - centres)) > 0.8:
        raise ValueError('Unexpected axis calibration')
    return scale, intercept


def to_data(axis, pixel):
    scale, intercept = axis
    return 10 ** ((pixel - intercept) / scale)


def ordinate(axis, y, dy):
    return [to_data(axis, p) for p in (y, y + dy, y - dy)]


def axes(pdf):
    with fitz.open(pdf) as doc:
        obj = next(im[0] for im in doc[2].get_images() if im[2:4] == (4216, 2062))
        raster = Image.open(io.BytesIO(doc.extract_image(obj)['image'])).convert('L')
    gray = np.asarray(raster, float)[1020:, :1360]
    main_x = log_axis(gray[40:44].mean(axis=0),
                      [283, 452, 621, 790, 959, 1128, 1298], 10. ** np.arange(7))
    main_y = log_axis(gray[:, 233:239].mean(axis=1), [278, 567, 855], [1e4, 1e2, 1])
    inset_x = log_axis(gray[60:63].mean(axis=0),
                       [315, 355, 385, 410, 432, 450, 465, 479, 574, 630,
                        669, 699, 724, 745, 764, 780, 794],
                       np.r_[np.arange(3, 10) / 10, np.arange(1, 11)])
    inset_y = log_axis(gray[:, 262:264].mean(axis=1),
                       [58, 71, 83, 98, 114, 134, 159, 190, 233,
                        308, 320, 332, 347, 363, 383, 407, 438, 483],
                       np.r_[np.arange(10, 0, -1) / 100, np.arange(9, 1, -1) / 1000])
    return main_x, main_y, inset_x, inset_y


def read_main(x_axis, y_axis):
    picked_x = [452, 536, 621, 705.5, 790, 874.5, 959, 1044, 1128.5, 1213, 1297.5]
    picked_fd = [465, 635, 804, 973, 1142, 1311]
    end_values = []
    rows = []
    for model, index, series in MAIN:
        fd = model == 'FD'
        n = 0 if model == 'dilute' else CONCENTRATIONS[index]
        for k, (x, symbol) in enumerate(zip(picked_fd if fd else picked_x, series, strict=True)):
            pe = 10 ** (1 + k / (1 if fd else 2))
            abscissa = pe * SCALE if fd else pe
            if abs(x_axis[0] * log10(abscissa) + x_axis[1] - x) > 2:
                raise ValueError('Inconsistent main-panel x coordinate')
            y, dy, status = symbol if isinstance(symbol, tuple) else (symbol, 2, 'clear')
            height = ordinate(y_axis, y, dy)
            rows.append([f'{pe:.12g}', f'{abscissa:.12g}', n, model,
                         *(f'{v:.7g}' for v in height), status])
            if pe == 1e6 and model == 'HI':
                end_values.append(height[0] / pe)
    return rows, end_values


def read_inset(x_axis, y_axis):
    rows = []
    colored = []
    for model, aspect, series in INSET:
        for j, (x, y, half, *flags) in enumerate(series):
            status = flags[0] if flags else 'clear'
            theta, lo, hi = [to_data(x_axis, p) for p in (x, x - half, x + half)]
            values = ordinate(y_axis, y, half)
            if model == 'HI':
                pe, n = 1_000_000, CONCENTRATIONS[j]
                colored.append(values[0])
                if not lo < n / log(aspect / 2) < hi:
                    raise ValueError('Inconsistent coloured inset marker')
            else:
                pe, n = '', f'{theta * log(aspect / 2):.6g}'
            rows.append([aspect, model, pe, n, *(f'{v:.7g}' for v in [theta, *values]),
                         status, f'{lo:.7g}', f'{hi:.7g}'])
    return rows, colored


def write(directory, name, header, data):
    with (directory / name).open('w', encoding='utf-8', newline='') as file:
        table = csv.writer(file, lineterminator='\n')
        table.writerow(header.split())
        table.writerows(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdf', type=Path)
    parser.add_argument('--dest', type=Path, default=Path('.'))
    args = parser.parse_args()
    mx, my, ix, iy = axes(args.pdf)
    points, main_values = read_main(mx, my)
    inset, inset_values = read_inset(ix, iy)
    args.dest.mkdir(exist_ok=True, parents=True)
    write(args.dest, 'paper2c.csv', 'Pe Pe_axis nL3 model value read_low read_high status', points)
    write(args.dest, 'inset2c.csv',
          'aspect model Pe nL3 theta value read_low read_high status theta_low theta_high', inset)
    print(f'{len(points)} main-panel records, {len(inset)} inset symbols')
    print('Inset vs. main at Pe=1e6 (%):', np.round(100*(np.divide(inset_values, main_values)-1), 2))


if __name__ == '__main__':
    main()
