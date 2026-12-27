"""Manual symbol digitization and logarithmic calibration for arXiv:2605.16723v1.

python3 draw4.py ARTICLE.pdf > ref4.csv
Option --preview PATH.png renders the selected marker patches (not the article).
"""
import argparse
import csv
import io
import sys
import fitz
import numpy as np
from PIL import Image, ImageDraw

# Original XObject, pixel centres indexed from zero, y down.
Y0 = 989
# x (original pixel), and y ticks relative to Y0 (search within +/-2 pixels).
AXES = {
    '4c': ('eta_star', [603, 772, 942, 1111.5, 1281], 215, [203,535,867], 3),
    '4d': ('N1', [2033.5,2201,2368.5,2536,2703.5], 1651, [44,181,318,455,592,729,866], 4),
    '4e': ('-N2', [3437,3604.5,3771.5,3939.5,4106.5], 3054, [45,182,319,456,593,730,867], 3),
    'inset': ('eta_star', [877,977,1078,1179,1280], 849, [122,193,264,336,407], 1),
}
# Manually read ordinates in the enlarged original image, including the
# sub-pixel midpoints of crossed strokes or circular outlines. Tolerance
# includes tick location and marker centre. Blanks indicate occultation.
POINTS = {
    'dilute': {
        '4c': [None,None,(681.5,2),(793.5,2),(367.5,4,'inset')],
        '4d': [(480,4,'partial'),(393,3,'partial'),(296,3,'partial'),None,None],
        '4e': [(633,2),(654.5,2),(651.5,2),(666.5,2),(518,2)],
    },
    'HI': {
        '4c': [None,(562,3,'partial'),(655,2),(718,2),(751,2)],
        '4d': [(486,4,'partial'),(401,3,'partial'),(308,3,'partial'),None,(111,3,'partial')],
        '4e': [None,(545,2),(473,2),(414,2),(301,2)],
    }
}

def calibrate(image, axis):
    _,_,x,ys,tick0 = AXES[axis]
    measured = []
    for y in ys:
        weights = 255-image[y-2:y+3,x:x+2,:].mean(axis=(1,2))
        if weights.sum()<60:
            raise ValueError(f'missing tick {axis}, {y}')
        measured.append(y+np.average(np.arange(-2,3),weights=weights))
    powers=tick0-np.arange(len(ys))
    slope, intercept = np.polyfit(powers,measured,1)
    assert np.max(np.abs(measured-(intercept+slope*powers))) < .3
    return slope, intercept

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pdf')
    parser.add_argument('--preview')
    args = parser.parse_args()
    with fitz.open(args.pdf) as pdf:
        xref = next(i[0] for i in pdf[4].get_images() if i[2:4]==(4193,2039))
        original = Image.open(io.BytesIO(pdf.extract_image(xref)['image'])).convert('RGB')
    image = np.asarray(original)[Y0:]
    scale = {axis:calibrate(image, axis) for axis in AXES}
    w = csv.writer(sys.stdout,lineterminator='\n')
    w.writerow('series nL3 Pe panel metric value read_low read_high status x_px y_px tol_px'.split())
    if args.preview:
        overview = Image.new('RGB',(5*218,6*234),'white')
        draw = ImageDraw.Draw(overview)
    row = 0
    for group, panels in POINTS.items():
        for panel, pts in panels.items():
            for j, point in enumerate(pts):
                pe = 10**(j+2)
                y, tol, *label = point if point else (None,None,'obscured')
                status = label[0] if label else 'direct'
                axis = 'inset' if status=='inset' else panel
                metric, xs, *_ = AXES[axis]
                x = xs[j]
                values = ['','','']
                if point:
                    slope,origin=scale[axis]
                    factor = .215*pe**(2/3) if axis=='inset' else 1
                    values=[f'{factor*10**((yp-origin)/slope):.6g}' for yp in (y,y+tol,y-tol)]
                    assert image[round(y)-2:round(y)+3,round(x)-2:round(x)+3].min()<100
                w.writerow([group,0 if group=='dilute' else 1.11,pe,panel,metric,
                            *values,status,x,Y0+y if point else '',tol])
                if args.preview:
                    left,top=218*j,234*row
                    draw.text((left,top),f'{group}  {panel}  1e{j+2}  {status}',fill='black')
                    if point:
                        u,v=round(x),Y0+round(y)
                        patch=original.crop((u-25,v-25,u+26,v+26)).resize((204,204),0)
                        overview.paste(patch,(left,top+18))
                        mid=top+120+4*(y-round(y))
                        for dy in [0,-4*tol,4*tol]:
                            draw.line((left+2,mid+dy,left+(28 if dy else 42),mid+dy),
                                      fill='#ce1841',width=2)
            row+=1
    if args.preview: overview.save(args.preview)

if __name__=='__main__':
    main()
