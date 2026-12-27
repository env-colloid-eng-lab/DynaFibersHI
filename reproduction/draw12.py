"""Replay manual marker picks on the native page 2 and 3 rasters.

Input is the arXiv:2605.16723v1 PDF.  Print the calibrated table to stdout.
The y readings below are pixels relative to the listed crop origins (downwards).
A 'pooled' y denotes a group of occluded symbols, not a separate measurement.
"""
import csv
import io
import math
import sys
import fitz
import numpy as np
from PIL import Image

# Each tuple is (local y, reading half-width in pixels, visibility).
# Plain numbers indicate clear symbols (default half-width 2 pixels).
def part(y, delta=4):
    return y, delta, "partial"

def pool(y, delta=8):
    return y, delta, "pooled"

# Ordered across Pe groups 10^2, 10^3, 10^4, 10^5, 10^6.
# Rows: dilute, four HI concentrations, four FD concentrations.
rows = {
    "1c": [
        [part(347.5),208.5,131.5,91.5,71.5],
        [part(359,3),231,163,137,132.5],
        [370.5,255,207,204,204.5],
        [392,304,293.5,298,300],
        [422.5,376.5,399,399.5,406],
        [part(325.5),part(194.5,6),pool(124),part(88.5,6),part(69.5,5)],
        [part(322),pool(192),pool(124),part(87.5),part(69.5)],
        [part(319,3),part(195,3),part(126.5,4),part(92,4),part(73,5)],
        [308.5,188,123,90,73]],
    "1d": [
        [part(201.5,4),273.5,350.5,435,519.5],
        [part(192.5,3),245.5,295,316.5,311.5],
        [181,224,239,221.5,216],
        [part(167.5),184.5,161.5,147.5,143.5],
        [154,151,103,100,92.5],
        [part(203,6),pool(282),part(361,5),part(450,3),547.5],
        [pool(205),part(282,5),part(364.5),444,528],
        [part(210.5),part(280),part(354.5),part(426.5,5),part(498,4)],
        [214.5,286,357,427,492]],
    "2c": [
        [part(759,6),part(663.5),568,471.5,375],
        [pool(757,10),part(655,5),part(549,3),430,297],
        [part(754,4),part(648,4),531.5,401.5,261.5],
        [part(749,5),part(638,4),part(509,3),371,230],
        [part(740.5),612.5,480,338,195.5],
        [pool(757,10),pool(663,9),pool(567),pool(469),pool(373)],
        [part(753,5),part(660,5),part(563,5),part(466.5,4),part(370,4)],
        [part(757,5),part(664,5),part(566,5),part(468,5),part(372,5)],
        [part(759,3),665,568.5,471,374.5]]
}
# page, raster size, crop origin, x tick centres at 10^0 ... 10^5, x of left
# spine, y tick centres and their values (log10 except for the linear S).
axes = {
    "1c":(2,(2768,2268),(232,1340),[134.4,282.9,431.4,579.9,728.5,877.0],
          90,[54,198,342,486,630,774],[1,.8,.6,.4,.2,0]),
    "1d":(2,(2768,2268),(1500,1340),[171.5,318.6,465.7,612.8,759.9,907.0],
          127,[234,502,770],[-1,-2,-3]),
    "2c":(3,(4216,2062),(0,1020),[282.8,452,621.2,790.4,959.6,1128.8],
          229,[278,567,855],[4,2,0])
}
metric = {"1c":"S","1d":"B","2c":"rho_over_Dr"}

def calibration(pdf,fig):
    page,size,(x0,y0),xt,x_left,yt,values = axes[fig]
    p=pdf[page-1]
    raster=pdf.extract_image(p.get_images()[0][0])["image"]
    im=Image.open(io.BytesIO(raster))
    if im.size!=size:
        raise ValueError("Expected the original arXiv:2605.16723v1 rasters")
    gray=np.asarray(im.convert("L"),float)[y0:,x0:]
    centers=[]
    for y in yt:
        # Take subpixel centroids of the dark major ticks inside the left axis.
        yy=np.arange(y-2,y+3)
        dark=255-gray[yy,x_left+4:x_left+10].mean(axis=1)
        if dark.max()<100:
            raise ValueError("Tick missing: check version and page")
        centers.append(np.average(yy,weights=dark))
    m,c=np.polyfit(centers,values,1)
    if np.max(np.abs((np.asarray(values)-c)/m-centers))>.3:
        raise ValueError("Tick calibration residual exceeded 0.3 pixels")
    xc=np.polyfit(np.arange(6),xt,1)
    def convert(y):
        q=m*y+c
        return q if fig=="1c" else 10**q
    return convert,xc

def main(path):
    writer=csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow("figure metric Pe Pe_axis nL3 model value read_low read_high status x_px y_px halfwidth_px".split())
    with fitz.open(path) as pdf:
        for fig,series in rows.items():
            transform,xc=calibration(pdf,fig)
            x0,y0=axes[fig][2]
            for j,row in enumerate(series):
                model="dilute" if j==0 else "HI" if j<=4 else "FD"
                n=0 if j==0 else (1.11,2.22,4.44,8.89)[(j-1)%4]
                for k,mark in enumerate(row,2):
                    pe=10**k
                    # FD abscissas are offset by ~0.08 decades.  At N=10
                    # this matches Dr_HI/Dr_FD for the same shear rate.
                    pex=pe*(3*math.log(5)/4 if model=="FD" else 1.)
                    x=x0+np.polyval(xc,math.log10(pex))
                    y,dy,status=mark if isinstance(mark,tuple) else (mark,2,"clear")
                    if not dy or transform(y-dy)<transform(y+dy):
                        raise ValueError("Incorrect axis direction or reading width")
                    writer.writerow([fig,metric[fig],pe,f"{pex:.9g}",n,model,
                        *(f"{transform(v):.7g}" for v in (y,y+dy,y-dy)),status,
                        f"{x:.1f}",f"{y0+y:.1f}",dy])
if __name__=="__main__":
    main(sys.argv[1])
