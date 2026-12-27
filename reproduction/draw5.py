"""Read Fig. 5 solid circles from the embedded JPEG in arXiv:2605.16723v1.
Usage: python3 draw5.py article.pdf > ref5.csv
"""
import csv
import io
import sys
import fitz
import numpy as np
from PIL import Image

# Calibrated axis box (left,right,top,bottom,minimum,maximum) in original image
# pixel centres.  Each horizontal axis runs from 0 to 2.
axes=[(256.5,1259,49.5,810.5,.75,1),(1530.5,2509,40.5,801,0,.035),
      (2767.5,3769.5,48.5,809.5,0,.25),(266.5,1246,1029.5,1789.5,0,.025),
      (1516,2534.5,1033.5,1794,0,60)]
# Manual initial guesses for circular marker centres, excluding triangles.
# Lower row of plots was viewed with a 1010 pixel top crop.
# Each subarray is blue, red, yellow, in rc/L order. No yellow point at 0.45.
ys=[
 [[69,89,111,157,212,222,252,271,277,278,290],[110,180,224,293,381,421,462,482,490,500,486],[208,None,435,545,650,693,739,759,763,775,773]],
 [[793,771,714,624,557,577,541,550,547,572,593],[729,625,542,467,360,354,381,391,416,419,442],[595,None,346,202,111,94,135,137,160,182,195]],
 [[792,775,760,728,682,670,645,625,619,614,599],[760,704,672,613,542,502,456,435,424,413,422],[681,None,489,399,304,266,213,194,187,171,172]],
 [[773,755,712,651,596,599,566,565,562,573,587],[725,644,579,508,409,388,386,387,399,402,417],[621,None,388,245,134,100,105,95,107,120,130]],
 [[780,750,692,583,522,533,505,511,504,535,557],[703,593,508,437,342,328,359,368,400,392,416],[557,None,325,196,100,108,144,154,172,188,215]],
]
X=[.35,.45,.50,.60,.75,.85,1.,1.10,1.20,1.25,1.35]
def refine(image, panel, color, index):
    xl,xr,yt,yb,ymin,ymax=axes[panel]
    x0=round(xl+X[index]*(xr-xl)/2)
    y0=ys[panel][color][index]+1010*(panel>=3)
    patch=image[y0-17:y0+18,x0-17:x0+18].astype(float)
    # JPEG edges retain luminance more accurately than chroma. Suppress
    # out-of-colour marks, e.g. a nearby orange triangle or a black axis.
    r,g,b=patch.transpose(2,0,1)
    hue=[b-r,r-g,np.minimum(2*(g-b),2*(r-140))][color]
    level=[86,116,176][color]
    coverage=np.clip((255-(.299*r+.587*g+.114*b))/(255-level),0,1)
    coverage*=np.clip((hue-3)/50,0,1)
    # Ignore the central stem. Prefer a well filled disk; a superposed
    # triangle, or the end of an error bar, can add ink on the outside.
    v,u=np.mgrid[-17:18,-17:18]
    ring=[10.5,11.7][panel>=3]
    mask=(abs(u)>=4)&(u*u+v*v<(ring+4)**2)
    disk=coverage[mask]
    candidates=[]
    for dx in [-.75,-.5,-.25,0,.25,.5,.75]:
        shifts=np.arange(-4.,4.1,.25)
        d=np.hypot(u[mask]-dx,v[mask]-shifts[:,None])
        template=np.clip(ring+.5-d,0,1)
        errors=template-disk
        cost=(np.where(errors<0,0.18,1.)*errors**2).sum(axis=1)+shifts**2*.35
        j=np.argmin(cost)
        candidates.append((cost[j],dx,shifts[j]))
    error,dx,dy=min(candidates)
    assert error<100,(panel,color,X[index],error)
    return ymax-(y0+dy-yt)/(yb-yt)*(ymax-ymin)

def main():
    with fitz.open(sys.argv[1]) as pdf:
        page=pdf[13]
        xref=next(im[0] for im in page.get_images() if im[2:4]==(3840,1943))
        image=np.asarray(Image.open(io.BytesIO(pdf.extract_image(xref)['image'])))
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['nrods','nL3','rc_over_L','Qxx','Qyy','Qzz','rho_over_gamma','eta_star'])
    for c,n in enumerate((30,60,120)):
        for j,cut in enumerate(X):
            if ys[0][c][j] is None:continue
            values=[refine(image,i,c,j) for i in range(5)]
            assert abs(sum(values[:3])-1)<.002,(n,cut,values)
            w.writerow([n,f'{n/27:.2f}',f'{cut:.2f}',
                        *[f'{v:.6f}' for v in values[:4]],f'{values[4]:.3f}'])
if __name__=='__main__':main()
