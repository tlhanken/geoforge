"""Earth vs model height by distance from the crust edge, both sides. Usage: edge_table.py LABEL=elev.f32 ..."""
import os as _os
_G = _os.path.abspath(_os.path.join(_os.path.dirname(__file__), '..', '..', '..')) + '/'
import sys, numpy as np, cv2
from PIL import Image
H,W=360,720
KC=_G+'target/known-cases/'; FX=_G+'packages/rust/libs/pipeline/pipeline/tests/fixtures/'
r=np.array(Image.open(FX+'earth_etopo1_720x360.png')).astype(float)-12000
one=np.kron(r.reshape(180,2,360,2).mean(axis=(1,3)),np.ones((2,2)))
cont=(one>-2000).astype(np.uint8)
lat=90-(np.arange(H)+0.5)*0.5; A=np.cos(np.radians(lat))[:,None]*np.ones((1,W))
def dist(m):
    return cv2.distanceTransform(np.pad(m,((0,0),(W//2,W//2)),mode='wrap'),cv2.DIST_L2,5)[:,W//2:W//2+W]*55.6*np.sqrt(np.cos(np.radians(lat)))[:,None]
din=dist(cont); dout=dist(1-cont)
band=(np.abs(lat)<60)[:,None]*np.ones((1,W),bool)
runs=[(a.split('=')[0],np.fromfile(a.split('=')[1],'<f4').reshape(H,W).astype(float)) for a in sys.argv[1:]]
print('side  d km      area%   Earth '+' '.join(f'{n:>9s}' for n,_ in runs)+'   land% Earth '+' '.join(f'{n[:7]:>7s}' for n,_ in runs))
for side,d,m0 in (('ocean',dout,band&(cont==0)),('cont',din,band&(cont>0))):
    bins=((0,60),(60,120),(120,180),(180,300)) if side=='ocean' else ((0,60),(60,120),(120,180),(180,240),(240,360),(360,600),(600,9999))
    for a,b in bins:
        s=m0&(d>=a)&(d<b); w=A[s]
        print(f'{side:5s} {a:4d}-{b:<5d} {100*w.sum()/A[band].sum():5.2f} {np.average(r[s],weights=w):7.0f} '+' '.join(f'{np.average(z[s],weights=w):9.0f}' for _,z in runs)+f'   {100*np.average(r[s]>0,weights=w):5.1f} '+' '.join(f'{100*np.average(z[s]>0,weights=w):7.1f}' for _,z in runs))
for lo,hi,name in ((-200,0,'shelf 0..-200'),(-2000,-200,'slope -200..-2000'),(0,99999,'land')):
    s=band
    print(f'{name:18s} Earth {np.average((r>=lo)&(r<hi),weights=A):.3f} '+' '.join(f'{n}:{np.average((z>=lo)&(z<hi),weights=A):.3f}' for n,z in runs))
