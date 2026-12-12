"""Closed depressions on land: priority-flood fill to the sea (seeded at sea cells), report filled depth."""
import os as _os
_G = _os.path.abspath(_os.path.join(_os.path.dirname(__file__), '..', '..', '..')) + '/'
import sys, heapq, numpy as np
from PIL import Image
H,W=360,720
FX=_G+'packages/rust/libs/pipeline/pipeline/tests/fixtures/'
def fill(z):
    f=z.copy(); done=np.zeros(z.shape,bool); h=[]
    for i in range(H):
        for j in range(W):
            if z[i,j]<=0: heapq.heappush(h,(max(z[i,j],0.0),i,j)); done[i,j]=True
    while h:
        v,i,j=heapq.heappop(h)
        for di in (-1,0,1):
            for dj in (-1,0,1):
                ii,jj=i+di,(j+dj)%W
                if 0<=ii<H and not done[ii,jj]:
                    done[ii,jj]=True; f[ii,jj]=max(z[ii,jj],v); heapq.heappush(h,(f[ii,jj],ii,jj))
    return f
r=np.array(Image.open(FX+'earth_etopo1_720x360.png')).astype(float)-12000
lat=90-(np.arange(H)+0.5)*0.5; lon=-180+(np.arange(W)+0.5)*0.5; A=np.cos(np.radians(lat))[:,None]*np.ones((1,W))
for name,z in (('Earth',r),)+tuple((p.split('=')[0],np.fromfile(p.split('=')[1],'<f4').reshape(H,W).astype(float)) for p in sys.argv[1:]):
    f=fill(z); d=f-z; land=z>0
    print(f'{name:8s} land in depressions >20 m deep: {100*A[land&(d>20)].sum()/A[land].sum():4.1f}%  mean fill over land {np.average(d[land],weights=A[land]):5.0f} m')
    np.save(f'/tmp/fill_{name}.npy',d)
    for n,la,lo in (('Tarim',39.5,83),('Qaidam',37,95),('Ordos',38,108),('Great Basin',40,-117),('Altiplano',-18,-68),('Chad',14,16),('Kalahari',-21,23),('Eyre',-28,137),('Caspian',42,50)):
        m=(np.abs(lat[:,None]-la)<=1.5)&(np.abs(lon[None,:]-lo)<=2)
        print(f'   {n:12s} z {np.mean(z[m]):6.0f}  fill {np.mean(d[m]):6.0f}')
