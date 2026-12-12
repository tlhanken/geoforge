"""Regional |error| by continent and named spots across saved Earth-run dumps."""
import os as _os
_G = _os.path.abspath(_os.path.join(_os.path.dirname(__file__), '..', '..', '..')) + '/'
import sys, numpy as np, cv2
from PIL import Image
H,W=360,720
FX=_G+'packages/rust/libs/pipeline/pipeline/tests/fixtures/'
r=np.array(Image.open(FX+'earth_etopo1_720x360.png')).astype(np.float32)-12000
S=[a.split('=') for a in sys.argv[1:]]
Z=[np.fromfile(p,'<f4').reshape(H,W) for _,p in S]
lat=90-(np.arange(H)+0.5)*0.5; lon=-180+(np.arange(W)+0.5)*0.5
A=np.cos(np.radians(lat))[:,None]*np.ones((1,W)); LA=lat[:,None]*np.ones((1,W)); LO=lon[None,:]*np.ones((H,1))
def sm(x,m):
    s=200/(40030/W)/2.355
    return cv2.GaussianBlur(np.where(m,x,0).astype(np.float32),(0,0),s)/np.maximum(cv2.GaussianBlur(m.astype(np.float32),(0,0),s),1e-3)
E=[sm(z-r,(r>0)|(z>0)) for z in Z]
regs={'North America':(15,60,-170,-50),'South America':(-56,13,-82,-34),'Africa':(-35,37,-18,52),'Europe':(36,60,-10,40),'Asia':(5,60,40,150),'Australia':(-40,-10,112,155),'all land':(-60,60,-180,180)}
print(f"{'regional |err|':16s}"+''.join(f'{n:>10s}' for n,_ in S))
for n,(la0,la1,lo0,lo1) in regs.items():
    m=(r>0)&(LA>=la0)&(LA<=la1)&(LO>=lo0)&(LO<=lo1)
    print(f'{n:16s}'+''.join(f'{np.average(np.abs(e)[m],weights=A[m]):10.0f}' for e in E))
spots=[('Paraná LIP',-22.8,-54.9),('Parnaíba',-8.5,-45.5),('Paraná N',-15,-52),('Amazonas',-2.8,-53),('Canning',-19.9,124.8),('Columbia R',45,-117.4),('NE Iran',35.9,59.8),('Verkhoyansk N',70.7,129.3),('Brooks W',67.2,-157.3),('Congo',-0.7,17.2),('W Siberia',60,72),('Ethiopia',7.5,38),('Mongolia',47,102),('Deccan',19,76),('S Africa',-19.2,24.5),('Song Ma',21,104.5),('Qinling',33,110)]
print(f"\n{'height, m':16s} {'Earth':>6s}"+''.join(f'{n:>10s}' for n,_ in S))
for n,la,lo in spots:
    i=int((90-la)*2); j=int((lo+180)*2); s=(slice(i-3,i+4),slice(j-3,j+4))
    print(f'{n:16s} {r[s].mean():6.0f}'+''.join(f'{z[s].mean():10.0f}' for z in Z))
