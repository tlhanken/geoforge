"""Model crust thickness vs CRUST1.0 by province on Earth's plates. Usage: crust_err.py [thick.f32]"""
import os as _os
_G = _os.path.abspath(_os.path.join(_os.path.dirname(__file__), '..', '..', '..')) + '/'
import sys, numpy as np
from PIL import Image
H,W=360,720
G=_G; KC=G+'target/known-cases/'; FX=G+'packages/rust/libs/pipeline/pipeline/tests/fixtures/'
r=np.array(Image.open(FX+'earth_etopo1_720x360.png')).astype(float)-12000
c1=np.kron(np.array(Image.open(FX+'earth_crust_thickness_360x180.png')).astype(float)/100,np.ones((2,2)))
th=np.fromfile(sys.argv[1] if len(sys.argv)>1 else KC+'tectonics_crust_thickness.f32','<f4').reshape(H,W).astype(float)
pv=np.fromfile(KC+'tectonics_provinces.f32','<f4').reshape(H,W).astype(int)
lat=90-(np.arange(H)+0.5)*0.5; A=np.cos(np.radians(lat))[:,None]*np.ones((1,W))
names={0:'CollisionOrogen',1:'PaleoOrogen',2:'AccrWedge',6:'VolcanicArc',7:'Forearc',9:'Craton',10:'Platform',11:'IntracratBasin',12:'Rift',13:'Extended',28:'OrogPlateau',29:'Foreland',30:'BasementUplift',3:'FloodBasalt'}
m0=(np.abs(lat)<60)[:,None]&(r>0)&(th>15)
print(f'{"province":16s} area%  CRUST1 model  bias  |err|')
tot=0
for k,n in names.items():
    m=m0&(pv==k); w=A[m]
    if w.sum()<A[m0].sum()*0.003: continue
    f=lambda x: np.average(x[m],weights=w)
    print(f'{n:16s} {100*w.sum()/A[m0].sum():5.1f}  {f(c1):5.1f} {f(th):5.1f} {f(th-c1):+5.1f} {f(np.abs(th-c1)):5.1f}')
w=A[m0]; print(f'{"all land":16s} 100.0  {np.average(c1[m0],weights=w):5.1f} {np.average(th[m0],weights=w):5.1f} {np.average((th-c1)[m0],weights=w):+5.1f} {np.average(np.abs(th-c1)[m0],weights=w):5.1f}')
