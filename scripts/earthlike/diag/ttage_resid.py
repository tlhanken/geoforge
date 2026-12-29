"""Earth minus model by thermotectonic age, on the KC run's Earth (720x360)."""
import os as _os
_G = _os.path.abspath(_os.path.join(_os.path.dirname(__file__), '..', '..', '..')) + '/'
import sys, numpy as np
from PIL import Image
H,W=360,720
KC=_G+'target/known-cases/'; FX=_G+'packages/rust/libs/pipeline/pipeline/tests/fixtures/'
r=np.array(Image.open(FX+'earth_etopo1_720x360.png')).astype(float)-12000
m=np.fromfile(sys.argv[1] if len(sys.argv)>1 else KC+'tectonics_elevation.f32','<f4').reshape(H,W)
tt=np.fromfile(KC+'tectonics_thermotectonic_age.f32','<f4').reshape(H,W)
th=np.fromfile(KC+'tectonics_crust_thickness.f32','<f4').reshape(H,W)
c1=np.kron(np.array(Image.open(FX+'earth_crust_thickness_360x180.png')).astype(float)/100,np.ones((2,2)))
lat=90-(np.arange(H)+0.5)*0.5; A=np.cos(np.radians(lat))[:,None]*np.ones((1,W)); LA=lat[:,None]*np.ones((1,W))
sel=(r>0)&(m>-300)&(np.abs(LA)<60)&(th>=32)&(th<=41)
print('land, model crust 32-41 km (the flat isostatic segment), by thermotectonic age')
print(' age bin     area%   Earth   model  Earth-model  CRUST1')
bins=[0,30,65,100,150,200,250,300,400,550,800,1500,2500,4000]
for a0,a1 in zip(bins,bins[1:]):
    s=sel&(tt>=a0)&(tt<a1); w=A[s]
    if w.sum()<A[sel].sum()*0.003: continue
    print(f'{a0:5d}-{a1:<5d} {100*w.sum()/A[sel].sum():5.1f} {np.average(r[s],weights=w):7.0f} {np.average(m[s],weights=w):7.0f} {np.average(r[s]-m[s],weights=w):8.0f} {np.average(c1[s],weights=w):7.1f}')
