"""CRUST1.0 thickness by block age where the model's crust is its block's base (no roots, squeeze or stretch)."""
import os as _os
_G = _os.path.abspath(_os.path.join(_os.path.dirname(__file__), '..', '..', '..')) + '/'
import numpy as np, csv
from PIL import Image
H,W=360,720
FX=_G+'packages/rust/libs/pipeline/pipeline/tests/fixtures/'; KC=_G+'target/known-cases/'
c1=np.kron(np.array(Image.open(FX+'earth_crust_thickness_360x180.png')).astype(float)/100,np.ones((2,2)))
r=np.array(Image.open(FX+'earth_etopo1_720x360.png')).astype(float)-12000
th=np.fromfile(KC+'tectonics_crust_thickness.f32','<f4').reshape(H,W)
m=np.fromfile(KC+'tectonics_elevation.f32','<f4').reshape(H,W)
rows=list(csv.DictReader(open(FX+'earth_blocks.csv'))); img=np.array(Image.open(FX+'earth_blocks_720x360.png'))
age=np.full((H,W),np.nan); kind=np.full((H,W),'',object)
for i,rw in enumerate(rows): mm=img==i+1; age[mm]=float(rw['age_ma']); kind[mm]=rw['kind']
def ss(a,b,x): t=np.clip((x-a)/(b-a),0,1); return t*t*(3-2*t)
base=34+6*ss(500,2500,np.nan_to_num(age,nan=0))
lat=90-(np.arange(H)+0.5)*0.5; A=np.cos(np.radians(lat))[:,None]*np.ones((1,W))
plain=(r>0)&(np.abs(lat)[:,None]<70)&~np.isnan(age)&(np.abs(th-base)<0.3)
print(f"untouched land: {100*A[plain].sum()/A[(r>0)&~np.isnan(age)].sum():.0f}% of blocked land")
print(' kind     age bin     area%  CRUST1   model  Earth m  model m')
for k in ('terrane','craton','belt','any'):
    for a0,a1 in ((0,150),(150,300),(300,450),(450,600),(600,900),(900,1300),(1300,1800),(1800,2300),(2300,4000)):
        s=plain&(age>=a0)&(age<a1)&((kind==k) if k!='any' else True); w=A[s]
        if w.sum()<A[plain].sum()*0.01: continue
        print(f' {k:8s} {a0:4d}-{a1:<5d} {100*w.sum()/A[plain].sum():5.1f} {np.average(c1[s],weights=w):6.1f} {np.average(th[s],weights=w):6.1f} {np.average(r[s],weights=w):7.0f} {np.average(m[s],weights=w):7.0f}')
