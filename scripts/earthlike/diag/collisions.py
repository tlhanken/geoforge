"""Earth's past collisions: CRUST1 vs model thickness and Earth vs model height inside each belt."""
import os as _os
_G = _os.path.abspath(_os.path.join(_os.path.dirname(__file__), '..', '..', '..')) + '/'
import json, numpy as np
from PIL import Image
H,W=360,720
G=_G
KC=G+'target/known-cases/'; FX=G+'packages/rust/libs/pipeline/pipeline/tests/fixtures/'
r=np.array(Image.open(FX+'earth_etopo1_720x360.png')).astype(float)-12000
c1=np.kron(np.array(Image.open(FX+'earth_crust_thickness_360x180.png')).astype(float)/100,np.ones((2,2)))
L=lambda n: np.fromfile(KC+n+'.f32','<f4').reshape(H,W).astype(float)
import sys
e=L('tectonics_elevation') if len(sys.argv)<2 else np.fromfile(sys.argv[1],'<f4').reshape(H,W).astype(float)
th=L('tectonics_crust_thickness'); ca=L('tectonics_crust_age'); pl=L('tectonics_province_lift')
lat=np.radians(90-(np.arange(H)+0.5)*0.5); lon=np.radians(-180+(np.arange(W)+0.5)*0.5)
X=np.stack([np.cos(lat)[:,None]*np.cos(lon)[None,:],np.cos(lat)[:,None]*np.sin(lon)[None,:],np.sin(lat)[:,None]*np.ones((1,W))],-1)
def v(lo,la): lo,la=np.radians(lo),np.radians(la); return np.array([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)])
def seg_dist(a,b):
    n=np.cross(a,b); n/=np.linalg.norm(n)
    s=X@n; p=X-s[...,None]*n; p/=np.linalg.norm(p,axis=-1,keepdims=True)
    ang=np.arccos(np.clip(np.dot(a,b),-1,1))
    inside=(np.arccos(np.clip(p@a,-1,1))<=ang)&(np.arccos(np.clip(p@b,-1,1))<=ang)
    d=np.where(inside,np.arcsin(np.clip(np.abs(s),0,1)),np.minimum(np.arccos(np.clip(X@a,-1,1)),np.arccos(np.clip(X@b,-1,1))))
    return d*6371
d=json.load(open(FX+'earth_past_events.json'))
A=np.cos(lat)[:,None]*np.ones((1,W))
print(f'{"collision":34s} age  width cells  CRUST1 model  base   Earth  model   lift')
for f in d['features']:
    p=f['properties']
    if p['kind']!='collision': continue
    cs=f['geometry']['coordinates']
    dist=np.min([seg_dist(v(*cs[i]),v(*cs[i+1])) for i in range(len(cs)-1)],axis=0)
    m=(dist<=p['width_km']/2)&(c1>25)
    w=A[m]; f_=lambda a: np.average(a[m],weights=w)
    base=34+6*np.clip((ca-500)/2000,0,1)
    print(f"{p['name'][:34]:34s} {p['age_ma']:4.0f} {p['width_km']:5.0f} {m.sum():5d}  {f_(c1):5.1f} {f_(th):5.1f}  {f_(base):5.1f}  {f_(r):5.0f} {f_(e):6.0f} {f_(pl):5.2f}")
