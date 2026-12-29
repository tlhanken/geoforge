"""Generated world: mean height and area share by province within inland-distance bins."""
import os as _os
_G = _os.path.abspath(_os.path.join(_os.path.dirname(__file__), '..', '..', '..')) + '/'
import sys, numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0,_G+'scripts/earthlike')
from world import load
d,f=load(sys.argv[1])
import json
kinds={int(k):v['kind'] for k,v in json.load(open(d+'/provinces.json'))['body']['data'].items()}
el=f('elevation'); pv=f('provinces','<u4')
H,W=el.shape; R=6371.0
lat=np.radians(90-(np.arange(H)+0.5)*180/H); lon=np.radians(-180+(np.arange(W)+0.5)*360/W)
LA,LO=np.meshgrid(lat,lon,indexing='ij'); s=max(1,W//720)
el2,LA2,LO2,pv2=el[::s,::s],LA[::s,::s],LO[::s,::s],pv[::s,::s]
land2=el2>0
xyz=np.stack([np.cos(LA2)*np.cos(LO2),np.cos(LA2)*np.sin(LO2),np.sin(LA2)],-1)
coast=~land2&(np.roll(land2,1,0)|np.roll(land2,-1,0)|np.roll(land2,1,1)|np.roll(land2,-1,1))
band=land2&(np.abs(LA2)<np.radians(60))
dist,_=cKDTree(xyz[coast]).query(xyz[band]); dist=2*np.arcsin(np.clip(dist/2,0,1))*R
w=np.cos(LA2[band]); e=el2[band]; p=np.array([kinds.get(int(k),'none') for k in pv2[band]])
names={0:'Collision',1:'Paleo',6:'Arc',7:'Forearc',9:'Craton',10:'Platform',11:'IntraBasin',12:'Rift',13:'Extended',28:'Plateau',29:'Foreland',30:'BasUplift',3:'FloodBas',19:'HotspotTr',2:'AccrW',8:'BackArc'}
BINS=[0,250,500,1000,1500,2000,5000]
for a,b in zip(BINS,BINS[1:]):
    m=(dist>=a)&(dist<b)
    if not m.any(): continue
    tot=w[m].sum()
    parts=[]
    for k in np.unique(p[m]):
        mk=m&(p==k); sh=w[mk].sum()/tot
        if sh>=0.04: parts.append(f'{k} {100*sh:.0f}%:{np.average(e[mk],weights=w[mk]):.0f}')
    print(f'{a:4d}-{b:<5d} area {100*tot/w.sum():4.1f}% mean {np.average(e[m],weights=w[m]):5.0f} | '+'  '.join(parts))
