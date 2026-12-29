"""Error mask: model height against ETOPO1, land surface (sea counts as 0), half-degree.
Writes a figure and prints the regions with the largest regional (~200 km) error."""
import sys, numpy as np, glob
ROOT = __import__('os').path.abspath(__import__('os').path.join(__import__('os').path.dirname(__file__), '..', '..'))
from scipy import ndimage
from PIL import Image
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
H,W=360,720
KC=__import__('os').path.join(ROOT, 'target/known-cases/')
FX=__import__('os').path.join(ROOT, 'packages/rust/libs/pipeline/pipeline/tests/fixtures/')
model=np.fromfile(KC+'tectonics_elevation.f32','<f4').reshape(H,W).astype(float)
real=np.array(Image.open(FX+'earth_etopo1_720x360.png')).astype(float)-12000.0
thick=np.fromfile(KC+'tectonics_crust_thickness.f32','<f4').reshape(H,W).astype(float)
c1=np.kron(np.array(Image.open(FX+'earth_crust_thickness_360x180.png')).astype(float)/100,np.ones((2,2)))
lat=90-(np.arange(H)+0.5)*0.5; lon=-180+(np.arange(W)+0.5)*0.5
LA,LO=np.meshgrid(lat,lon,indexing='ij'); A=np.cos(np.radians(LA))*(0.5*111.2)**2
zm,zr=np.clip(model,0,None),np.clip(real,0,None)
either=(model>0)|(real>0)
e=np.where(either,zm-zr,0.0)
band=np.abs(LA)<=60
# Regional error: area-weighted Gaussian mean of the signed error over land-or-coast cells, ~200 km.
def smooth(v,m,sig_deg=1.8):
    s=sig_deg*2
    num=ndimage.gaussian_filter(v*m*np.cos(np.radians(LA)),(s,s),mode=('nearest','wrap'))
    den=ndimage.gaussian_filter(m*np.cos(np.radians(LA)),(s,s),mode=('nearest','wrap'))
    return np.where(den>1e-6,num/np.maximum(den,1e-9),0.0)
reg=np.where(either,smooth(e,either.astype(float)),0.0)
raw_mae=(np.abs(e)*A)[either&band].sum()/A[either&band].sum()
reg_mae=(np.abs(reg)*A)[either&band].sum()/A[either&band].sum()
print(f"land (either) 60S-60N: mean |error| per cell {raw_mae:.0f} m; regional (~200 km) {reg_mae:.0f} m")
# Hotspots: connected regions where the regional error passes 300 m, ranked by error volume.
lab,n=ndimage.label((np.abs(reg)>300)&band&either,structure=np.ones((3,3)))
# wrap the dateline
for r in range(H):
    a,b=lab[r,0],lab[r,-1]
    if a and b and a!=b: lab[lab==b]=a
spots=[]
for k in range(1,n+1):
    m=lab==k
    if not m.any(): continue
    area=A[m].sum()
    if area<5e4: continue
    vol=(np.abs(reg)*A)[m].sum()
    w=A[m]
    spots.append(dict(k=k,area=area,vol=vol,sign=(reg*A)[m].sum()/area,em=(zr*A)[m].sum()/area,mm=(zm*A)[m].sum()/area,
        cr=(c1*A)[m].sum()/area,mt=(np.where(model>0,thick,np.nan)[m]*w).sum()/w.sum() if True else 0,
        lat=(LA*A)[m].sum()/area,lon=np.degrees(np.arctan2((np.sin(np.radians(LO))*A)[m].sum(),(np.cos(np.radians(LO))*A)[m].sum())),
        box=(LA[m].min(),LA[m].max(),LO[m].min(),LO[m].max())))
spots.sort(key=lambda s:-s['vol'])
tot=sum(s['vol'] for s in spots)
allvol=(np.abs(reg)*A)[either&band].sum()
print(f"{len(spots)} regions over 300 m hold {100*tot/allvol:.0f}% of the regional error")
print(f"{'#':>2} {'lat':>5} {'lon':>6} {'area Mkm2':>9} {'share':>5} {'bias m':>7} {'Earth m':>7} {'model m':>7} {'CRUST1':>6} {'model km':>8}  box")
for i,s in enumerate(spots[:20]):
    mt=(np.nan_to_num(thick)*A)[lab==s['k']].sum()/s['area']
    print(f"{i+1:2d} {s['lat']:5.1f} {s['lon']:6.1f} {s['area']/1e6:9.2f} {100*s['vol']/allvol:4.0f}% {s['sign']:+7.0f} {s['em']:7.0f} {s['mm']:7.0f} {s['cr']:6.1f} {mt:8.1f}  {s['box'][0]:.0f}..{s['box'][1]:.0f}N {s['box'][2]:.0f}..{s['box'][3]:.0f}E")
np.save('/tmp/errspots.npy',np.array([(s['lat'],s['lon']) for s in spots[:12]]))
# Figure: the mask (white = large regional error), and the signed version with the top spots numbered.
fig,axs=plt.subplots(2,1,figsize=(7.2,7.6))
mask=np.where(either,np.abs(reg),np.nan)
axs[0].imshow(np.where(either,np.clip(np.abs(reg),0,1500),np.nan),cmap='gray',vmin=0,vmax=1500,extent=[-180,180,-90,90])
axs[0].set_facecolor('#1d2a3a'); axs[0].set_title('Error mask: |regional height error| (white = 1.5 km or more)',fontsize=10)
im=axs[1].imshow(np.where(either,np.clip(reg,-1500,1500),np.nan),cmap='RdBu_r',vmin=-1500,vmax=1500,extent=[-180,180,-90,90])
axs[1].set_facecolor('#dddddd'); axs[1].set_title('Signed: red = model too high, blue = too low',fontsize=10)
for ax in axs:
    ax.set_ylim(-60,80); ax.tick_params(labelsize=7)
    for i,s in enumerate(spots[:12]):
        ax.text(s['lon'],s['lat'],str(i+1),color='#ffcc00' if ax is axs[0] else 'k',fontsize=8,fontweight='bold',ha='center',va='center')
fig.colorbar(im,ax=axs[1],fraction=0.025,label='m')
fig.savefig(sys.argv[1],dpi=110,bbox_inches='tight')
