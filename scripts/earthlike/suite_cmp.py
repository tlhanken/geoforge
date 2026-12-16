import json, os, sys
import numpy as np
OUT = os.environ.get('SUITE_DIR', 'earthlike-suite')
seeds=sys.argv[1].split(',')
def M(lbl):
    ms=[list(json.load(open(f'{OUT}/{lbl}-{s}.json')).values())[0] for s in seeds]
    prof=np.nanmean([m['inland_profile'] for m in ms],axis=0); b=np.mean([m['basins_Mkm2'] for m in ms],axis=0)
    return f"{lbl:7s} act {np.mean([m.get('active_coast',np.nan) for m in ms]):.2f} >1km {np.mean([m['above1km'] for m in ms]):.3f} mean {np.mean([m['mean_land'] for m in ms]):4.0f} | basins {np.round(b,1)} | big/land {np.mean([m['largest_of_land'] for m in ms]):.3f} big/cont {np.mean([m['largest_of_continent'] for m in ms]):.2f} | inland {' '.join(f'{x:4.0f}' for x in prof)}"
e=json.load(open(__import__('os').path.join(__import__('os').path.dirname(__file__), 'earth_reference.json')))
for l in sys.argv[2:]: print(M(l))
# Land 60S-60N by height band (%), its mean, and the L1 distance of the bands from Earth's.
print('hyps    mean |  0-200 200-500 500-1k  1-2k  2-4k   4k+ |  L1')
def H(lbl):
    ms=[list(json.load(open(f'{OUT}/{lbl}-{s}.json')).values())[0] for s in seeds]
    b=np.mean([m['bands'] for m in ms],axis=0)
    return f"{lbl:7s} {np.mean([m['mean_land_60'] for m in ms]):4.0f} | " + ' '.join(f'{x:6.1f}' for x in b) + f" | {np.abs(b-e['bands']).sum():4.1f}"
for l in sys.argv[2:]: print(H(l))
print(f"earth   {e['mean_land_60']:4.0f} | " + ' '.join(f'{x:6.1f}' for x in e['bands']))
print(f"earth   >1km {e['above1km']:.3f} mean {e['mean_land']:4.0f} | basins {e['basins_Mkm2']} | big/land {e['largest_of_land']:.3f} big/cont {e['largest_of_continent']:.2f} | inland {' '.join(f'{x:4.0f}' for x in e['inland_profile'])}")
