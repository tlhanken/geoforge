import json, os, sys
import numpy as np
OUT = os.environ.get('SUITE_DIR', 'earthlike-suite')
seeds=sys.argv[1].split(',')
def M(lbl):
    ms=[list(json.load(open(f'{OUT}/{lbl}-{s}.json')).values())[0] for s in seeds]
    prof=np.nanmean([m['inland_profile'] for m in ms],axis=0); b=np.mean([m['basins_Mkm2'] for m in ms],axis=0)
    return f"{lbl:7s} act {np.mean([m.get('active_coast',np.nan) for m in ms]):.2f} >1km {np.mean([m['above1km'] for m in ms]):.3f} mean {np.mean([m['mean_land'] for m in ms]):4.0f} | basins {np.round(b,1)} | big/land {np.mean([m['largest_of_land'] for m in ms]):.3f} big/cont {np.mean([m['largest_of_continent'] for m in ms]):.2f} | inland {' '.join(f'{x:4.0f}' for x in prof)}"
for l in sys.argv[2:]: print(M(l))
e=json.load(open(__import__('os').path.join(__import__('os').path.dirname(__file__), 'earth_reference.json')))
print(f"earth   >1km {e['above1km']:.3f} mean {e['mean_land']:4.0f} | basins {e['basins_Mkm2']} | big/land {e['largest_of_land']:.3f} big/cont {e['largest_of_continent']:.2f} | inland {' '.join(f'{x:4.0f}' for x in e['inland_profile'])}")
