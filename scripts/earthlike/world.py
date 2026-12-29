import numpy as np,json,glob,sys
def load(world):
    d=glob.glob(f'{world}/bodies/**/products',recursive=True)[0]
    def f(n,t='<f4'):
        meta=json.load(open(f'{d}/{n}.json')); g=meta['body']['grid']; return np.fromfile(f'{d}/{n}.bin',t).reshape(g['height'],g['width'])
    return d,f
