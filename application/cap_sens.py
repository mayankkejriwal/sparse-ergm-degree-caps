"""Sensitivity of the village MLE to the cap (memo 10): refit 15 villages per layer with D = observed max degree + 5 and + 15."""
import json, sys, numpy as np
import vt
from fit import mle
from multiprocessing import Pool
R=json.load(open('fits.json')); mats=vt.load_wave2(); lay=[l for l in vt.LAYERS if l!='locleader']
sub=[r for r in R if r['v']%5==1]
def go(r):
    n,ms=mats[r['v']]; A=(vt.union(ms,[lay.index(r['layer'])])>0).astype(np.int8)
    out=dict(v=r['v'],layer=r['layer'],D=r['D'],th0=r['mle'][1],b0=r['mle'][0])
    for extra in (5,15):
        P,h,_=mle(A,r['D']+extra,r['mle'],seed=99*r['v']); out['th+%d'%extra]=float(P[1]); out['b+%d'%extra]=float(P[0])
    return out
if __name__=='__main__':
    with Pool(8) as p: res=p.map(go,sub,chunksize=1)
    json.dump(res,open('cap_sens.json','w'))
    for layer in ('rel','borrowmoney'):
        rs=[x for x in res if x['layer']==layer]
        for e in (5,15):
            d=np.array([x['th+%d'%e]-x['th0'] for x in rs]); db=np.array([x['b+%d'%e]-x['b0'] for x in rs])
            print('%-12s D+%-2d: change in theta-hat median %.3f (range %.3f to %.3f); in beta-hat median %.3f'%(layer,e,np.median(d),d.min(),d.max(),np.median(db)))
