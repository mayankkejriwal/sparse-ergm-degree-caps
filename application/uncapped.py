"""What the fitted capped models do without the cap (memo 10): run each village's MLE with no cap,
from the observed graph and from a hub start; report E/n and max degree after burn-in."""
import json, sys, numpy as np, subprocess, tempfile, os, math
import vt
from fit import lam_of
from multiprocessing import Pool
R=json.load(open('fits.json')); mats=vt.load_wave2(); lay=[l for l in vt.LAYERS if l!='locleader']
def go(r):
    v=r['v']; n,ms=mats[v]; A=(vt.union(ms,[lay.index(r['layer'])])>0).astype(np.int8)
    out={}
    for start in ('obs','hub'):
        with tempfile.NamedTemporaryFile('w',suffix='.txt',delete=False) as f:
            for i,j in zip(*np.nonzero(np.triu(A))): f.write('%d %d\n'%(i,j))
            init=f.name
        cmd=['./ergm_fit','-n',str(n),'-lam','%.10g'%lam_of(r['mle'][0],n),'-theta','%.10g'%r['mle'][1],'-m','te',
             '-dcap','1000000','-stopE','1e9','-burn','300','-sweeps','300','-every','10','-seed',str(v)]
        cmd+=(['-init',init] if start=='obs' else ['-inithub'])
        o=subprocess.run(cmd,capture_output=True,text=True).stdout; os.unlink(init)
        S=np.array([[float(x) for x in l.split()[2:8]] for l in o.splitlines() if l.startswith('s ')])
        out[start]=dict(En=float(S[:,0].mean()/n),dmax=float(S[:,5].mean()),TEn=float(S[:,2].mean()/n))
    return dict(v=v,layer=r['layer'],n=n,obsEn=r['obs']['E']/n,obsdmax=r['obs']['dmax'],**out)
if __name__=='__main__':
    with Pool(10) as p: res=p.map(go,R,chunksize=1)
    json.dump(res,open('uncapped.json','w'))
    for layer in sorted(set(x['layer'] for x in res)):
        rs=[x for x in res if x['layer']==layer]
        f=lambda s,k: np.median([x[s][k] for x in rs])
        print('== %s: observed E/n median %.2f, max degree median %.0f (n median %.0f)'%(layer,np.median([x['obsEn'] for x in rs]),np.median([x['obsdmax'] for x in rs]),np.median([x['n'] for x in rs])))
        for s in ('obs','hub'):
            big=sum(1 for x in rs if x[s]['dmax']>0.5*x['n'])
            print('   no cap, start=%s: E/n median %.2f (max %.2f), max degree median %.0f; villages with a hub of degree > n/2: %d/%d'%(s,f(s,'En'),max(x[s]['En'] for x in rs),f(s,'dmax'),big,len(rs)))
