"""Fit all 75 villages for chosen layers; goodness of fit on triangle structure (memo 10)."""
import sys, os, json, math, numpy as np, tempfile
from multiprocessing import Pool
import vt
from fit import closed_form, mle, run, classes
LAYERS=sys.argv[1].split(',')
OUT='fits.json'
mats=vt.load_wave2(); lay=[l for l in vt.LAYERS if l!='locleader']
def gstats(A):
    E,TE,T,sizes=classes(A); deg=A.sum(1)
    single=sum(1 for s in sizes if s==3)
    return dict(E=E,TE=TE,T=T,single_share=(3*single/TE if TE else 0.0),bigmax=max(sizes) if sizes else 0,
                nclass=len(sizes),dmax=int(deg.max()),degvar=float(deg.var()))
def edges_to_A(lines,n):
    A=np.zeros((n,n),np.int8)
    for l in lines:
        u,v=map(int,l.split()); A[u,v]=A[v,u]=1
    return A
def job(args):
    v,layer=args
    n,ms=mats[v]; A=(vt.union(ms,[lay.index(layer)])>0).astype(np.int8)
    D=int(A.sum(1).max()); obs=gstats(A)
    cf=closed_form(n,obs['E'],obs['TE'],D)
    P,hist,s_obs=mle(A,D,cf if cf is not None else (0.5,0.0),seed=1000*v)
    # final long run at the MLE: moments, Fisher information, GOF samples
    dump=tempfile.mktemp(suffix='.txt')
    S=run(A,P[0],P[1],D,300,2000,seed=7*v+1,dump=dump)
    s=S[:,[0,2]]; Cov=np.cov(s.T)
    lines=open(dump).read().split('# sample'); os.unlink(dump)
    sims=[]
    for blk in lines[1:][::100]:   # 20 graphs, 100 sweeps apart
        sims.append(gstats(edges_to_A(blk.strip().splitlines()[1:],n)))
    return dict(v=v,layer=layer,n=n,D=D,obs=obs,closed=None if cf is None else cf.tolist(),mle=P.tolist(),
                Es=s.mean(0).tolist(),Var=Cov.tolist(),sims=sims,last_gap=hist[-1]['gap'])
if __name__=='__main__':
    jobs=[(v,l) for l in LAYERS for v in sorted(mats)]
    with Pool(10) as p: res=p.map(job,jobs,chunksize=1)
    json.dump(res,open(OUT,'w'))
    print('done',len(res))
