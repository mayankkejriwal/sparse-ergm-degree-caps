"""Fit the capped transitive-edge model to one Karnataka layer/village (memo 10).
Natural parameters (beta, theta): weight (e^beta/n)^E (e^theta n^{1/3})^TE 1{maxdeg <= D}, D = observed max degree.
(1) closed-form fixed-cap estimator: solve grad chi_D(beta,theta) = (E/n, TE/n)   [memo 7 Cor. 10]
(2) MLE: E_P[s] = s_obs, by stochastic Newton iterations with the C sampler started at the observed graph."""
import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))  # repository root
import sys, os, json, math, subprocess, tempfile, numpy as np
sys.path.insert(0,_ROOT + '/checks/clt')
from scipy.optimize import fsolve
from predict import stat_point, grad_hess
from describe import classes
HERE=os.path.dirname(os.path.abspath(__file__))
def lam_of(b,n): eb=math.exp(b); return n*eb/(n+eb)
def run(A,b,th,D,burn,sweeps,seed,dump=None):
    n=A.shape[0]
    with tempfile.NamedTemporaryFile('w',suffix='.txt',delete=False) as f:
        for i,j in zip(*np.nonzero(np.triu(A))): f.write('%d %d\n'%(i,j))
        init=f.name
    cmd=[HERE+'/ergm_fit','-n',str(n),'-lam','%.10g'%lam_of(b,n),'-theta','%.10g'%th,'-m','te','-dcap',str(D),'-stopE','1e9',
         '-burn',str(burn),'-sweeps',str(sweeps),'-every','1','-seed',str(seed),'-init',init]
    if dump: cmd+=['-dump',dump]
    out=subprocess.run(cmd,capture_output=True,text=True).stdout
    os.unlink(init)
    s=np.array([[float(x) for x in l.split()[2:5]] for l in out.splitlines() if l.startswith('s ')])  # E T TE
    return s
def closed_form(n,E,TE,D):
    target=np.array([E/n,TE/n])
    def F(z):
        g,_=stat_point(z[0],z[1],D); return g-target
    best=None
    for g0 in ((0.5,0.5),(1,0),(1.5,1),(0,1.5),(2,-0.5)):
        try:
            z,info,ier,msg=fsolve(F,g0,full_output=True,xtol=1e-12)
            if ier==1 and np.max(np.abs(F(z)))<1e-8: best=z; break
        except Exception: pass
    return best
def mle(A,D,start,iters=12,seed=1):
    n=A.shape[0]; s_obs=np.array([A.sum()/2, None, None],dtype=object)
    E,TEo,T,_=classes(A); s_obs=np.array([E,TEo],float)
    P=np.array(start,float); hist=[]
    for k in range(iters):
        sw=300 if k<iters-3 else 1500
        S=run(A,P[0],P[1],D,200,sw,seed+k)
        s=S[:,[0,2]]; m=s.mean(0); C=np.cov(s.T)+1e-9*np.eye(2)
        step=np.linalg.solve(C,s_obs-m)          # Newton step: dE[s]/dP = Var(s)
        step=np.clip(step,-0.5,0.5)
        hist.append(dict(it=k,beta=P[0],theta=P[1],Es=m.tolist(),gap=(s_obs-m).tolist()))
        P=P+(0.7 if k<iters-3 else 1.0)*step
    return P,hist,s_obs
if __name__=='__main__':
    import vt
    v=int(sys.argv[1]); layer=sys.argv[2]
    mats=vt.load_wave2(); lay=[l for l in vt.LAYERS if l!='locleader']
    n,ms=mats[v]; A=(vt.union(ms,[lay.index(layer)])>0).astype(np.int8)
    E,TE,T,sizes=classes(A); D=int(A.sum(1).max())
    cf=closed_form(n,E,TE,D)
    print('village',v,layer,'n',n,'E',E,'TE',TE,'T',T,'D',D,'closed form',cf)
    P,hist,s_obs=mle(A,D,cf if cf is not None else (1,0))
    for h in hist: print(h)
    print('MLE',P)
