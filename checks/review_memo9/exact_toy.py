"""Q3/Q4: exact law of (M,T) under the explicit lattice density of Section 4 with V and the gas dropped:
P(N) ∝ n!/prod N_j! * prod (k_j! t_j!)^{-N_j} * (M-1)!! rho^{M/2} * T!/((T/3)! 6^{T/3}) q^T,  N in Lambda_n.
(For D=2 there are no super-polymers at all, so Xi~=1 exactly; V(N) -> e^{-eta(x)} is smooth and cannot change
the sqrt(n) covariance.)  Compare Cov(M,T)/n with (C^-1 - W^-1)^-1, with and without the parity/divisibility lattice."""
import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))  # repository root
import sys, math, numpy as np
sys.path.insert(0,_ROOT + '/checks/clt')
from predict import stat_point
from math import lgamma
def run(D,b,th,ns):
    S=[(k,t) for t in range(D//2+1) for k in range(D-2*t+1)]
    K=np.array([k for k,t in S]); T=np.array([t for k,t in S])
    _,z=stat_point(b,th,D); u,v=z
    lf=np.array([lgamma(k+1)+lgamma(t+1) for k,t in S])
    lw=K*u+T*v-lf; pi=np.exp(lw-lw.max()); pi/=pi.sum()
    mb,tb=pi@K,pi@T
    C=np.array([[pi@(K-mb)**2,pi@((K-mb)*(T-tb))],[pi@((K-mb)*(T-tb)),pi@(T-tb)**2]]); W=np.diag([2*mb,1.5*tb])
    target=np.linalg.inv(np.linalg.inv(C)-np.linalg.inv(W))
    lam=np.linalg.eigvalsh(np.diag(1/np.sqrt(np.diag(W)))@C@np.diag(1/np.sqrt(np.diag(W)))).max()
    print("D=%d b=%.1f th=%.1f  target (C^-1-W^-1)^-1 = %s   lambda_max(W^-1/2 C W^-1/2)=%.3f"%(D,b,th,np.round(target.ravel(),5),lam))
    a=math.exp(b+th); tmax=D//2
    for n in ns:
        P=np.zeros((D*n+1,tmax*n+1)); P[0,0]=1.0
        for step in range(n):
            Q=np.zeros_like(P)
            Mlim=D*step+1; Tlim=tmax*step+1
            for j,(k,t) in enumerate(S):
                Q[k:k+Mlim,t:t+Tlim]+=pi[j]*P[:Mlim,:Tlim]
            P=Q
        Ms=np.arange(D*n+1)[:,None]; Ts=np.arange(tmax*n+1)[None,:]
        rho=math.exp(b)/n; q=a*n**(-2/3)
        lgM=np.vectorize(lgamma)
        logF=lgM(Ms+1.0)-lgM(Ms/2+1.0)-(Ms/2)*math.log(2)+(Ms/2)*math.log(rho)
        logG=lgM(Ts+1.0)-lgM(Ts/3+1.0)-(Ts/3)*math.log(6)+Ts*math.log(q)
        with np.errstate(divide='ignore'):
            L=np.log(P)+logF+logG-Ms*u-Ts*v   # undo the tilt: pi_j ∝ w_j mu^k nu^t
        res=[]
        for lat in (True,False):
            LL=L.copy()
            if lat: LL[(Ms%2!=0)|(Ts%3!=0)]=-np.inf
            w=np.exp(LL-LL.max()); w/=w.sum()
            EM=(w*Ms).sum(); ET=(w*Ts).sum()
            cov=np.array([[(w*(Ms-EM)**2).sum(),(w*(Ms-EM)*(Ts-ET)).sum()],[0,(w*(Ts-ET)**2).sum()]]); cov[1,0]=cov[0,1]
            res.append((cov/n, EM/n-mb, ET/n-tb))
        under=(P==0).sum()/P.size
        print("  n=%5d  Cov/n on Lambda_n %s | all (M,T) %s | rel err vs target %.2e | mean shift (M/n-mb,T/n-tb)=(%.4f,%.4f)"%(
            n,np.round(res[0][0].ravel(),5),np.round(res[1][0].ravel(),5),np.abs(res[0][0]-target).max()/np.abs(target).max(),res[0][1],res[0][2]))
    return target
run(2,0.0,0.0,(100,200,400,800,1600))
run(2,0.5,1.5,(100,200,400,800,1600))
run(3,0.0,0.5,(100,200,400,800))
run(4,0.0,0.0,(100,200,400,600))
