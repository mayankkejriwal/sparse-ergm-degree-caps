"""Check (memo 9, Section 4): the CLT covariance S (C^-1 - W^-1)^-1 S^T equals the finite-difference Hessian of chi_D."""
import math, numpy as np
from predict import stat_point, grad_hess
for D in (2,3,4,6,10):
    for th in (-1,0,0.5,1.5):
        b=0.0; g,z=stat_point(b,th,D); u,v=z
        S_=[(k,t) for t in range(D//2+1) for k in range(D-2*t+1)]
        K=np.array([k for k,t in S_],float); T=np.array([t for k,t in S_],float)
        lw=K*u+T*v-np.array([math.lgamma(k+1)+math.lgamma(t+1) for k,t in S_]); w=np.exp(lw-lw.max()); x=w/w.sum()
        mb,tb=x@K,x@T; C=np.array([[x@(K-mb)**2,x@((K-mb)*(T-tb))],[x@((K-mb)*(T-tb)),x@(T-tb)**2]])
        W=np.diag([2*mb,1.5*tb]); S=np.array([[0.5,1],[0,1]])
        I=S@np.linalg.inv(np.linalg.inv(C)-np.linalg.inv(W))@S.T
        _,H=grad_hess(b,th,D)
        print('D=%2d th=%4.1f  formula %s  finite-diff %s  max rel diff %.1e'%(D,th,np.round(I.ravel(),4),np.round(H.ravel(),4),np.max(np.abs(I-H)/np.abs(H))))
