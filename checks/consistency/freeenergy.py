"""Limit free energy of the capped transitive-edge model (memo 7, Theorem 8), fixed cap D.
psi(lam,theta) = -lam/2 + max_x Phi(x), x a distribution on {(k,t): k + 2t <= D},
Phi(x) = H(x) - sum x log(k! t!) + (mb/2) log(lam mb / e) + (tb/3) log(a^3 tb^2 / (2 e^2)),
mb = E k (ordinary half-edges), tb = E t (triangle slots), a = lam e^theta.
The max over x is a max over the family x ~ mu^k nu^t / (k! t!) (entropy maximisers for given means).
Limits: E/n -> mb/2 + tb, TE/n -> tb, triangles/n -> tb/3."""
import math, itertools, sys
import numpy as np
from scipy.optimize import minimize
def states(D): return [(k,t) for t in range(D//2+1) for k in range(D-2*t+1)]
def fam(lm,ln,D):
    S=states(D)
    lw=np.array([k*lm+t*ln-math.lgamma(k+1)-math.lgamma(t+1) for k,t in S])
    M=lw.max(); w=np.exp(lw-M); Xi=w.sum(); x=w/Xi
    K=np.array([k for k,t in S]); T=np.array([t for k,t in S])
    return x, math.log(Xi)+M, float(x@K), float(x@T)
def Phi(lm,ln,D,lam,a):
    x,lXi,mb,tb=fam(lm,ln,D)
    v=lXi-mb*lm-tb*ln
    if mb>1e-300: v+=mb/2*math.log(lam*mb/math.e)
    if tb>1e-300: v+=tb/3*(3*math.log(a)+2*math.log(tb)-math.log(2)-2)
    return v,mb,tb
def solve(D,lam,theta,starts=None):
    a=lam*math.exp(theta)
    best=[]
    starts=starts or [(i,j) for i in np.linspace(-4,3,8) for j in np.linspace(-8,4,13)]
    for s in starts:
        r=minimize(lambda z:-Phi(z[0],z[1],D,lam,a)[0],s,method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-13,'maxiter':4000})
        v,mb,tb=Phi(r.x[0],r.x[1],D,lam,a)
        best.append((v,mb,tb,tuple(r.x)))
    best.sort(key=lambda z:-z[0])
    top=best[0]
    # distinct local maxima with different tb
    locs=[]
    for b in best:
        if all(abs(b[2]-l[2])>1e-4 for l in locs): locs.append(b)
    return top,locs
if __name__=='__main__':
    lam=1.0
    print('D theta | mb tb | E/n TE/n T/n | #distinct local maxima (value, tb)')
    for D in (3,6):
        for theta in (0,0.5,1):
            top,locs=solve(D,lam,theta)
            v,mb,tb,_=top
            print(D,theta,'| %.4f %.4f | %.4f %.4f %.4f |'%(mb,tb,mb/2+tb,tb,tb/3),len(locs),[(round(l[0],5),round(l[2],4)) for l in locs[:3]])
