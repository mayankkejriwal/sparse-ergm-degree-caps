"""Uniqueness of the maximiser in Theorem 8 (memo 8).
Checks the matrix inequality (MI): C(mu,nu) < diag(2 mb, 1.5 tb), where C is the covariance of (k,t) under
pi(k,t) ∝ mu^k nu^t/(k! t!) on {k+2t<=D}. Also reports
 r0 = lambda_max(diag(mb,tb)^-1/2 C diag(mb,tb)^-1/2)   (C <= diag(mb,tb) iff r0<=1)
 r1 = lambda_max(diag(2mb,1.5tb)^-1/2 C ...)            (MI iff r1<1)
 gap = spectral gap of the reversible birth-death chain on the knapsack (small D only)."""
import numpy as np, math, sys
def stats(lm, ln, D):
    S=[(k,t) for t in range(D//2+1) for k in range(D-2*t+1)]
    K=np.array([k for k,t in S],float); T=np.array([t for k,t in S],float)
    lw=K*lm+T*ln-np.array([math.lgamma(k+1)+math.lgamma(t+1) for k,t in S])
    w=np.exp(lw-lw.max()); x=w/w.sum()
    mb=x@K; tb=x@T
    C=np.array([[x@(K-mb)**2, x@((K-mb)*(T-tb))],[x@((K-mb)*(T-tb)), x@(T-tb)**2]])
    return S,x,mb,tb,C
def ratio(C,d):
    s=np.diag(1/np.sqrt(d)); return np.linalg.eigvalsh(s@C@s).max()
def gap(lm,ln,D):
    S,x,mb,tb,C=stats(lm,ln,D); idx={s:i for i,s in enumerate(S)}; N=len(S)
    mu,nu=math.exp(lm),math.exp(ln); Q=np.zeros((N,N))
    for (k,t),i in idx.items():
        for (dk,dt,r) in ((1,0,mu),(0,1,nu),(-1,0,k),(0,-1,t)):
            j=idx.get((k+dk,t+dt))
            if j is not None and r>0: Q[i,j]+=r; Q[i,i]-=r
    # symmetrise
    sq=np.sqrt(x); Ssym=(sq[:,None]*Q)/sq[None,:]; Ssym=(Ssym+Ssym.T)/2
    ev=np.sort(-np.linalg.eigvalsh(Ssym)); return ev[1]
if __name__=="__main__":
    worst1=(0,None); worst0=(0,None); mingap=(1e9,None)
    grid=np.linspace(-12,12,97)
    for D in list(range(2,21))+[25,30,40,60]:
        for lm in grid:
            for ln in np.linspace(-20,24,111):
                S,x,mb,tb,C=stats(lm,ln,D)
                if mb<1e-12 or tb<1e-12: continue
                r1=ratio(C,[2*mb,1.5*tb]); r0=ratio(C,[mb,tb])
                if r1>worst1[0]: worst1=(r1,(D,lm,ln,mb,tb))
                if r0>worst0[0]: worst0=(r0,(D,lm,ln,mb,tb))
            if D<=12:
                for ln in np.linspace(-20,24,23):
                    g=gap(lm,ln,D)
                    if g<mingap[0]: mingap=(g,(D,lm,ln))
        print(D,'worst r1 %.4f'%worst1[0],'worst r0 %.4f'%worst0[0],'min gap %.4f'%mingap[0],flush=True)
    print('worst r1',worst1); print('worst r0',worst0); print('min gap',mingap)
