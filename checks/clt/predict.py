"""Limit predictions for the CLT check (memo 8).
Natural parameters: weight (e^b/n)^E (e^th n^{1/3})^TE 1{maxdeg<=D}; a = e^{b+th}.
Fixed D: stationary point of J(u,v) = Lambda_D(u,v) - e^{2u-b}/2 - sqrt(2) a^{-3/2} (2/3) e^{3v/2},
  i.e. mb(u,v) = e^{2u-b},  tb(u,v) = sqrt(2) a^{-3/2} e^{3v/2}.
grad chi = (mb/2+tb, tb) = limits of (E/n, TE/n); Hessian by central differences of grad chi.
D = inf: chi = e^b/2 + a^3/6, grad = (e^b/2 + a^3/2, a^3/2), Hessian [[e^b/2+3a^3/2, 3a^3/2],[3a^3/2, 3a^3/2]].
Finite-n corrections for large caps (B-classes): E[TE] ~ n a^3/2 + (5/4) a^5 n^{2/3} + (49/12) a^7 n^{1/3};
Var[TE] ~ n 3a^3/2 + 25 (1/4) a^5 n^{2/3} + 49 (7/12) a^7 n^{1/3}  (Poisson counts of diamonds and 5-vertex classes)."""
import math, numpy as np
from scipy.optimize import fsolve
def moments(u,v,D):
    S=[(k,t) for t in range(D//2+1) for k in range(D-2*t+1)]
    K=np.array([k for k,t in S],float); T=np.array([t for k,t in S],float)
    lw=K*u+T*v-np.array([math.lgamma(k+1)+math.lgamma(t+1) for k,t in S])
    w=np.exp(lw-lw.max()); x=w/w.sum(); return x@K, x@T
def stat_point(b,th,D,guess=None):
    a3=math.exp(3*(b+th))
    def F(z):
        u,v=z; mb,tb=moments(u,v,D)
        return [math.log(mb)-(2*u-b), math.log(tb)-(0.5*math.log(2)-0.5*math.log(a3)+1.5*v)]
    best=None
    for g in ([guess] if guess else [])+[(b,math.log(a3/2)),(0,0),(b,-2),(b,2),(-1,1)]:
        z,info,ier,msg=fsolve(F,g,full_output=True,xtol=1e-13)
        if ier==1 and max(abs(np.array(F(z))))<1e-10: best=z; break
    mb,tb=moments(best[0],best[1],D); return np.array([mb/2+tb,tb]),best
def grad_hess(b,th,D,h=1e-4):
    if D==math.inf:
        eb=math.exp(b); a3=math.exp(3*(b+th))
        return np.array([eb/2+a3/2,a3/2]), np.array([[eb/2+1.5*a3,1.5*a3],[1.5*a3,1.5*a3]])
    g0,z=stat_point(b,th,D); H=np.zeros((2,2))
    for i,(db,dt) in enumerate(((h,0),(0,h))):
        gp,_=stat_point(b+db,th+dt,D,tuple(z)); gm,_=stat_point(b-db,th-dt,D,tuple(z)); H[:,i]=(gp-gm)/(2*h)
    return g0,(H+H.T)/2
if __name__=='__main__':
    for D in (4,20,math.inf):
        for th in (0,0.5):
            g,H=grad_hess(0.0,th,D)
            print('D=%s th=%.1f  E/n %.5f TE/n %.5f | Hess [[%.4f %.4f][%.4f %.4f]]'%(D,th,g[0],g[1],H[0,0],H[0,1],H[1,0],H[1,1]))
