"""Section 7 claim: 'A moment estimator built on grad chi_D needs the diamond correction. The fixed-cap version is the
h_n term.'  Lemma 14.5 also moves the centre N* by O(n^{2/3}) (the gas tilts the type law), which shifts E[M], E[T]
at the same order as h_n.  Leading-order gas: L_n(N) ~ n^{2/3} l(N/n), l(x) = (a^5/4) p3(x)^2 p2(x)^2 (diamonds),
h_n = d/dzeta log Xi~ = 5 n^{2/3} l.  Centre: maximise Phi(x) + n^{-1/3} l(x).
Predicted excess of (E/n, TE/n) over grad chi = S*(dm,dt) [type shift] + 5 n^{-1/3} l (1,1) [h_n].
Compare with memo 8 / checks/clt/analyse_out.txt simulation excesses at D=4."""
import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))  # repository root
import sys, math, numpy as np
sys.path.insert(0,_ROOT + '/checks/clt')
from predict import stat_point
from scipy.optimize import minimize
D=4
S_=[(k,t) for t in range(D//2+1) for k in range(D-2*t+1)]
K=np.array([k for k,t in S_],float); T=np.array([t for k,t in S_],float)
lf=np.array([math.lgamma(k+1)+math.lgamma(t+1) for k,t in S_]); spare=D-K-2*T
def Phi(x,b,th):
    a=math.exp(b+th); mb=x@K; tb=x@T
    return -(x*np.log(x)).sum()-x@lf+(mb/2)*math.log(math.exp(b)*mb/math.e)+(tb/3)*math.log(a**3*tb**2/(2*math.e**2))
def ell(x,b,th):
    a=math.exp(b+th); return a**5/4*x[spare>=3].sum()**2*x[spare>=2].sum()**2
def argmax(f,x0):
    r=minimize(lambda y: -f(np.exp(y-y.max())/np.exp(y-y.max()).sum()), np.log(x0), method='BFGS',options={'gtol':1e-11})
    y=r.x; w=np.exp(y-y.max()); return w/w.sum()
Smat=np.array([[0.5,1],[0,1]])
sim={(4000,0):(0.7023,0.2702),(16000,0):(0.6994,0.2659),(4000,0.5):(0.9792,0.6370),(16000,0.5):(0.9734,0.6288)}
lim={(4000,0):(0.6945,0.2590),(16000,0):(0.6943,0.2589),(4000,0.5):(0.9637,0.6157),(16000,0.5):(0.9635,0.6155)}
print("excess = value/n - grad chi_D;   all in units of 1e-3")
for (n,th) in sim:
    b=math.log(1/(1-1/n))
    g,z=stat_point(b,th,D); u,v=z
    lw=K*u+T*v-lf; xs=np.exp(lw-lw.max()); xs/=xs.sum()
    eps=n**(-1/3)
    xn=argmax(lambda x: Phi(x,b,th)+eps*ell(x,b,th), xs)
    x0=argmax(lambda x: Phi(x,b,th), xs)
    dmt=np.array([xn@K-x0@K, xn@T-x0@T])
    shift=Smat@dmt
    hn=5*eps*ell(x0,b,th)
    obs=np.array(sim[(n,th)])-np.array(lim[(n,th)])
    print("n=%5d th=%.1f  h_n/n term (%.2f,%.2f)  type-shift term (%.2f,%.2f)  total (%.2f,%.2f)  observed (%.2f,%.2f)   [E-TE: shift %.2f obs %.2f]"%(
        n,th,1e3*hn,1e3*hn,1e3*shift[0],1e3*shift[1],1e3*(hn+shift[0]),1e3*(hn+shift[1]),1e3*obs[0],1e3*obs[1],1e3*(shift[0]-shift[1]),1e3*(obs[0]-obs[1])))

print("\nRepair check: correction = n^{2/3} * total derivative d/dP [ l_P(x*(P)) ] (envelope), vs h_n + type shift above")
for (n,th) in sim:
    b=math.log(1/(1-1/n)); eps=n**(-1/3)
    def G(bb,tt):
        g,z=stat_point(bb,tt,D); u,v=z; lw=K*u+T*v-lf; x=np.exp(lw-lw.max()); x/=x.sum(); return ell(x,bb,tt)
    h=1e-5
    dG=np.array([(G(b+h,th)-G(b-h,th))/(2*h),(G(b,th+h)-G(b,th-h))/(2*h)])
    print("n=%5d th=%.1f  n^{-1/3} dl/dP (total) = (%.2f, %.2f) e-3"%(n,th,1e3*eps*dG[0],1e3*eps*dG[1]))
