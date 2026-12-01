"""Exact integer certificate for the matrix inequality (MI) C < diag(2 mb, 1.5 tb), one cap D at a time (memo 8).
Weights scaled by D!: w_kt = D!/(k! t!) (an integer since k+t <= D). With power sums S0, Sk, St, Skk, Stt, Skt,
  P1 = 2 Sk S0 - (S0 Skk - Sk^2)          = Z^2 (2 mb - Var k)
  P2 = 3 St S0 - 2 (S0 Stt - St^2)        = 2 Z^2 (1.5 tb - Var t)
  Q  = S0 Skt - Sk St                     = Z^2 Cov(k,t)
  P3 = P1 P2 - 2 Q^2                      = 2 Z^4 det(diag(2mb,1.5tb) - C)
(all times powers of D!). Every coefficient >= 0 and polynomial nonzero  =>  P > 0 on (0,inf)^2  =>  MI for all mu,nu>0."""
import sys, time
from math import factorial
def mul(A,B):
    C={}
    for (a,b),x in A.items():
        for (c,d),y in B.items():
            k=(a+c,b+d); C[k]=C.get(k,0)+x*y
    return C
def lin(*terms):
    C={}
    for s,P in terms:
        for k,v in P.items(): C[k]=C.get(k,0)+s*v
    return {k:v for k,v in C.items() if v}
def run(D):
    fD=factorial(D)
    st=[(k,t) for t in range(D//2+1) for k in range(D-2*t+1)]
    w={(k,t):fD//(factorial(k)*factorial(t)) for k,t in st}
    S0=w; Sk={s:s[0]*v for s,v in w.items()}; St={s:s[1]*v for s,v in w.items()}
    Skk={s:s[0]**2*v for s,v in w.items()}; Stt={s:s[1]**2*v for s,v in w.items()}; Skt={s:s[0]*s[1]*v for s,v in w.items()}
    P1=lin((2,mul(Sk,S0)),(-1,mul(S0,Skk)),(1,mul(Sk,Sk)))
    P2=lin((3,mul(St,S0)),(-2,mul(S0,Stt)),(2,mul(St,St)))
    Q=lin((1,mul(S0,Skt)),(-1,mul(Sk,St)))
    P3=lin((1,mul(P1,P2)),(-2,mul(Q,Q)))
    return [sum(1 for v in P.values() if v<0) for P in (P1,P2,P3)], [len(P) for P in (P1,P2,P3)]
Dmax=int(sys.argv[1])
for D in range(2,Dmax+1):
    t0=time.time(); neg,L=run(D)
    print('D=%2d  negative coefficients P1,P2,P3 = %s  (monomials %s)  %.1fs'%(D,neg,L,time.time()-t0),flush=True)
