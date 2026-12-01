"""Exact certificate for the matrix inequality, one cap D at a time (memo 8).
With w_kt = mu^k nu^t/(k! t!) on {k+2t<=D} and power sums S0, Sk, St, Skk, Stt, Skt (polynomials in mu, nu):
  P1 = Z^2 (2 mb - Var k)        = 2 Sk S0 - (S0 Skk - Sk^2)
  P2 = Z^2 (c tb - Var t)        = c St S0 - (S0 Stt - St^2)
  Q  = Z^2 Cov(k,t)              = S0 Skt - Sk St
  P3 = P1 P2 - Q^2               = Z^4 det
If every coefficient of P1, P2, P3 is >= 0 (and the polynomials are not identically 0), the inequality holds for all mu, nu > 0.
Exact rational arithmetic."""
from fractions import Fraction as F
from math import factorial
import sys
def mul(A,B):
    C={}
    for (a,b),x in A.items():
        for (c,d),y in B.items():
            k=(a+c,b+d); C[k]=C.get(k,0)+x*y
    return {k:v for k,v in C.items() if v!=0}
def add(*Ps):
    C={}
    for sgn,P in Ps:
        for k,v in P.items(): C[k]=C.get(k,0)+sgn*v
    return {k:v for k,v in C.items() if v!=0}
def run(D,c):
    st=[(k,t) for t in range(D//2+1) for k in range(D-2*t+1)]
    w={(k,t):F(1,factorial(k)*factorial(t)) for k,t in st}
    S0=dict(w); Sk={s:s[0]*v for s,v in w.items() if s[0]}; St={s:s[1]*v for s,v in w.items() if s[1]}
    Skk={s:s[0]**2*v for s,v in w.items() if s[0]}; Stt={s:s[1]**2*v for s,v in w.items() if s[1]}
    Skt={s:s[0]*s[1]*v for s,v in w.items() if s[0] and s[1]}
    P1=add((2,mul(Sk,S0)),(-1,mul(S0,Skk)),(1,mul(Sk,Sk)))
    P2=add((c,mul(St,S0)),(-1,mul(S0,Stt)),(1,mul(St,St)))
    Q=add((1,mul(S0,Skt)),(-1,mul(Sk,St)))
    P3=add((1,mul(P1,P2)),(-1,mul(Q,Q)))
    neg=lambda P:[(k,float(v)) for k,v in P.items() if v<0]
    return neg(P1),neg(P2),neg(P3),len(P3)
for c in (F(3,2),F(1)):
    print('c =',c)
    for D in range(2,int(sys.argv[1])+1):
        n1,n2,n3,L=run(D,c)
        print(' D=%d  negative coeffs: P1 %d, P2 %d, P3 %d (of %d)'%(D,len(n1),len(n2),len(n3),L), n3[:4] if n3 else '',flush=True)
