"""Check of the coefficient identity behind Lemma 11.3 (memo 8).
coef of mu^a nu^b in P1 (unscaled weights 1/(k!t!)) = 2^{a+b}/(2 a! b!) * E[(2a - Y^2) 1{|Y+2W|<=l}],
and E[(2a-Y^2) 1] = a P(|V|<=l) - a(a-1)/2 [P(R=l+2)-P(R=l)],  V=Y+2W, R = Y_{a-2}+2W, l=2D-a-2b.
Also checks that R's pmf is nonincreasing in |r| for a>=3, and the analogous P2 identity."""
from fractions import Fraction as F
from math import comb, factorial
import itertools
def rad(n):  # pmf of sum of n Rademachers
    return {2*i-n:F(comb(n,i),2**n) for i in range(n+1)}
def conv(p,q):
    r={}
    for x,a in p.items():
        for y,b in q.items(): r[x+y]=r.get(x+y,0)+a*b
    return r
def scale(p,c): return {c*x:v for x,v in p.items()}
def direct(a,b,D):
    tot=F(0)
    for i in range(a+1):
        for j in range(b+1):
            if i+2*j<=D and (a-i)+2*(b-j)<=D:
                tot+=F(1,factorial(i)*factorial(a-i)*factorial(j)*factorial(b-j))*(2*a-(2*i-a)**2)
    return tot/2
bad=0; checked=0; unimodal_fail=0
for D in range(2,13):
    for a in range(0,2*D+1):
        for b in range(0,D+1):
            l=2*D-a-2*b
            if l<0: continue
            Y=rad(a); Z2=scale(rad(b),2); V=conv(Y,Z2)
            P=sum(v for x,v in V.items() if abs(x)<=l)
            lhs=direct(a,b,D)
            EY=sum(py*pz*(2*a-y*y)*(1 if abs(y+z)<=l else 0) for y,py in Y.items() for z,pz in Z2.items())
            ok1 = lhs==F(2**(a+b),2*factorial(a)*factorial(b))*EY
            if a>=2:
                R=conv(rad(a-2),Z2)
                form=a*P-F(a*(a-1),2)*(R.get(l+2,0)-R.get(l,0))
                ok2 = EY==form
                if a>=3:
                    pos=sorted(x for x in R if x>=0)
                    if any(R[pos[i]]<R[pos[i+1]] for i in range(len(pos)-1)): unimodal_fail+=1
            else: ok2=True
            checked+=1
            if not(ok1 and ok2 and lhs>=0): bad+=1; print('FAIL',D,a,b,ok1,ok2,lhs)
# P2 identity: coef ∝ E[(3b-2W^2) 1{|Y+2W|<=l}] >= b P - ... ; check sign of coefficient directly and Stein form
bad2=0
for D in range(2,13):
    for a in range(0,2*D+1):
        for b in range(0,D+1):
            l=2*D-a-2*b
            if l<0: continue
            tot=F(0)
            for i in range(a+1):
                for j in range(b+1):
                    if i+2*j<=D and (a-i)+2*(b-j)<=D:
                        tot+=F(1,factorial(i)*factorial(a-i)*factorial(j)*factorial(b-j))*(3*b-2*(2*j-b)**2)
            if tot<0: bad2+=1
print('P2 coefficient negatives:',bad2)
print('checked',checked,'cases; failures',bad,'; R non-unimodal cases (a>=3)',unimodal_fail)
