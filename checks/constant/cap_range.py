"""Largest cap D for which memo 6's conditions hold, at finite n, versus memo 4's.
New condition (Lemma 4'): exists T>=1 with  alpha T^2 + beta T <= log T,
  alpha = n c q^2, beta = 2(D-1) q, q = a n^{-2/3}, c = 1/P(Bin(n-1,p) <= D).
It is imposed at a*e^s (s = 0.1) so that Theorem 5' part 3 also holds.
Old (memo 4): D <= n^{2/3}/(48a) and n >= (16 a^2 e^2 (e^{2 lam}+1))^3."""
import math
def binom_cdf_lower(n,p,D):
    # lower bound on P(Bin(n,p) <= D)
    mu=n*p
    if D+1>3*mu+60:
        k=D+1; return max(0.0,1-(math.e*mu/k)**k)
    s=0.0; lq=math.log1p(-p); lp=math.log(p)
    for k in range(0,D+1):
        s+=math.exp(math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)+k*lp+(n-k)*lq)
    return min(1.0,s)
def ok(n,lam,a,D):
    q=a*n**(-2/3); c=1/binom_cdf_lower(n-1,lam/n,D)
    al=n*c*q*q; be=2*(D-1)*q
    # max over T of log T - al T^2 - be T ; derivative 1/T - 2 al T - be = 0
    if al==0: T=1/be if be>0 else 1e9
    else: T=(-be+math.sqrt(be*be+8*al))/(4*al)
    T=max(T,1.0)
    return math.log(T)-al*T*T-be*T>=0
def dmax(n,lam,theta,s=0.1):
    a=lam*math.exp(theta+s)
    # the vertex factor c makes very small caps fail when D < mean degree; find the first working D
    cands=sorted(set([2,3,4,5,6,8,10,12,15,20,25,30,40,50,60,80,100,150,200,300,500]))
    lo=next((D for D in cands if D<n**(2/3) and ok(n,lam,a,D)),None)
    if lo is None: return 0
    hi=max(lo+1,int(n**(2/3)))
    if ok(n,lam,a,hi): return hi
    while hi-lo>1:
        mid=(lo+hi)//2
        if ok(n,lam,a,mid): lo=mid
        else: hi=mid
    return lo
def dold(n,lam,theta):
    a=lam*math.exp(theta)
    n0=(16*a*a*math.e**2*(math.exp(2*lam)+1))**3
    return n**(2/3)/(48*a) if n>=n0 else 0, n0
def nmin(lam,theta):
    n=max(10,8*lam)
    while dmax(int(n),lam,theta)<2: n*=1.05
    return int(n)
print('lam theta  a   | n_min new | n0 old    | D_max new (D_old) at n = 1e4, 1e5, 1e6, 1e7, 1e9')
for lam,theta in [(1,0),(1,1),(2,0),(3,-1),(5,-1),(10,-1.5)]:
    a=lam*math.exp(theta); row=[]
    for n in (10**4,10**5,10**6,10**7,10**9):
        o,n0=dold(n,lam,theta); row.append('%d (%s)'%(dmax(n,lam,theta),'%.0f'%o if o else '-'))
    print('%g %g %.2f | %.3g | %.3g | %s'%(lam,theta,a,nmin(lam,theta),dold(10,lam,theta)[1],' ; '.join(row)))
