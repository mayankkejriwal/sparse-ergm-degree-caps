"""cap_range.py (memo 6) redone in the paper parametrisation:
rho=e^b/n, p=rho/(1+rho), a=e^{b+theta}, q=a n^{-2/3}, c=1/P(Bin(n-1,p)<=D).
Condition (*) at a*e^s, s=0.1."""
import math
def cdf(n,p,D):
    mu=n*p
    if D+1>3*mu+60:
        k=D+1; return max(0.0,1-(math.e*mu/k)**k)
    s=0.0; lq=math.log1p(-p); lp=math.log(p)
    for k in range(0,D+1):
        s+=math.exp(math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)+k*lp+(n-k)*lq)
    return min(1.0,s)
def ok(n,eb,a,D):
    rho=eb/n; p=rho/(1+rho)
    q=a*n**(-2/3); c=1/cdf(n-1,p,D)
    al=n*c*q*q; be=2*(D-1)*q
    if al==0: T=1/be if be>0 else 1e9
    else: T=(-be+math.sqrt(be*be+8*al))/(4*al)
    T=max(T,1.0)
    return math.log(T)-al*T*T-be*T>=0
def dmax(n,eb,theta,s=0.1):
    a=eb*math.exp(theta+s)
    cands=sorted(set([2,3,4,5,6,8,10,12,15,20,25,30,40,50,60,80,100,150,200,300,500]))
    lo=next((D for D in cands if D<n**(2/3) and ok(n,eb,a,D)),None)
    if lo is None: return 0
    hi=max(lo+1,int(n**(2/3)))
    if ok(n,eb,a,hi): return hi
    while hi-lo>1:
        mid=(lo+hi)//2
        if ok(n,eb,a,mid): lo=mid
        else: hi=mid
    return lo
def nmin(eb,theta):
    n=max(10,8*eb)
    while dmax(int(n),eb,theta)<2: n*=1.05
    hi=int(n); lo=int(n/1.05)
    while hi-lo>1:
        mid=(lo+hi)//2
        if dmax(mid,eb,theta)>=2: hi=mid
        else: lo=mid
    return hi
for eb,theta in [(1,0),(3,-1),(2,0),(5,-1),(10,-1.5),(1,1)]:
    a=eb*math.exp(theta)
    row=[dmax(n,eb,theta) for n in (10**4,10**5,10**6,10**7,10**9)]
    print(eb,theta,'%.2f'%a,nmin(eb,theta),row)
