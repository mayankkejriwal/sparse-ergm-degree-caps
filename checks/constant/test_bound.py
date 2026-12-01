"""Exact test of the cluster bound S <= N q c^2 (exp(alpha T^2) - 1) (memo 6, Lemma 4')
and of memo 4's sequence version, on all triangle-connected F for n = 5, 6, 7."""
import json, math, itertools
def smallest_fp(F, tmax=50.0):
    # smallest T>=1 with F(T) <= T, scanning; None if none found
    t=1.0
    while t<tmax:
        if F(t)<=t:
            # refine downward
            lo,hi=max(1.0,t-0.01),t
            for _ in range(60):
                mid=(lo+hi)/2
                if F(mid)<=mid: hi=mid
                else: lo=mid
            return hi
        t+=0.01
    return None
worst={'new':0,'old':0}; tested={'new':0,'old':0}
for n in (5,6,7):
    C=json.load(open(f'tc_n{n}.json'))['counts']; N=n*(n-1)/2
    for D in range(2,n):
        for q in [10**(-k/4) for k in range(4,24)]:
            for c in (1.0,1.5,3.0):
                S=sum(m*q**e*c**v for e,v,d,m in C if d<=D)
                al=n*c*q*q; be=2*(D-1)*q
                T=smallest_fp(lambda t: math.exp(al*t*t+be*t))
                if T is not None:
                    B=N*q*c*c*(math.exp(al*T*T)-1); tested['new']+=1
                    worst['new']=max(worst['new'],S/B)
                    if S>B*(1+1e-12): print('NEW BOUND FAILS',n,D,q,c,S,B)
                g=lambda t: n*q*q*(c+1)*t*t+2*D*q*t
                To=smallest_fp(lambda t: 1/(1-g(t)) if g(t)<1 else 1e9)
                if To is not None:
                    x=n*q*q*c*To*To
                    if x<1:
                        Bo=N*q*c*c*x/(1-x); tested['old']+=1
                        worst['old']=max(worst['old'],S/Bo)
                        if S>Bo*(1+1e-12): print('OLD BOUND FAILS',n,D,q,c,S,Bo)
print('cases tested',tested,'max S/bound',worst)
