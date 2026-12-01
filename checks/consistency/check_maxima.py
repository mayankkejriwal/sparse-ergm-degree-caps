"""Check reported multiple local maxima: are they genuine stationary points (mu^2 = lam*mb,
nu^3 = a^3 tb^2 / 2) and how far below the global maximum are they?"""
import math, numpy as np
from freeenergy import solve, fam, Phi
def stat_resid(lm,ln,D,lam,a):
    x,lXi,mb,tb=fam(lm,ln,D)
    r1=2*lm-math.log(lam*mb) if mb>0 else float('nan')
    r2=3*ln-(3*math.log(a)+2*math.log(tb)-math.log(2)) if tb>0 else float('nan')
    return r1,r2
for lam,D,th in [(1,6,2.2),(1,6,-2.0),(0.5,10,-2.0),(3,10,-0.55),(0.5,10,1.15),(1,3,-2.5),(3,10,-2.8),(1,10,3.0)]:
    a=lam*math.exp(th)
    top,locs=solve(D,lam,th,starts=[(i,j) for i in np.linspace(-4,4,9) for j in np.linspace(-12,6,19)])
    print('lam=%g D=%d theta=%.2f'%(lam,D,th))
    for v,mb,tb,(lm,ln) in locs[:4]:
        r=stat_resid(lm,ln,D,lam,a)
        print('   value %.6f (gap %.2e)  tb=%.5f mb=%.5f  log mu=%.2f log nu=%.2f  stationarity residuals %.1e %.1e'%(v,top[0]-v,tb,mb,lm,ln,r[0],r[1]))
