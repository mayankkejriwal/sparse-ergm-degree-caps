"""Scan for first-order transitions in the limit free energy (memo 7).
For each (lam, D, theta): multi-start maximisation of Phi; keep only genuine stationary points
(|2 log mu - log(lam mb)| and |3 log nu - log(a^3 tb^2/2)| < 1e-5); count those with distinct tb,
and record whether tb(theta) of the global maximiser is monotone. Output: scan_out.txt."""
import math, numpy as np
from freeenergy import solve, fam
def genuine(lm,ln,D,lam,a):
    x,lXi,mb,tb=fam(lm,ln,D)
    if mb<=0 or tb<=0: return False
    return abs(2*lm-math.log(lam*mb))<1e-5 and abs(3*ln-(3*math.log(a)+2*math.log(tb)-math.log(2)))<1e-5
out=open('scan_out.txt','w')
def log(s): print(s,flush=True); out.write(s+'\n')
log('lam D | max # genuine stationary maxima over theta in [-3,4] step 0.1 | tb(theta) monotone | tb range | largest slope dtb/dtheta')
starts=[(i,j) for i in np.linspace(-4,4,7) for j in np.linspace(-12,6,10)]
for lam in (0.5,1.0,3.0):
    for D in (2,3,4,6,10):
        ths=np.arange(-3,4.0001,0.1); tbs=[]; mx=0; where=[]
        for th in ths:
            a=lam*math.exp(th)
            top,locs=solve(D,lam,th,starts=starts)
            g=[l for l in locs if genuine(l[3][0],l[3][1],D,lam,a)]
            gd=[]
            for l in g:
                if all(abs(l[2]-h[2])>1e-4 for h in gd): gd.append(l)
            if len(gd)>mx: mx=len(gd)
            if len(gd)>1: where.append(round(float(th),1))
            tbs.append(top[2])
        sl=np.diff(tbs)/0.1
        log('%g %d | %d %s | %s | %.4f..%.4f | %.2f'%(lam,D,mx,('at '+str(where[:6])) if where else '',bool(np.all(np.diff(tbs)>-1e-9)),min(tbs),max(tbs),sl.max()))
out.close()
