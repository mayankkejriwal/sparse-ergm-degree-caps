"""Moment estimator from the limit equations (memo 7, Corollary 10):
solve (mb/2 + tb, tb)(lam, theta) = (E/n, TE/n) for (lam, theta), using the n = 64000
simulation outputs of memo 4 (true lam = 1). Output: moment_fit_out.txt."""
import math, numpy as np
from scipy.optimize import least_squares
from freeenergy import solve
def stats(llam,th,D):
    top,_=solve(D,math.exp(llam),th,starts=[(0,0),(0,-3),(-1,1),(1,1)])
    v,mb,tb,_=top; return mb/2+tb, tb
rows=[(0.0,3,0.545,0.151),(0.0,6,0.908,0.429),(0.5,3,0.679,0.345),(0.5,6,1.494,1.093),(1.0,3,0.834,0.557),(1.0,6,2.052,1.788)]
out=open('moment_fit_out.txt','w')
print('true theta D | E/n TE/n (sim, n=64000, ER start) | lam_hat theta_hat',file=out)
for th0,D,En,TEn in rows:
    r=least_squares(lambda z: np.array(stats(z[0],z[1],D))-np.array([En,TEn]),[0.0,th0],xtol=1e-10)
    s='%.1f %d | %.3f %.3f | %.3f %.3f'%(th0,D,En,TEn,math.exp(r.x[0]),r.x[1])
    print(s); print(s,file=out)
out.close()
