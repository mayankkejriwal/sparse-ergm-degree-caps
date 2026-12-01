"""Fixed cap: predicted diamond count from the rare-class gas picture (memo 9, Lemma 14.2).
Spine vertices need spare capacity >= 3, tips >= 2, where spare = D - k - 2t under the maximiser x*.
Leading order: E[#diamonds] ~ (n^4/4) q^5 P(spare>=3)^2 P(spare>=2)^2."""
import math, numpy as np
from predict import stat_point
def xstar(b,th,D):
    g,z=stat_point(b,th,D); u,v=z
    S=[(k,t) for t in range(D//2+1) for k in range(D-2*t+1)]
    lw=np.array([k*u+t*v-math.lgamma(k+1)-math.lgamma(t+1) for k,t in S]); w=np.exp(lw-lw.max()); x=w/w.sum()
    return S,x
for D,n,th,obs in ((4,4000,0,14.3),(4,4000,0.5,51.3),(4,16000,0,35.3),(4,16000,0.5,125.6),(20,4000,0,90.2),(20,16000,0,197.1)):
    b=math.log(1/(1-1/n)); S,x=xstar(b,th,D)
    spare=np.array([D-k-2*t for k,t in S])
    p3=x[spare>=3].sum(); p2=x[spare>=2].sum(); a=math.exp(b+th)
    pred=a**5*n**(2/3)/4*p3**2*p2**2
    print('D=%d n=%d th=%.1f  P(spare>=3)=%.3f P(spare>=2)=%.3f  predicted diamonds %.1f  observed %.1f'%(D,n,th,p3,p2,pred,obs))
