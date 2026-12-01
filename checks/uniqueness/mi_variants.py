"""Which diagonal bounds on C = Cov(k,t) hold for the capped knapsack measure? (memo 8, uniqueness)"""
import numpy as np, math
from mi_scan import stats, ratio
cands={'2m,1.5t (MI)':(2,1.5),'2m,t':(2,1),'m,t':(1,1),'2m,0.75t':(2,0.75)}
worst={c:(0,None) for c in cands}; vk=(0,None); vt=(0,None)
for D in list(range(2,25))+[30,40]:
    for lm in np.linspace(-14,14,113):
        for ln in np.linspace(-24,28,131):
            S,x,mb,tb,C=stats(lm,ln,D)
            if mb<1e-14 or tb<1e-14: continue
            for c,(f1,f2) in cands.items():
                r=ratio(C,[f1*mb,f2*tb])
                if r>worst[c][0]: worst[c]=(r,(D,round(lm,2),round(ln,2)))
            if C[0,0]/mb>vk[0]: vk=(C[0,0]/mb,(D,lm,ln))
            if C[1,1]/tb>vt[0]: vt=(C[1,1]/tb,(D,lm,ln))
for c in cands: print(c, 'sup ratio %.6f'%worst[c][0], worst[c][1])
print('sup Var k / mb %.6f'%vk[0], vk[1]); print('sup Var t / tb %.6f'%vt[0], vt[1])
