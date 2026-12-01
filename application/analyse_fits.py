"""Summaries of fits.json (memo 10)."""
import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..'))  # repository root
import json, math, numpy as np, sys
sys.path.insert(0,_ROOT + '/checks/clt')
from predict import grad_hess
R=json.load(open('fits.json'))
for layer in sorted(set(r['layer'] for r in R)):
    rs=[r for r in R if r['layer']==layer]
    th=np.array([r['mle'][1] for r in rs]); be=np.array([r['mle'][0] for r in rs])
    se=[];se_lim=[];conv=[];cfgap=[]
    for r in rs:
        V=np.array(r['Var']); se.append(math.sqrt(np.linalg.inv(V)[1,1]))
        try:
            _,H=grad_hess(r['mle'][0],r['mle'][1],r['D']); se_lim.append(math.sqrt(np.linalg.inv(r['n']*H)[1,1]))
        except Exception: se_lim.append(float('nan'))
        sd=np.sqrt(np.diag(V)); conv.append(max(abs(np.array(r['last_gap']))/sd))
        if r['closed']: cfgap.append(r['closed'][1]-r['mle'][1])
    se=np.array(se); se_lim=np.array(se_lim)
    w=1/se**2; pooled=(w*th).sum()/w.sum(); pse=1/math.sqrt(w.sum()); Q=(w*(th-pooled)**2).sum()
    print('== layer %s: %d villages, n median %d, cap D median %d (range %d-%d)'%(layer,len(rs),np.median([r['n'] for r in rs]),np.median([r['D'] for r in rs]),min(r['D'] for r in rs),max(r['D'] for r in rs)))
    print('  MLE convergence: max |gap|/sd at last iterate, median %.2f, max %.2f'%(np.median(conv),max(conv)))
    print('  beta-hat median %.3f (IQR %.3f to %.3f); lambda-hat = e^beta median %.2f'%(np.median(be),*np.percentile(be,[25,75]),np.median(np.exp(be))))
    print('  theta-hat median %.3f (IQR %.3f to %.3f; range %.3f to %.3f)'%(np.median(th),*np.percentile(th,[25,75]),th.min(),th.max()))
    print('  SE(theta-hat): exact-model median %.3f ; limit formula (n grad^2 chi_D)^-1 median %.3f ; ratio median %.2f'%(np.median(se),np.nanmedian(se_lim),np.nanmedian(se/se_lim)))
    print('  pooled theta (inverse-variance) %.3f +- %.3f ; Cochran Q = %.0f on %d df (p %s)'%(pooled,pse,Q,len(rs)-1,'< 1e-6' if Q>len(rs)-1+6*math.sqrt(2*(len(rs)-1)) else 'n.s.?'))
    print('  closed-form theta minus MLE: median %.3f (IQR %.3f to %.3f) over %d villages'%(np.median(cfgap),*np.percentile(cfgap,[25,75]),len(cfgap)))
    # GOF
    for k,lab in (('T','triangles'),('single_share','share of TE in single-triangle classes'),('bigmax','largest class (edges)'),('dmax','max degree'),('degvar','degree variance'),('nclass','number of classes')):
        o=np.array([r['obs'][k] for r in rs],float); m=np.array([np.mean([s[k] for s in r['sims']]) for r in rs]); sd=np.array([np.std([s[k] for s in r['sims']])+1e-9 for r in rs])
        z=(o-m)/sd
        print('  GOF %-40s observed median %8.2f  model median %8.2f   obs>model in %2d/%d villages; median z %6.1f'%(lab,np.median(o),np.median(m),(o>m).sum(),len(rs),np.median(z)))
