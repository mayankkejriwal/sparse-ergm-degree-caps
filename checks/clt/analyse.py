"""Summaries of the CLT runs (memo 8, Section 5).
Per (D, n, theta): pooled stationary mean and variance of E and TE (all post-burn sweeps of all chains),
between-chain SE of the variance, lag autocorrelation time, skewness/excess kurtosis of TE,
diamond count (column D of the sampler = sum_e C(cn_e,2)), and estimators applied to every 25th snapshot."""
import glob, re, math, numpy as np, sys
sys.path.insert(0,'.')
from predict import grad_hess
from scipy.optimize import brentq
def load(f):
    rows=[l.split() for l in open(f) if l.startswith('s ')]
    return np.array([[float(x) for x in r[1:8]] for r in rows])  # sweep E T TE D K4 dmax
groups={}
for f in glob.glob('../sim/runs_clt/D*_n*_th*_s*.txt'):
    m=re.search(r'D(\d+)_n(\d+)_th([\d.]+)_s(\d+)',f); key=(int(m[1]),int(m[2]),float(m[3]))
    a=load(f)
    if len(a)>50: groups.setdefault(key,[]).append(a)
def tau_int(x,maxlag=400):
    x=x-x.mean(); v=x@x/len(x); s=1.0
    for k in range(1,min(maxlag,len(x)//4)):
        r=(x[:-k]@x[k:])/len(x)/v
        if r<0.05: break
        s+=2*r
    return s
out=[]
for (D,n,th),chains in sorted(groups.items()):
    lam=1.0; b=math.log(lam/(1-lam/n))
    g,H=grad_hess(b,th,D if D<=20 else math.inf)
    E=np.concatenate([c[:,1] for c in chains]); TE=np.concatenate([c[:,3] for c in chains]); T=np.concatenate([c[:,2] for c in chains])
    dia=np.concatenate([c[:,4] for c in chains]); dmax=np.concatenate([c[:,6] for c in chains])
    C=np.cov(np.stack([E,TE]))/n
    vc=[np.cov(np.stack([c[:,1],c[:,3]]))/n for c in chains]; se=np.std([v[1,1] for v in vc],ddof=1)/math.sqrt(len(vc))
    taus=[tau_int(c[:,3]) for c in chains]
    z=(TE-TE.mean())/TE.std(); skew=(z**3).mean(); kurt=(z**4).mean()-3
    a=math.exp(b+th)
    line=dict(D=D,n=n,th=th,chains=len(chains),sweeps=sum(len(c) for c in chains),
      En=E.mean()/n,En_lim=g[0],TEn=TE.mean()/n,TEn_lim=g[1],
      TEn_corr=g[1]+1.25*a**5*n**(-1/3) if D>=20 else float('nan'),
      TEn_corr2=g[1]+1.25*a**5*n**(-1/3)+49/12*a**7*n**(-2/3) if D>=20 else float('nan'),
      VE=C[0,0],VE_lim=H[0,0],VTE=C[1,1],VTE_lim=H[1,1],VTE_se=se,CET=C[0,1],CET_lim=H[0,1],
      VTE_fin=H[1,1]+25*a**5/4*n**(-1/3)+49*7*a**7/12*n**(-2/3) if D>=20 else float('nan'),
      tau=np.median(taus),skew=skew,kurt=kurt,dia=dia.mean(),dia_pred=a**5*n**(2/3)/4,dmax=dmax.max())
    # estimators on snapshots every 25 sweeps (growing-cap closed forms; D>=20 only)
    if D>=20:
        snaps=np.concatenate([c[::25] for c in chains])
        th_naive=[];th_corr=[]
        for r in snaps:
            En,TEn=r[1]/n,r[3]/n; eb=2*(En-TEn)
            a_naive=(2*TEn)**(1/3)
            f=lambda x: x**3/2+1.25*x**5*n**(-1/3)-TEn
            a_corr=brentq(f,1e-6,50)
            th_naive.append(math.log(a_naive)-math.log(eb)); th_corr.append(math.log(a_corr)-math.log(eb))
        I=H; Iinv=np.linalg.inv(I)
        line.update(th_naive=np.mean(th_naive),th_corr=np.mean(th_corr),th_sd=np.std(th_corr),th_sd_asym=math.sqrt(Iinv[1,1]/n),nsnap=len(snaps))
    out.append(line)
for l in out:
    print('D=%(D)d n=%(n)d th=%(th).1f chains=%(chains)d sweeps=%(sweeps)d tau_int(TE)=%(tau).0f'%l)
    print('   E/n %(En).4f (limit %(En_lim).4f)   TE/n %(TEn).4f (limit %(TEn_lim).4f; +diamond %(TEn_corr).4f; +5-vertex %(TEn_corr2).4f)'%l)
    print('   Var E/n %(VE).3f (limit %(VE_lim).3f)   Var TE/n %(VTE).3f +- %(VTE_se).3f (limit %(VTE_lim).3f; finite-n %(VTE_fin).3f)   Cov/n %(CET).3f (limit %(CET_lim).3f)'%l)
    print('   TE skew %(skew).3f excess kurt %(kurt).3f   diamonds %(dia).1f (a^5 n^{2/3}/4 = %(dia_pred).1f)  max degree seen %(dmax).0f'%l)
    if 'th_naive' in l: print('   theta-hat (truth %(th).2f): naive %(th_naive).4f  diamond-corrected %(th_corr).4f  sd %(th_sd).4f (asymptotic %(th_sd_asym).4f) from %(nsnap)d snapshots'%l)
