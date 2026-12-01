"""Slice decomposition test (memo 8). Z=(k/2,t), s=k+2t. Within slice t|s is Poisson-binomial (Heilmann-Lieb),
so v(s) <= tau(1-2tau/s). Test the between-slice inequality Cov(g(s)) <= E[g g^T/(s/2)], g=(s/2-tau,tau),
and Var(s) <= 2 E s, under the truncated s-marginal."""
import numpy as np, math
worstB=(0,None); worstS=(0,None); worstW=(0,None)
for D in list(range(2,25))+[30,40]:
    for lm in np.linspace(-12,12,97):
        for ln in np.linspace(-20,26,93):
            P=np.zeros(D+1); tau=np.zeros(D+1); v=np.zeros(D+1)
            for s in range(D+1):
                ts=np.arange(s//2+1); lw=(s-2*ts)*lm+ts*ln-np.array([math.lgamma(s-2*t+1)+math.lgamma(t+1) for t in ts])
                P[s]=np.exp(lw).sum() if lw.max()<700 else np.inf
                if s>0:
                    w=np.exp(lw-lw.max()); w/=w.sum(); tau[s]=w@ts; v[s]=w@(ts-tau[s])**2
            lP=np.log(np.maximum(P,1e-300)); 
            # recompute P robustly in logs
            L=[]
            for s in range(D+1):
                ts=np.arange(s//2+1); lw=(s-2*ts)*lm+ts*ln-np.array([math.lgamma(s-2*t+1)+math.lgamma(t+1) for t in ts])
                L.append(lw.max()+math.log(np.exp(lw-lw.max()).sum()))
            L=np.array(L); P=np.exp(L-L.max()); P/=P.sum()
            ss=np.arange(D+1)
            g=np.stack([ss/2-tau,tau],1)
            mg=P@g; Cg=(g-mg).T@((g-mg)*P[:,None])
            Eg=sum(P[s]*np.outer(g[s],g[s])/(s/2) for s in range(1,D+1))
            # within-slice check
            for s in range(2,D+1):
                bound=tau[s]*(1-2*tau[s]/s)
                if bound>1e-14 and v[s]/bound>worstW[0]: worstW=(v[s]/bound,(D,s,lm,ln))
            ev=np.linalg.eigvals(np.linalg.pinv(Eg)@Cg).real.max() if np.linalg.det(Eg)>1e-300 else np.nan
            if ev>worstB[0]: worstB=(ev,(D,lm,ln))
            Es=P@ss; Vs=P@(ss-Es)**2
            if Es>1e-12 and Vs/(2*Es)>worstS[0]: worstS=(Vs/(2*Es),(D,lm,ln))
print('within: sup v/(tau(1-2tau/s))',worstW)
print('between: sup eig(Eg^-1 Cg)',worstB)
print('sup Var s/(2 E s)',worstS)
