"""Exact expectations for the TE model with a degree cap on small n (all 2^C(n,2) graphs)."""
import itertools, math, sys
n=int(sys.argv[1]); lam=float(sys.argv[2]); theta=float(sys.argv[3]); D=int(sys.argv[4])
p=lam/n; eta=math.log(p/(1-p)); gam=math.log(n)/3+theta
pairs=list(itertools.combinations(range(n),2))
Z=0; acc={'E':0,'T':0,'TE':0}
for mask in range(1<<len(pairs)):
    E=[pairs[i] for i in range(len(pairs)) if mask>>i&1]
    adj=[set() for _ in range(n)]
    for a,b in E: adj[a].add(b); adj[b].add(a)
    if max(len(s) for s in adj)>D: continue
    cns=[len(adj[a]&adj[b]) for a,b in E]
    te=sum(1 for x in cns if x>0)
    w=math.exp(eta*len(E)+gam*te)
    Z+=w; acc['E']+=w*len(E); acc['T']+=w*sum(cns)/3; acc['TE']+=w*te
print(' '.join('%s=%.5f'%(k,v/Z) for k,v in acc.items()))
