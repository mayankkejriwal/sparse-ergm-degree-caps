"""Exact expectations for the closure ERGMs on n=6 by enumerating all 2^15 graphs."""
import itertools, math, sys
n=int(sys.argv[1]); lam=float(sys.argv[2]); theta=float(sys.argv[3]); model=sys.argv[4]; L=float(sys.argv[5]) if len(sys.argv)>5 else 2.0
c=1/3
p=lam/n; eta=math.log(p/(1-p)); gam=c*math.log(n)+theta
pairs=list(itertools.combinations(range(n),2))
def phi(m):
    if m<=0: return 0.0
    if model=='te': return 1.0
    if model=='lin': return float(m)
    return L*(1-(1-1/L)**m)
Z=0; acc={'E':0,'T':0,'TE':0,'D':0}
for mask in range(1<<len(pairs)):
    E=[pairs[i] for i in range(len(pairs)) if mask>>i&1]
    adj=[set() for _ in range(n)]
    for a,b in E: adj[a].add(b); adj[b].add(a)
    cns=[len(adj[a]&adj[b]) for a,b in E]
    S=sum(phi(x) for x in cns)
    w=math.exp(eta*len(E)+gam*S)
    Z+=w; acc['E']+=w*len(E); acc['T']+=w*sum(cns)/3; acc['TE']+=w*sum(1 for x in cns if x>0); acc['D']+=w*sum(x*(x-1)/2 for x in cns)
print(' '.join('%s=%.5f'%(k,v/Z) for k,v in acc.items()))
