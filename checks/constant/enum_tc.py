"""Count triangle-connected edge sets F on n labelled vertices by (edges, vertices, max degree).
Used to test the cluster bound of memo 6 (Lemma 4') exactly on small n."""
import itertools, sys, json
from collections import Counter
n=int(sys.argv[1])
pairs=list(itertools.combinations(range(n),2)); idx={p:i for i,p in enumerate(pairs)}
tris=[(idx[(a,b)],idx[(a,c)],idx[(b,c)]) for a,b,c in itertools.combinations(range(n),3)]
cnt=Counter()
M=len(pairs)
for mask in range(1,1<<M):
    T=[t for t in tris if (mask>>t[0]&1) and (mask>>t[1]&1) and (mask>>t[2]&1)]
    if not T: continue
    par={}
    def f(x):
        while par[x]!=x:
            par[x]=par[par[x]]; x=par[x]
        return x
    cov=0
    for t in T:
        for e in t:
            if e not in par: par[e]=e
            cov|=1<<e
        r=f(t[0])
        for e in t[1:]: par[f(e)]=r
    if cov!=mask: continue
    roots={f(e) for e in par}
    if len(roots)!=1: continue
    deg=[0]*n; vs=set()
    for i in range(M):
        if mask>>i&1:
            a,b=pairs[i]; deg[a]+=1; deg[b]+=1; vs.add(a); vs.add(b)
    cnt[(bin(mask).count('1'),len(vs),max(deg))]+=1
json.dump({'n':n,'counts':[[e,v,d,c] for (e,v,d),c in sorted(cnt.items())]},open(f'tc_n{n}.json','w'))
print(n,len(cnt),sum(cnt.values()))
