"""Descriptives of Karnataka wave-2 household networks (2012) for the capped transitive-edge model (memo 10).
Reads Wave_2.mat through vt.py (see vt.py for how to obtain the data)."""
import sys, json, numpy as np, itertools
import vt
def classes(A):
    """triangle classes: union-find over transitive edges, joined when in a common triangle"""
    n=A.shape[0]; nb=[set(np.nonzero(A[i])[0]) for i in range(n)]
    edges=[(i,j) for i in range(n) for j in nb[i] if i<j]; idx={e:k for k,e in enumerate(edges)}
    par=list(range(len(edges)))
    def f(x):
        while par[x]!=x: par[x]=par[par[x]]; x=par[x]
        return x
    trans=np.zeros(len(edges),bool); T=0
    for (i,j),k in idx.items():
        for w in nb[i]&nb[j]:
            if w>j:
                T+=1
                a,b,c=k,idx[(min(i,w),max(i,w))],idx[(min(j,w),max(j,w))]
                for e in (a,b,c): trans[e]=True
                par[f(b)]=f(a); par[f(c)]=f(a)
    comp={}
    for k in range(len(edges)):
        if trans[k]: comp.setdefault(f(k),[]).append(k)
    sizes=[len(v) for v in comp.values()]
    return len(edges),int(trans.sum()),T,sizes
if __name__=='__main__':
    mats=vt.load_wave2()
    print(type(mats), len(mats))
    lay=[n for n in vt.LAYERS if n!='locleader']
    rows={}
    sets={l:[l_i] for l_i,l in enumerate(lay)}
    sets['visit (go∪come)']=[lay.index('visitgo'),lay.index('visitcome')]
    sets['money (borrow∪lend)']=[lay.index('borrowmoney'),lay.index('lendmoney')]
    sets['union (12 layers)']=list(range(12))
    for name,idxs in sets.items():
        st=[]
        for v,(n,ms) in sorted(mats.items()):
            A=(vt.union(ms,idxs)>0).astype(np.int8)
            E,TE,T,sizes=classes(A)
            deg=A.sum(1)
            single=sum(1 for s in sizes if s==3)
            st.append(dict(v=v,n=n,E=E,TE=TE,T=T,dmax=int(deg.max()),mdeg=float(deg.mean()),
                           frac_single=(3*single/TE if TE else 0),nbig=sum(1 for s in sizes if s>3),bigmax=max(sizes) if sizes else 0))
        rows[name]=st
        a=lambda k: np.median([s[k] for s in st])
        print('%-22s n %4.0f  mean deg %5.2f  max deg %4.0f  TE/E %.2f  T/n %.2f  share of TE in single-triangle classes %.2f  largest class (edges) %5.0f'%(
            name,a('n'),a('mdeg'),a('dmax'),np.median([s['TE']/max(s['E'],1) for s in st]),np.median([s['T']/s['n'] for s in st]),a('frac_single'),a('bigmax')))
    json.dump(rows,open('describe_out.json','w'))
