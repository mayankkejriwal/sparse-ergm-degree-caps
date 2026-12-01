"""Finite-n version of Proposition 6' (memo 6): the smallest hub degree d at which one planted
hub block (hub + d leaves, every leaf with >=1 leaf neighbour, all edges transitive) carries
more weight than the empty block it replaces, i.e. B(d) > 0 with
B(d) = log (n)_{d+1} - log d! + d log q + C(d,2) log(1+q-p) + log P(min deg>=1) - 2 lam (d+1).
Compared with the asymptotic threshold (2/(3a)) n^{2/3} log n and the proven cap of Theorem 5'."""
import math
def B(n,lam,theta,d):
    p=lam/n; a=lam*math.exp(theta); q=a*n**(-2/3); qq=q/(1+q-p)
    pm=1-d*(1-qq)**(d-1)
    if pm<=0: return -1e18
    return (math.lgamma(n+1)-math.lgamma(n-d))-math.lgamma(d+1)+d*math.log(q)+d*(d-1)/2*math.log1p(q-p)+math.log(pm)-2*lam*(d+1)
print('lam theta | n | d* (one hub block pays) | d*/n | (2/(3a)) n^{2/3} ln n | proven usable cap (cap_range.py)')
for lam,theta in [(1,0),(1,1),(3,-1)]:
    a=lam*math.exp(theta)
    for n in (10**4,10**5,10**6,10**7,10**9):
        d=2
        while d<n-1 and B(n,lam,theta,d)<=0: d=int(d*1.02)+1
        print(lam,theta,'| %.0e | %d | %.3f | %.0f'%(n,d,d/n,2/(3*a)*n**(2/3)*math.log(n)))
