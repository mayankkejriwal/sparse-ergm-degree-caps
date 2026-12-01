import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))  # repository root
import json, math
from fractions import Fraction as F
src=_ROOT + '/checks/constant/tc_n7.json'
cnt=json.load(open(src))['counts']
minE={}
for e,v,d,c in cnt:
    minE[v]=min(minE.get(v,99),e)
print("min edges of a triangle-connected class by #vertices:",minE)
print("check E>=2V-3:",all(e>=2*v-3 for e,v,d,c in cnt))
worst1=max(F(v-1)-F(2*e,3) for e,v,d,c in cnt if not (e==3 and v==3))
worst2=max(F(v-2)-F(2*e,3) for e,v,d,c in cnt if not (e==3 and v==3))
print("max exponent of n, non-single classes through a fixed vertex:",worst1," through a fixed pair:",worst2)
# diamond: exact per-vertex and per-pair sums with q=a n^{-2/3}, a=1, uncapped by spare
for n in [10**3,10**4,10**5,10**6]:
    q=n**(-2/3)
    per_v=6*math.comb(n-1,3)*q**5      # diamonds (K4 minus edge) containing v
    per_pair=6*math.comb(n-2,2)*q**5   # diamonds containing u,v
    print(f"n={n:>8}: diamonds thru v * n^(1/3) = {per_v*n**(1/3):.4f};  thru pair * n^(4/3) = {per_pair*n**(4/3):.4f}")
# Uncapped super-polymers: hub v + d leaves + any graph on leaves in which every leaf has a leaf
# neighbour and leaf graph connected => one class with >=2 triangles. log-weight lower bound at d=n-1:
for n in [10**3,10**4,10**5]:
    q=n**(-2/3); d=n-1
    logw = d*math.log(q) + math.comb(d,2)*math.log1p(q)   # q^d * (1+q)^{C(d,2)} (before the ~1 probability factor)
    print(f"n={n}: log of uncapped hub-polymer sum through v >= {logw:.3e}  (vs claimed s1 = O(n^-1/3))")
