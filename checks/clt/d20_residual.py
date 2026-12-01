"""Does the type-shift term (memo 9, Section 7) explain the leftover bias at D = 20, theta = 0.5 (memo 8, Section 5)?

Compares the observed E/n, TE/n with four predictions:
  (1) grad chi_D (fixed-cap limit, D = 20);
  (2) + rare-class series, classes up to v vertices (v = 5 is memo 8's two-term correction; 6 and 7 come from
      memo 6's exact enumeration of triangle-connected graphs on 7 vertices, checks/constant/tc_n7.json);
  (3) the type-shift term from the diamond gas, as in checks/clt/type_shift.py, with D = 20.
Each class F with v vertices and e edges contributes e * C(n,v) * N(v,e) * q^e / n to both E/n and TE/n, where
N(v,e) is the number of labelled classes on a fixed v-set (count in tc_n7.json divided by C(7,v)).
Observed values are from checks/clt/analyse_out.txt.
"""
import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))  # repository root
import json, math, sys, numpy as np
sys.path.insert(0, _ROOT + '/checks/clt')
from predict import stat_point
from scipy.optimize import minimize

tc = json.load(open(_ROOT + '/checks/constant/tc_n7.json'))['counts']
N = {}
for e, v, md, c in tc:
    N[(v, e)] = N.get((v, e), 0) + c / math.comb(7, v)
assert abs(N[(4, 5)] - 6) < 1e-9 and abs(N[(5, 7)] - 70) < 1e-9

obs = {  # (n, th): (E/n, TE/n)
    (4000, 0): (1.0957, 0.5965), (16000, 0): (1.0561, 0.5563), (64000, 0): (1.0337, 0.5338),
    (4000, 0.5): (4.3915, 3.9084), (16000, 0.5): (3.5989, 3.1024), (64000, 0.5): (3.2097, 2.7107)}
D = 20

def series(n, a, vmax):
    q = a * n ** (-2 / 3); s = 0.0
    for (v, e), cnt in N.items():
        if 4 <= v <= vmax:
            s += e * math.comb(n, v) * cnt * q ** e / n
    return s

S_ = [(k, t) for t in range(D // 2 + 1) for k in range(D - 2 * t + 1)]
K = np.array([k for k, t in S_], float); T = np.array([t for k, t in S_], float)
lf = np.array([math.lgamma(k + 1) + math.lgamma(t + 1) for k, t in S_]); spare = D - K - 2 * T
def Phi(x, b, th):
    a = math.exp(b + th); mb = x @ K; tb = x @ T
    return -(x * np.log(x)).sum() - x @ lf + (mb / 2) * math.log(math.exp(b) * mb / math.e) \
        + (tb / 3) * math.log(a ** 3 * tb ** 2 / (2 * math.e ** 2))
def ell(x, b, th):
    a = math.exp(b + th); return a ** 5 / 4 * x[spare >= 3].sum() ** 2 * x[spare >= 2].sum() ** 2
def xstar(b, th):
    g, z = stat_point(b, th, D); u, v = z
    lw = K * u + T * v - lf; x = np.exp(lw - lw.max()); return x / x.sum()
def type_shift(n, b, th):
    """n^{-1/3} * (total derivative of ell along x*(P)) minus the h_n part = S * (shift of (m, t))."""
    eps = n ** (-1 / 3); h = 1e-5
    G = lambda bb, tt: ell(xstar(bb, tt), bb, tt)
    tot = eps * np.array([(G(b + h, th) - G(b - h, th)) / (2 * h), (G(b, th + h) - G(b, th - h)) / (2 * h)])
    x0 = xstar(b, th); hn = 5 * eps * ell(x0, b, th)
    return tot, hn, x0

print("D = 20.  All quantities per vertex.  'series<=v' adds rare classes with up to v vertices.")
for (n, th), (Eo, TEo) in obs.items():
    b = math.log(1 / (1 - 1 / n)); a = math.exp(b + th)
    g, _ = stat_point(b, th, D)
    tot, hn, x0 = type_shift(n, b, th)
    shift = tot - hn  # type-shift part (E, TE)
    p_sp3 = x0[spare >= 3].sum()
    print(f"\nn={n:6d} th={th}:  a^2 n^(-1/3) = {a*a*n**(-1/3):.3f}   P(spare>=3) at x* = {p_sp3:.4f}")
    print(f"  observed  E/n {Eo:.4f}  TE/n {TEo:.4f}  (E-TE)/n {Eo-TEo:.4f}")
    print(f"  limit     E/n {g[0]:.4f}  TE/n {g[1]:.4f}  (E-TE)/n {g[0]-g[1]:.4f}")
    for vmax in (5, 6, 7):
        s = series(n, a, vmax)
        print(f"  limit + series<={vmax}:  TE/n {g[1]+s:.4f}   residual TE/n {TEo-g[1]-s:+.4f}")
    print(f"  diamond type-shift term (E, TE): ({shift[0]:+.5f}, {shift[1]:+.5f});  (E-TE) part {shift[0]-shift[1]:+.5f}")
    print(f"  observed (E-TE)/n minus limit: {Eo-TEo-(g[0]-g[1]):+.4f}   (x n = {n*(Eo-TEo-(g[0]-g[1])):+.1f} edges)")
