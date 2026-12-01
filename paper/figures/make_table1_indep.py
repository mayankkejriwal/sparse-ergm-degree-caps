"""Table 1 of the paper from INDEPENDENT replicates (checks/sim/runs_indep/, produced by checks/sim/run_indep.sh):
one chain per replicate from an Erdos-Renyi start, burn-in 40 sweeps (150 for D = 20, theta = 0.5; see jobs_indep.txt),
and the last sweep is the draw. lambda = 1 (e^beta = n/(n-1)).

Estimators of theta and nominal 95% Wald intervals theta_hat +- 1.96 sqrt((I^{-1})_{22}/n), I at the estimate:
  D = 20 (growing-cap regime): closed forms with e^beta = 2(E-TE)/n and
      naive: TE/n = a^3/2;  one term: + (5/4) a^5 n^{-1/3};  two terms: + (49/12) a^7 n^{-2/3};
      I = I_infinity (manuscript eq. (2.9)).
  D = 4 (fixed cap): moment estimator solving grad chi_4(P) = s/n (naive), and the corrected estimator solving
      grad chi_4(P) + n^{-1/3} grad_P [ l_P(x*(P)) ] = s/n, with l the diamond term (a^5/4) P(spare>=3)^2 P(spare>=2)^2
      (memo 9 Section 7; checks/clt/type_shift.py); I = I_4 (manuscript eq. (2.8)).
  For D = 4 both maps are tabulated on a grid around the truth and inverted by Newton steps on the interpolants.
"""
import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))  # repository root
import glob, re, math, json, sys, os
import numpy as np
from scipy.optimize import brentq, fsolve
from scipy.interpolate import RegularGridInterpolator
ROOT = _ROOT
sys.path.insert(0, ROOT + '/checks/clt')
from predict import stat_point, grad_hess

def load(D, n, th):
    f = f'{ROOT}/checks/sim/runs_indep/out_D{D}_n{n}_th{th}.txt'
    rows = [l.split() for l in open(f)]
    # line: D.. n.. th.. seed.. s sweep E T TE D K4 dmax acc
    return np.array([[float(r[6]), float(r[8])] for r in rows if len(r) >= 9 and r[4] == 's'])

def est_growing(E, TE, n, kind):
    eb = 2 * (E - TE) / n
    c1 = 1.25 * n ** (-1 / 3) if kind in ('one', 'two') else 0.0
    c2 = 49 / 12 * n ** (-2 / 3) if kind == 'two' else 0.0
    a = brentq(lambda x: x ** 3 / 2 + c1 * x ** 5 + c2 * x ** 7 - TE / n, 1e-6, 50)
    th = math.log(a) - math.log(eb)
    se = math.sqrt((2 / (3 * a ** 3) + 2 / eb) / n)
    return th, se

D4 = 4
S_ = [(k, t) for t in range(D4 // 2 + 1) for k in range(D4 - 2 * t + 1)]
K = np.array([k for k, t in S_], float); T = np.array([t for k, t in S_], float)
lf = np.array([math.lgamma(k + 1) + math.lgamma(t + 1) for k, t in S_]); spare = D4 - K - 2 * T
def xstar(b, th):
    g, z = stat_point(b, th, D4); u, v = z
    lw = K * u + T * v - lf; x = np.exp(lw - lw.max()); return x / x.sum(), g
def ell(b, th):
    x, _ = xstar(b, th); a = math.exp(b + th)
    return a ** 5 / 4 * x[spare >= 3].sum() ** 2 * x[spare >= 2].sum() ** 2

def build_maps(th0):
    bs = np.linspace(-0.35, 0.35, 29); ts = np.linspace(th0 - 0.45, th0 + 0.45, 37)
    G = np.zeros((len(bs), len(ts), 2)); C = np.zeros_like(G); V = np.zeros((len(bs), len(ts)))
    h = 1e-4
    for i, b in enumerate(bs):
        for j, t in enumerate(ts):
            g, H = grad_hess(b, t, D4)
            G[i, j] = g; V[i, j] = np.linalg.inv(H)[1, 1]
            C[i, j] = [(ell(b + h, t) - ell(b - h, t)) / (2 * h), (ell(b, t + h) - ell(b, t - h)) / (2 * h)]
    mk = lambda A: RegularGridInterpolator((bs, ts), A, method='cubic', bounds_error=False, fill_value=None)
    return mk(G[..., 0]), mk(G[..., 1]), mk(C[..., 0]), mk(C[..., 1]), mk(V)

def est_fixed(E, TE, n, maps, kind, th0):
    g0, g1, c0, c1, V = maps
    eps = n ** (-1 / 3) if kind == 'corr' else 0.0
    def F(P):
        b, t = P
        return [g0([b, t])[0] + eps * c0([b, t])[0] - E / n, g1([b, t])[0] + eps * c1([b, t])[0] - TE / n]
    best = None
    for start in ([0.0, th0], [0.05, th0 - 0.1], [-0.05, th0 + 0.1], [0.0, th0 + 0.2], [0.0, th0 - 0.2]):
        P, info, ier, msg = fsolve(F, start, full_output=True, xtol=1e-12)
        r = max(abs(x) for x in F(P))
        if best is None or r < best[1]:
            best = (P, r)
        if r < 1e-9:
            break
    P, r = best
    se = math.sqrt(max(V([P[0], P[1]])[0], 1e-12) / n)
    return P[1], se, r < 1e-9  # accepted if the moment equations are solved to 1e-9

res = []
Z = {}
for D in (20, 4):
    for th0 in (0, 0.5):
        maps = build_maps(th0) if D == 4 else None
        for n in (4000, 16000, 64000):
            try:
                X = load(D, n, th0)
            except FileNotFoundError:
                continue
            kinds = ('naive', 'one', 'two') if D == 20 else ('naive', 'corr')
            for kind in kinds:
                out = []; fail = 0
                for E, TE in X:
                    if D == 20:
                        th, se = est_growing(E, TE, n, kind); ok = True
                    else:
                        th, se, ok = est_fixed(E, TE, n, maps, kind, th0)
                    if not ok: fail += 1; continue
                    out.append((th, se))
                out = np.array(out)
                Z[f'D{D}_th{th0}_n{n}_{kind}'] = (out[:, 0] - th0) / out[:, 1]
                cov = float(np.mean(np.abs(out[:, 0] - th0) <= 1.96 * out[:, 1]))
                res.append(dict(D=D, theta=th0, n=n, kind=kind, reps=len(X), failed=fail, coverage=cov,
                                length=float(np.mean(2 * 1.96 * out[:, 1])), bias=float(out[:, 0].mean() - th0),
                                sd=float(out[:, 0].std(ddof=1)), se=float(out[:, 1].mean())))
                print(res[-1])
np.savez(ROOT + '/paper/figures/table1_indep_z.npz', **Z)
json.dump(res, open(ROOT + '/paper/figures/table1_indep.json', 'w'), indent=1)

# LaTeX rows for Table 1 (cells: coverage x 100 / mean interval length)
def cell(D, th, n, kind):
    r = [x for x in res if x['D'] == D and x['theta'] == th and x['n'] == n and x['kind'] == kind][0]
    return '%.1f/%.3f' % (100 * r['coverage'], r['length'])
L = []
for D, kinds in ((20, ('naive', 'one', 'two')), (4, ('naive', 'corr'))):
    for th in (0, 0.5):
        a = math.exp(th)
        L.append(r'\multicolumn{5}{c}{\textit{$D=%d$, $\theta=%s$ ($a=%.2f$)}}\\' % (D, '0' if th == 0 else '0.5', a))
        for n in (4000, 16000, 64000):
            reps = [x for x in res if x['D'] == D and x['theta'] == th and x['n'] == n][0]['reps']
            cells = [cell(D, th, n, k) for k in kinds] + (['---'] if D == 4 else [])
            L.append('%s & %d & %s \\\\' % ('{:,}'.format(n).replace(',', '{,}'), reps, ' & '.join(cells)))
open(ROOT + '/paper/figures/table1_indep_rows.tex', 'w').write('\n'.join(L) + '\n')
