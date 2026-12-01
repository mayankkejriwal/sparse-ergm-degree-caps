"""Fig. (free energy) for the AoS draft: limiting transitive edges per node, d chi_D/d theta, and the asymptotic
standard deviation of sqrt(n)(theta_hat - theta), sqrt((I^{-1})_{22}), against theta, for fixed caps D and the
growing-cap limit D = infinity. e^beta = 1. Uses checks/clt/predict.py (stationarity equations (4.2), finite-difference
Hessian of chi_D, which agrees with (4.3) to 2e-8; memo 9, cov_formula.py)."""
import os as _os
_ROOT = _os.path.abspath(_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..'))  # repository root
import sys, math, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, _ROOT + '/checks/clt')
from predict import grad_hess
ths = np.linspace(-2, 2, 81)
caps = [2, 3, 4, 6, 10, 20, math.inf]
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
greys = {2: '0.75', 3: '0.62', 4: '0.5', 6: '0.38', 10: '0.26', 20: '0.14'}
for D in caps:
    te, sd = [], []
    for th in ths:
        g, H = grad_hess(0.0, th, D)
        te.append(g[1]); sd.append(math.sqrt(np.linalg.inv(H)[1, 1]))
    if D == math.inf:
        kw = dict(color='tab:red', lw=1.4, ls='--', label=r'$D=\infty$')
    else:
        kw = dict(color=greys[D], lw=1.1, label=r'$D=%d$' % D)
    axes[0].plot(ths, te, **kw); axes[1].plot(ths, sd, **kw)
axes[0].set_yscale('log'); axes[1].set_yscale('log')
axes[0].set_xlabel(r'$\theta$', fontsize=9); axes[1].set_xlabel(r'$\theta$', fontsize=9)
axes[0].set_ylabel(r'limit of $\mathrm{TE}/n$', fontsize=9)
axes[1].set_ylabel(r'$\{(I^{-1})_{22}\}^{1/2}$', fontsize=9)
for ax in axes: ax.tick_params(labelsize=7)
axes[0].legend(fontsize=6.5, frameon=False, loc='upper left')
fig.tight_layout(); fig.savefig('fig_freeenergy.pdf')
print('ok')
