"""Rows of the per-village table in Appendix G of the supplement (paper/supp_parts/G.tex).

Reads application/fits.json (memo 10; produced by application/run_all.py) and prints one LaTeX row per
village: village id, n, and for each layer (relatives, borrowing) the cap D, the MLE theta-hat, the exact
standard error {Var_{P-hat}(s)^{-1}}_{22}^{1/2} and the limit standard error {(n I_D(P-hat))^{-1}}_{22}^{1/2}.
The limit Fisher information I_D = grad^2 chi_D is computed by checks/clt/predict.py (central differences of
grad chi_D), exactly as in application/analyse_fits.py, so the medians reproduce fits_summary.txt.
Runs no simulation.  Usage:  python3 make_village_table.py > rows.tex   (rows are pasted into G.tex)."""
import json, math, os, sys
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'checks', 'clt'))
from predict import grad_hess  # noqa: E402

LAYERS = ('rel', 'borrowmoney')


def ses(r):
    V = np.array(r['Var'])
    se = math.sqrt(np.linalg.inv(V)[1, 1])
    _, H = grad_hess(r['mle'][0], r['mle'][1], r['D'])
    se_lim = math.sqrt(np.linalg.inv(r['n'] * H)[1, 1])
    return se, se_lim


def num(x, d=2):
    s = '%.*f' % (d, x)
    return '$-$' + s[1:] if s.startswith('-') else s


def main():
    R = json.load(open(os.path.join(ROOT, 'application', 'fits.json')))
    by_v = {}
    for r in R:
        by_v.setdefault(r['v'], {})[r['layer']] = r
    ratios = {L: [] for L in LAYERS}
    for v in sorted(by_v):
        row = by_v[v]
        n = row[LAYERS[0]]['n']
        assert all(row[L]['n'] == n for L in LAYERS)
        cells = ['%d' % v, '%d' % n]
        for L in LAYERS:
            r = row[L]
            se, se_lim = ses(r)
            ratios[L].append(se / se_lim)
            cells += ['%d' % r['D'], num(r['mle'][1]), '%.3f' % se, '%.3f' % se_lim]
        print(' & '.join(cells) + r' \\')
    for L in LAYERS:
        q = np.percentile(ratios[L], [0, 25, 50, 75, 100])
        print('%% %s: %d villages, exact/limit SE ratio: median %.2f, IQR %.2f-%.2f, range %.2f-%.2f'
              % (L, len(ratios[L]), q[2], q[1], q[3], q[0], q[4]))


if __name__ == '__main__':
    main()
