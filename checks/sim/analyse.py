"""Summarise simulation runs against the conjectured limits (memo 1, Section 5).

Predictions at lambda, theta, with mu = lambda^3 e^{3 theta}:
  T/n -> mu/6,  TE/n -> mu/2,  E/n -> lambda/2 + mu/2
  diamonds D ~ lambda^5 e^{5 theta} n^{2/3} / 4   (first-moment count, part 5)
Estimators:
  plain:     lam_hat = 2(E - 3T)/n,          theta_hat = (1/3) log(6 T / (n lam_hat^3))
  corrected: remove the 2 triangles and 1 shared edge per diamond:
             T1 = T - 2D, lam1 = 2(E - 3T + D)/n, theta1 = (1/3) log(6 T1/(n lam1^3))
"""
import glob, math, re, os, sys
from collections import defaultdict

def load(path):
    head, rows, stop = {'n': '0', 'lam': '1', 'theta': '0', 'L': '0'}, [], None
    for line in open(path):
        if line.startswith('# n='):
            head = dict(kv.split('=') for kv in line[2:].split())
        elif line.startswith('s '):
            f = line.split()
            rows.append(dict(E=float(f[2]), T=float(f[3]), TE=float(f[4]), D=float(f[5]), K4=float(f[6]), dmax=float(f[7])))
        elif line.startswith('b '):
            pass
        elif line.startswith('STOP'):
            stop = line.strip()
    return head, rows, stop

def mean(rows, k):
    return sum(r[k] for r in rows) / len(rows) if rows else float('nan')

def sd(rows, k):
    if len(rows) < 2: return float('nan')
    m = mean(rows, k); return math.sqrt(sum((r[k] - m) ** 2 for r in rows) / (len(rows) - 1))

def te_table(rdir):
    print('\n## Transitive-edge model at critical scaling (gamma = log(n)/3 + theta), lambda = 1')
    print('theta  n      start  E/n    T/n    TE/n   D      D/pred  K4   dmax | theta_hat theta_corr | pred: T/n  E/n')
    out = defaultdict(dict)
    for path in sorted(glob.glob(os.path.join(rdir, 'te_n*_th*_*.txt')), key=lambda p: (float(re.search(r'_th(-?[\d.]+)_', p).group(1)), int(re.search(r'_n(\d+)_', p).group(1)), p)):
        h, rows, stop = load(path)
        n = int(h['n']); lam = float(h['lam']); th = float(h['theta']); start = 'warm' if 'warm' in path else 'ER'
        mu = lam ** 3 * math.exp(3 * th)
        E, T, TE, D, K4, dm = (mean(rows, k) for k in ('E', 'T', 'TE', 'D', 'K4', 'dmax'))
        Dpred = lam ** 5 * math.exp(5 * th) * n ** (2 / 3) / 4
        lh = 2 * (E - 3 * T) / n
        thh = math.log(6 * T / (n * lh ** 3)) / 3 if lh > 0 and T > 0 else float('nan')
        T1 = T - 2 * D; l1 = 2 * (E - 3 * T + D) / n
        th1 = math.log(6 * T1 / (n * l1 ** 3)) / 3 if l1 > 0 and T1 > 0 else float('nan')
        print('%5.1f %6d  %-5s %6.3f %6.3f %6.3f %6.0f  %5.2f %4.1f %4.0f | %8.3f  %8.3f   | %6.3f %6.3f' % (
            th, n, start, E / n, T / n, TE / n, D, D / Dpred, K4, dm, thh, th1, mu / 6, lam / 2 + mu / 2))

def gw_table(rdir):
    print('\n## GWESP weights at critical scaling, lambda = 1, theta = 0')
    print('L    n      E/n    T/n    D/n^(2/3)  K4     K4/n    dmax  stop')
    for path in sorted(glob.glob(os.path.join(rdir, 'gw_n*_L*.txt')), key=lambda p: (float(re.search(r'_L([\d.]+)\.txt', p).group(1)), int(re.search(r'_n(\d+)_', p).group(1)))):
        h, rows, stop = load(path)
        n = int(h['n']); L = float(h['L'])
        if rows:
            E, T, D, K4, dm = (mean(rows, k) for k in ('E', 'T', 'D', 'K4', 'dmax'))
            print('%.1f %6d  %6.3f %6.3f %8.2f  %6.1f  %7.4f %5.0f  %s' % (L, n, E / n, T / n, D / n ** (2 / 3), K4, K4 / n, dm, stop or ''))
        else:
            print('%.1f %6d  no samples  %s' % (L, n, stop or ''))

def fixed_table(rdir):
    print('\n## Transitive edges with an n-independent weight (gamma = theta = 1, no offset), lambda = 1')
    print('n      E/n    T      TE')
    for path in sorted(glob.glob(os.path.join(rdir, 'fixed_n*.txt')), key=lambda p: int(re.search(r'_n(\d+)', p).group(1))):
        h, rows, stop = load(path)
        n = int(h['n'])
        print('%6d  %6.3f %6.2f %6.2f   (ER expectation of T: lambda^3/6 = 0.17; tilted guess lambda^3 e^3/6 = %.2f)' % (n, mean(rows, 'E') / n, mean(rows, 'T'), mean(rows, 'TE'), math.exp(3) / 6))

def lin_table(rdir):
    print('\n## Linear closure (triangle count) at the same offset: gamma = log(n)/3 per unit of sum_e cn_e, i.e. log n per triangle')
    for path in sorted(glob.glob(os.path.join(rdir, 'lin_n*.txt')), key=lambda p: int(re.search(r'_n(\d+)', p).group(1))):
        h, rows, stop = load(path)
        n = int(h['n'])
        lastb = None
        for line in open(path):
            if line.startswith(('b ', 's ')): lastb = line.split()
        print('n=%d  %s  last recorded: sweep %s E/n=%.2f T=%s K4=%s dmax=%s' % (
            n, stop or 'no blow-up', lastb[1] if lastb else '-', float(lastb[2]) / n if lastb else float('nan'),
            lastb[3] if lastb else '-', lastb[6] if lastb else '-', lastb[7] if lastb else '-'))

if __name__ == '__main__':
    rdir = sys.argv[1] if len(sys.argv) > 1 else 'runs'
    te_table(rdir); gw_table(rdir); fixed_table(rdir); lin_table(rdir)
