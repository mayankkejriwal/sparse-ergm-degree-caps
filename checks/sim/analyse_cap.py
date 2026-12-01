"""Summarise degree-capped TE runs (memo 4, Section 5). Uses sampling-phase lines ('s ') only."""
import glob, os, re, sys, math
rdir = sys.argv[1] if len(sys.argv) > 1 else 'runs_cap'
rows = []
for path in glob.glob(os.path.join(rdir, 'cap_D*_n*_th*_*.txt')):
    m = re.search(r'cap_D(\d+)_n(\d+)_th([\d.]+)_(\w+)\.txt', path)
    D, n, th, st = int(m.group(1)), int(m.group(2)), float(m.group(3)), m.group(4)
    S, B = [], []
    for line in open(path):
        f = line.split()
        if line.startswith('s '): S.append([float(x) for x in f[2:8]])
        elif line.startswith('b '): B.append([float(x) for x in f[1:8]])
    if not S: rows.append((th, D, n, st, None, B[-1] if B else None)); continue
    k = len(S); mean = [sum(r[i] for r in S) / k for i in range(6)]
    half = S[k // 2:]; m2 = [sum(r[i] for r in half) / len(half) for i in range(6)]
    rows.append((th, D, n, st, (mean, m2, k), B[0] if B else None))
print('theta D  n      start   E/n    T/n    TE/n   K4/n   dmax | TE/n 2nd half | first burn-in TE/n | samples')
for th, D, n, st, res, b0 in sorted(rows):
    if res is None: print('%5.1f %2d %6d %-7s running/no samples' % (th, D, n, st)); continue
    (E, T, TE, Dm, K4, dm), m2, k = res
    print('%5.1f %2d %6d %-7s %6.3f %6.3f %6.3f %6.4f %4.0f | %6.3f | %6.3f | %d' % (th, D, n, st, E / n, T / n, TE / n, K4 / n, dm, m2[2] / n, (b0[3] / n if b0 else float('nan')), k))
