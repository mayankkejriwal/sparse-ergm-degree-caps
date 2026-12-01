"""Exact evaluation of the hub lower bound against the conjectured free energy.

Model: P(G) ∝ p^E (1-p)^(N-E) w^TE, p = lam/n, w = exp(theta) n^(1/3).
Z = E_{G(n,p)}[w^TE].
Hub bound (proved in memo 3):  log Z >= (n-1) log p + C(n-1,2) log(1 - p + p w).
Trivial upper bound (TE <= E):  log Z <= C(n,2) log(1 - p + p w).
Conjectured (memo 1, now refuted): log Z ~ mu n / 6, mu = lam^3 e^(3 theta).
A partial hub of degree d gives C(d,2) log(1-p+pw) + d log p, convex in d, so the full hub
is the best of these.
"""
import math, sys
from math import comb, log, exp, log1p

def row(n, lam, th):
    p = lam / n; w = exp(th) * n ** (1 / 3)
    g = log1p(p * (w - 1))
    hub = (n - 1) * log(p) + comb(n - 1, 2) * g
    upper = comb(n, 2) * g
    # d -> C(d,2) g + d log p is convex in d, so over 1..n-1 the best partial hub is at an
    # endpoint; the full hub (d = n-1) is the one that matters.
    part, best_d = hub, n - 1
    mu = lam ** 3 * exp(3 * th)
    return hub, upper, part, best_d, mu * n / 6

print('lam theta  n        hub lower bound   upper bound   mu n/6   (hub - mu n/6)')
for lam, th in [(1, -0.5), (1, 0), (1, 0.5), (2, 0), (0.5, 0)]:
    for n in [1000, 2000, 4000, 8000, 16000, 32000, 64000, 10**6]:
        hub, up, part, d, conj = row(n, lam, th)
        print('%3.1f %5.1f %8d  %14.0f  %12.0f  %8.0f  %14.0f' % (lam, th, n, hub, up, conj, hub - conj))
    # smallest n (doubling grid then bisection) where the full hub beats mu n /6
    lo, hi = 10, 10**9
    while hi - lo > 1:
        mid = (lo + hi) // 2
        h, _, _, _, c = row(mid, lam, th)
        if h > c: hi = mid
        else: lo = mid
    print('    crossover n (full hub beats mu n/6): %d' % hi)
