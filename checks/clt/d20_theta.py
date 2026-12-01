"""Decompose the bias of memo 8's corrected theta-hat at D = 20, theta = 0.5, using the chain means
(observed E/n, TE/n from analyse_out.txt). Memo 8's estimator ('diamond-corrected') solves
TE/n = a^3/2 + (5/4) a^5 n^{-1/3}, (E-TE)/n = e^b/2. Variants add the 5-vertex term (49/12) a^7 n^{-2/3}
and use the D = 20 fixed-cap limit in place of a^3/2. Run from checks/clt."""
import math, sys
from scipy.optimize import brentq
sys.path.insert(0, '.')
from predict import stat_point
obs = {(4000, 0.5): (4.3915, 3.9084), (16000, 0.5): (3.5989, 3.1024), (64000, 0.5): (3.2097, 2.7107),
       (4000, 0): (1.0957, 0.5965), (16000, 0): (1.0561, 0.5563), (64000, 0): (1.0337, 0.5338)}
sd = {(4000, 0.5): 0.0233, (16000, 0.5): 0.0119, (64000, 0.5): 0.0056, (4000, 0): 0.0253, (16000, 0): 0.0122, (64000, 0): 0.0065}
print("theta-hat from chain means; bias in units of sd(theta-hat) in brackets")
print("n      theta | diamond only (memo 8) | + 5-vertex term | + 5-vertex, D=20 limit | b-hat part")
for (n, th), (E, TE) in obs.items():
    btrue = math.log(1 / (1 - 1 / n)); bh = math.log(2 * (E - TE))
    def solve(f): return math.log(brentq(f, 0.1, 5)) - bh
    t1 = solve(lambda x: x**3/2 + 1.25*x**5*n**(-1/3) - TE)
    t2 = solve(lambda x: x**3/2 + 1.25*x**5*n**(-1/3) + 49/12*x**7*n**(-2/3) - TE)
    def lim20(x):  # D = 20 fixed-cap TE/n limit at a = x, b = bh
        g, _ = stat_point(bh, math.log(x) - bh, 20); return g[1]
    t3 = solve(lambda x: lim20(x) + 1.25*x**5*n**(-1/3) + 49/12*x**7*n**(-2/3) - TE)
    s = sd[(n, th)]
    print(f"{n:6d} {th:4.1f}  | {t1-th:+.4f} ({(t1-th)/s:+.1f}) | {t2-th:+.4f} ({(t2-th)/s:+.1f}) | {t3-th:+.4f} ({(t3-th)/s:+.1f}) | {btrue-bh:+.4f}")
