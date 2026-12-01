"""First-moment exponent scan for sparse ERGMs with a closure term at critical scaling.

Model (conjectural setting, see memo): base G(n, lam/n); tilt exp((log n / 3 + theta) * sum_e phi(cn(e)))
where cn(e) = number of common neighbours of the endpoints of edge e, phi(0)=0, phi(1)=1.
For a fixed connected graph H on v vertices, the expected number of copies of H appearing as an
isolated piece scales like n^{x(H)} with
    x(H) = v - sum_e (1 - phi(cn_H(e)) / 3).
Lemma (proved in the memo): for phi = min(m, 1) (transitive edges), x(H) <= 1 with equality iff
every block of H is an edge or a triangle.  This script checks that numerically for all connected
graphs up to N vertices and scans the GWESP family phi(m) = lam*(1-(1-1/lam)^m) for the largest
lam at which every connected H that is not an edge/triangle block graph has x(H) < 1.
"""
import itertools, sys
from fractions import Fraction

def graphs(v):
    pairs = list(itertools.combinations(range(v), 2))
    for mask in range(1 << len(pairs)):
        E = [pairs[i] for i in range(len(pairs)) if mask >> i & 1]
        yield E

def connected(v, E):
    adj = {i: set() for i in range(v)}
    for a, b in E: adj[a].add(b); adj[b].add(a)
    seen = {0}; st = [0]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen: seen.add(y); st.append(y)
    return len(seen) == v, adj

def blocks_edge_or_triangle(v, E, adj):
    # every block is K2 or K3  <=>  graph is connected, and #edges = (v-1) + #triangles, every
    # triangle edge-disjoint and the cycle space is spanned by edge-disjoint triangles: equivalently
    # cycle rank (e - v + 1) equals the number of triangles and triangles are pairwise edge-disjoint.
    tri = [t for t in itertools.combinations(range(v), 3)
           if t[1] in adj[t[0]] and t[2] in adj[t[0]] and t[2] in adj[t[1]]]
    used = set()
    for t in tri:
        for e in itertools.combinations(t, 2):
            if e in used: return False
            used.add(e)
    return len(E) - v + 1 == len(tri)

def cn_list(E, adj):
    return [len(adj[a] & adj[b]) for a, b in E]

def x_of(v, cns, phi):
    return v - sum(1 - phi(c) / 3 for c in cns)

def main(N):
    data = []  # (v, cns, is_block_graph)
    for v in range(2, N + 1):
        seen = set()
        for E in graphs(v):
            ok, adj = connected(v, E)
            if not ok: continue
            cns = tuple(sorted(cn_list(E, adj)))
            key = (v, len(E), cns, blocks_edge_or_triangle(v, E, adj))
            if key in seen: continue
            seen.add(key); data.append(key)
    # 1. transitive edges, exact arithmetic
    te = lambda c: Fraction(min(c, 1))
    worst = max((x_of(v, c, lambda m: Fraction(min(m, 1))) , v, ne, c) for v, ne, c, b in data if not b)
    print("TE: max x(H) over non-block graphs:", worst[0], "attained by v=%d e=%d" % (worst[1], worst[2]))
    bad = [(v, ne) for v, ne, c, b in data if b and x_of(v, c, te) != 1]
    print("TE: block graphs with x != 1:", bad[:5], "count", len(bad))
    over = [(v, ne) for v, ne, c, b in data if x_of(v, c, te) > 1]
    print("TE: graphs with x > 1:", len(over))
    # 2. GWESP scan
    def phi_g(lam):
        return lambda m: lam * (1 - (1 - 1 / lam) ** m) if m > 0 else 0.0
    lo, hi = 1.0001, 3.5
    def ok(lam):
        p = phi_g(lam)
        return all(x_of(v, c, p) < 1 - 1e-12 for v, ne, c, b in data if not b)
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if ok(mid) else (lo, mid)
    p = phi_g(hi + 1e-6)
    viol = sorted(((x_of(v, c, p), v, ne) for v, ne, c, b in data if not b), reverse=True)[:3]
    print("GWESP: largest lam with all non-block x(H) < 1 ~ %.6f (graphs up to %d vertices)" % (lo, N))
    print("GWESP: first violators just above threshold (x, v, e):", viol)
    # 3. linear phi (triangle count): show blow-up
    lin = lambda m: float(m)
    print("Linear: max x(H):", max(x_of(v, c, lin) for v, ne, c, b in data), "(K_N gives the max)")

if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 6)
