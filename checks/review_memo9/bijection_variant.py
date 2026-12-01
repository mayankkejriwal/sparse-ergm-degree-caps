"""Exact check of Lemma 14.1's bijection G <-> (types, omega, Gamma) on n labelled vertices.

Direction 1: every graph G with max degree <= D decomposes into (O, T, B); check that
  omega=(O,T) is graph-valid, B's components are super-polymers with Delta<=D that fit omega
  (F1, F2), and are vertex-disjoint.
Direction 2: every graph-valid omega (types in calD) and every fitting family of vertex-disjoint
  super-polymers gives a simple graph G with Delta<=D whose decomposition is (O, T, Gamma).
Counts must match.
"""
import itertools, sys
from collections import defaultdict

n = int(sys.argv[1]); D = int(sys.argv[2])
V = list(range(n))
E = list(itertools.combinations(V, 2))
eidx = {e: i for i, e in enumerate(E)}
TRI = list(itertools.combinations(V, 3))
tri_edges = [tuple(eidx[p] for p in itertools.combinations(t, 2)) for t in TRI]
tri_mask = [sum(1 << b for b in te) for te in tri_edges]

def degs(mask):
    d = [0] * n
    for i, (a, b) in enumerate(E):
        if mask >> i & 1:
            d[a] += 1; d[b] += 1
    return d

def triangles(mask):
    return [k for k in range(len(TRI)) if mask & tri_mask[k] == tri_mask[k]]

def classes(mask):
    ts = triangles(mask)
    par = {t: t for t in ts}
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    byedge = defaultdict(list)
    for t in ts:
        for e in tri_edges[t]:
            byedge[e].append(t)
    for e, lst in byedge.items():
        for t in lst[1:]:
            par[f(t)] = f(lst[0])
    cl = defaultdict(list)
    for t in ts:
        cl[f(t)].append(t)
    return list(cl.values())

def edge_components(mask):
    # connected components of the graph formed by edges in mask
    comps = []
    rem = mask
    while rem:
        low = (rem & -rem).bit_length() - 1
        comp = 1 << low; verts = set(E[low])
        changed = True
        while changed:
            changed = False
            for i, (a, b) in enumerate(E):
                if rem >> i & 1 and not comp >> i & 1 and (a in verts or b in verts):
                    comp |= 1 << i; verts |= {a, b}; changed = True
        comps.append(comp); rem &= ~comp
    return comps

def decompose(G):
    cls = classes(G)
    transitive = 0
    for c in cls:
        for t in c:
            transitive |= tri_mask[t]
    O = G & ~transitive
    T = frozenset(c[0] for c in cls if len(c) == 1)
    B = 0
    for c in cls:
        if len(c) >= 2:
            for t in c:
                B |= tri_mask[t]
    return O, T, B

def verts_of(mask):
    s = set()
    for i, (a, b) in enumerate(E):
        if mask >> i & 1:
            s |= {a, b}
    return s

def is_superpolymer(g):
    if g == 0: return False
    if len(edge_components(g)) != 1: return False
    cls = classes(g)
    cover = 0
    for c in cls:
        if len(c) < 2: return False
        for t in c: cover |= tri_mask[t]
    if cover != g: return False
    return max(degs(g)) <= D

def omega_mask(O, T):
    m = O
    for t in T: m |= tri_mask[t]
    return m

def types(O, T):
    k = degs(O); t = [0] * n
    for tt in T:
        for v in TRI[tt]: t[v] += 1
    return k, t

def graph_valid(O, T):
    # O simple by construction; triangles edge-disjoint, disjoint from O, no extra triangle.
    tm = 0
    for t in T:
        if tm & tri_mask[t]: return False
        tm |= tri_mask[t]
    if tm & O: return False
    k, t = types(O, T)
    if any(k[i] + 2 * t[i] > D for i in V): return False
    return set(triangles(O | tm)) == set(T)

def fits(O, T, g):
    k, t = types(O, T)
    dg = degs(g)
    for v in verts_of(g):
        if dg[v] > D - k[v] - 2 * t[v]: return False   # F1
    w = omega_mask(O, T)
    U = w | g
    for tt in triangles(U):
        es = tri_edges[tt]
        in_w = any((w >> e & 1) and not (g >> e & 1) for e in es); in_g = any(g >> e & 1 for e in es)
        if in_w and in_g: return False                  # F2 (an edge in both counts for both)
    return True

# Direction 1
count_G = 0; images = set(); bad1 = 0
valid_omegas = []
for G in range(1 << len(E)):
    if max(degs(G)) > D: continue
    count_G += 1
    O, T, B = decompose(G)
    comps = tuple(sorted(edge_components(B)))
    ok = graph_valid(O, T) and all(is_superpolymer(c) and fits(O, T, c) for c in comps)
    vs = [verts_of(c) for c in comps]
    ok = ok and all(not (vs[i] & vs[j]) for i in range(len(vs)) for j in range(i))
    if not ok:
        bad1 += 1
    images.add((O, T, comps))
    if B == 0:
        valid_omegas.append((O, T))
print(f"n={n} D={D}: graphs with Delta<=D: {count_G}; direction-1 failures: {bad1}; distinct images {len(images)}")

# Direction 2
polys = [g for g in range(1, 1 << len(E)) if bin(g).count('1') >= 5 and is_superpolymer(g)]
print("super-polymers with Delta<=D:", len(polys))
pv = [verts_of(g) for g in polys]
count_pairs = 0; bad2 = 0
for (O, T) in valid_omegas:
    assert graph_valid(O, T)
    fit = [i for i, g in enumerate(polys) if fits(O, T, g)]
    # families of pairwise vertex-disjoint fitting polymers
    def families(start, used):
        yield ()
        for idx in range(start, len(fit)):
            i = fit[idx]
            if pv[i] & used: continue
            for rest in families(idx + 1, used | pv[i]):
                yield (i,) + rest
    for fam in families(0, set()):
        count_pairs += 1
        w = omega_mask(O, T); G = w; ok = True
        for i in fam:
            if G & polys[i]: ok = False
            G |= polys[i]
        if ok and max(degs(G)) <= D:
            O2, T2, B2 = decompose(G)
            comps = tuple(sorted(edge_components(B2)))
            ok = (O2, T2, comps) == (O, T, tuple(sorted(polys[i] for i in fam)))
        else:
            ok = False
        if not ok:
            bad2 += 1
            if bad2 <= 3: print("  counterexample:", O, sorted(T), [polys[i] for i in fam])
print(f"(omega, Gamma) pairs: {count_pairs}; direction-2 failures: {bad2}; match={count_pairs == count_G}")
