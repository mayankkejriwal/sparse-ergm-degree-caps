"""Configuration-level check of Lemma 14.1:
 (i) no defect D1-D6 (as defined in memo 8, Sec. 1)  <=>  omega is a simple graph whose
     triangles are exactly the triples, each triple a single class, O-links in no triangle;
 (ii) every valid omega arises from exactly prod k_i! t_i! configurations.
Exhaustive over all pairings x triple-partitions for several small degree sequences."""
import itertools, random, math
from collections import Counter

def pairings(items):
    if not items:
        yield []; return
    a = items[0]
    for i in range(1, len(items)):
        rest = items[1:i] + items[i+1:]
        for p in pairings(rest):
            yield [(a, items[i])] + p

def triples(items):
    if not items:
        yield []; return
    a = items[0]
    for i, j in itertools.combinations(range(1, len(items)), 2):
        rest = [x for k, x in enumerate(items) if k not in (0, i, j)]
        for p in triples(rest):
            yield [(a, items[i], items[j])] + p

def defects(links, tris):
    """links: list of (u,v) vertex pairs (units); tris: list of (u,v,w)."""
    d = Counter()
    for (u, v) in links:
        if u == v: d['D1'] += 1
    for a, b in itertools.combinations(links, 2):
        if a[0] != a[1] and frozenset(a) == frozenset(b): d['D2'] += 1
    for t in tris:
        if len(set(t)) < 3: d['D3'] += 1
    for a, b in itertools.combinations(tris, 2):
        if len(set(a) & set(b)) >= 2: d['D4'] += 1
    for l in links:
        for t in tris:
            if l[0] != l[1] and set(l) <= set(t): d['D5'] += 1
    # D6: triangle {i,j,l} on distinct vertices, three sides from three distinct units
    units = [('L', k, frozenset(l)) for k, l in enumerate(links) if l[0] != l[1]]
    for k, t in enumerate(tris):
        for p in itertools.combinations(set(t), 2):
            units.append(('T', k, frozenset(p)))
    for a, b, c in itertools.combinations(units, 3):
        if len({(a[0], a[1]), (b[0], b[1]), (c[0], c[1])}) < 3: continue
        vs = a[2] | b[2] | c[2]
        if len(vs) == 3 and len({a[2], b[2], c[2]}) == 3: d['D6'] += 1
    return d

def graph_valid(links, tris):
    edges = [frozenset(l) for l in links]
    if any(len(e) < 2 for e in edges): return False
    if any(len(set(t)) < 3 for t in tris): return False
    tedges = [frozenset(p) for t in tris for p in itertools.combinations(t, 2)]
    alle = edges + tedges
    if len(set(alle)) != len(alle): return False
    E = set(alle)
    vs = set().union(*E) if E else set()
    found = set()
    for a, b, c in itertools.combinations(sorted(vs), 3):
        if {frozenset((a, b)), frozenset((a, c)), frozenset((b, c))} <= E:
            found.add(frozenset((a, b, c)))
    return found == {frozenset(t) for t in tris}

def run(k, t):
    n = len(k)
    stubs = [v for v in range(n) for _ in range(k[v])]
    slots = [v for v in range(n) for _ in range(t[v])]
    stub_ids = list(range(len(stubs))); slot_ids = list(range(len(slots)))
    omega_count = Counter(); mism = 0; total = 0
    for P in pairings(stub_ids):
        links = [(stubs[a], stubs[b]) for a, b in P]
        for Q in triples(slot_ids):
            tris = [(slots[a], slots[b], slots[c]) for a, b, c in Q]
            total += 1
            nodef = sum(defects(links, tris).values()) == 0
            gv = graph_valid(links, tris)
            if nodef != gv:
                mism += 1
                if mism <= 3: print('   mismatch', links, tris, defects(links, tris), gv)
            if nodef:
                key = (frozenset(frozenset(l) for l in links), frozenset(frozenset(x) for x in tris))
                omega_count[key] += 1
    target = math.prod(math.factorial(x) for x in k) * math.prod(math.factorial(x) for x in t)
    counts = set(omega_count.values())
    print(f"k={k} t={t}: configs={total}, valid omegas={len(omega_count)}, "
          f"defect/graph-valid mismatches={mism}, per-omega counts={counts}, prod k!t!={target}")

random.seed(1)
seqs = [([1, 1, 2, 2, 1, 1], [1, 1, 1, 0, 1, 2]),
        ([2, 2, 2, 2, 0, 0], [1, 1, 1, 1, 1, 1]),
        ([0, 2, 2, 2, 2, 2], [2, 1, 1, 1, 1, 0])]
D = 4
for _ in range(4):
    while True:
        n = 7
        kt = [random.choice([(kk, tt) for kk in range(D + 1) for tt in range(3) if kk + 2 * tt <= D]) for _ in range(n)]
        k = [x[0] for x in kt]; t = [x[1] for x in kt]
        if sum(k) % 2 == 0 and sum(t) % 3 == 0 and sum(k) <= 10 and sum(t) <= 9 and sum(t) > 0:
            break
    seqs.append((k, t))
for k, t in seqs:
    run(k, t)
