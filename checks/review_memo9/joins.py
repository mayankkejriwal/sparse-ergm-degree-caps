"""Lemma 14.4: for unions of >=2 distinct, overlapping defect occurrences realised in random dense
small configurations, compare true join count j (stub pairs + sum over triples of (#required slots - 1))
with #named vertices v, and with the memo's 'union of cycle edges' count."""
import random, itertools
random.seed(0)
def occurrences(stubs, slots, P, Q):
    # stubs/slots: list of vertex labels; P: list of stub-id pairs; Q: list of slot-id triples
    occ = []
    L = [frozenset(p) for p in P]
    for p in P:
        if stubs[p[0]] == stubs[p[1]]: occ.append(('D1', frozenset([('L', frozenset(p))])))
    for p, r in itertools.combinations(P, 2):
        if stubs[p[0]] != stubs[p[1]] and {stubs[p[0]], stubs[p[1]]} == {stubs[r[0]], stubs[r[1]]}:
            occ.append(('D2', frozenset([('L', frozenset(p)), ('L', frozenset(r))])))
    for t in Q:
        for a, b in itertools.combinations(t, 2):
            if slots[a] == slots[b]: occ.append(('D3', frozenset([('S', frozenset((a, b)))])))
    # sides: (unit id, vertex pair, requirement)
    sides = []
    for k, p in enumerate(P):
        if stubs[p[0]] != stubs[p[1]]: sides.append((('L', k), frozenset((stubs[p[0]], stubs[p[1]])), ('L', frozenset(p))))
    for k, t in enumerate(Q):
        for a, b in itertools.combinations(t, 2):
            if slots[a] != slots[b]: sides.append((('T', k), frozenset((slots[a], slots[b])), ('S', frozenset((a, b)))))
    for s1, s2 in itertools.combinations(sides, 2):
        if s1[0] != s2[0] and s1[1] == s2[1]:
            kind = {s1[0][0], s2[0][0]}
            name = 'D4' if kind == {'T'} else ('D5' if kind == {'L', 'T'} else None)
            if name: occ.append((name, frozenset([s1[2], s2[2]])))
    for s1, s2, s3 in itertools.combinations(sides, 3):
        if len({s1[0], s2[0], s3[0]}) == 3 and len({s1[1], s2[1], s3[1]}) == 3 and len(s1[1] | s2[1] | s3[1]) == 3:
            occ.append(('D6', frozenset([s1[2], s2[2], s3[2]])))
    return list({o[1]: o for o in occ}.values())

def stats(group, stubs, slots, slot_triple):
    reqs = set().union(*[o[1] for o in group])
    links = {r[1] for r in reqs if r[0] == 'L'}
    trip = {}
    for r in reqs:
        if r[0] == 'S':
            for s in r[1]: trip.setdefault(slot_triple[s], set()).add(s)
    j = len(links) + sum(len(s) - 1 for s in trip.values())
    verts = {stubs[s] for l in links for s in l} | {slots[s] for ss in trip.values() for s in ss}
    medges = len(links) + len({r for r in reqs if r[0] == 'S'})
    return len(verts), j, medges

worst = None; n_checked = 0; miscount = 0; ex = None
for trial in range(3000):
    nv = random.randint(3, 5)
    stubs = [random.randrange(nv) for _ in range(2 * random.randint(1, 4))]
    slots = [random.randrange(nv) for _ in range(3 * random.randint(1, 3))]
    P = list(range(len(stubs))); random.shuffle(P); P = [tuple(P[i:i+2]) for i in range(0, len(P), 2)]
    Q = list(range(len(slots))); random.shuffle(Q); Q = [tuple(Q[i:i+3]) for i in range(0, len(Q), 3)]
    slot_triple = {s: k for k, t in enumerate(Q) for s in t}
    occ = occurrences(stubs, slots, P, Q)
    vert = lambda o: stats([o], stubs, slots, slot_triple)
    for o in occ:  # single occurrences: v == j
        v, j, _ = vert(o); assert v == j, (o, v, j)
    for r in (2, 3):
        for grp in itertools.combinations(occ, r):
            # require connected overlap (shared vertex)
            vs = [ {stubs[s] for q in o[1] if q[0]=='L' for s in q[1]} | {slots[s] for q in o[1] if q[0]=='S' for s in q[1]} for o in grp]
            adj = {0}; ch = True
            while ch:
                ch = False
                for i in range(r):
                    if i not in adj and any(vs[i] & vs[k] for k in adj): adj.add(i); ch = True
            if len(adj) < r: continue
            v, j, me = stats(grp, stubs, slots, slot_triple)
            n_checked += 1
            if worst is None or j - v < worst: worst = j - v
            if me > j:
                miscount += 1
                if ex is None or me - j > ex[0]: ex = (me - j, [o[0] for o in grp], v, j, me)
print("connected unions of 2-3 distinct occurrences checked:", n_checked)
print("min (joins - vertices):", worst)
print("unions where memo's edge count exceeds true joins:", miscount, " example (excess, types, v, j, edges):", ex)
