"""Independent referee check of the exploration encoding in memo 4 / memo 6 (Lemma 4 / 4').

1. Enumerate every triangle-connected edge set F on n labelled vertices (own code).
   Triangle-connected: every edge in a triangle of F, and the 'share an edge' graph on the
   triangles of F is connected.
2. For every F and EVERY choice of root edge r in F, run the breadth-first exploration of
   memo 6 (set-encoded; all apices of a processed edge classified against K before it is processed),
   producing an abstract record: for each processed edge in queue order,
   (set of labels for A/B2 apices, set of (side, index) for B1 apices).
3. Decode (r, record) without looking at F and check decode == F  (=> injectivity).
4. Check the record is an abstract tree with the stated pool sizes:
   labels subset of [n] \ {x,y}; B1 indices per side in range(D-1) with D = Delta(F);
   root list nonempty and all type A; each edge of F is a node exactly once; weight identity
   q^{e(F)} c^{v(F)} = q c^2 * prod(items) with A: c q^2, B2: q^2, B1: q.
5. Also check injectivity across F directly via a dictionary keyed by (r, record).
6. Same for the memo-4 variant (sequential classification; types A/B2 recorded; ordered list).
"""
import itertools, sys
from collections import deque

def enum_tc(n):
    pairs = list(itertools.combinations(range(n), 2))
    idx = {p: i for i, p in enumerate(pairs)}
    tris = [((a, b), (a, c), (b, c)) for a, b, c in itertools.combinations(range(n), 3)]
    tmask = [(1 << idx[t[0]]) | (1 << idx[t[1]]) | (1 << idx[t[2]]) for t in tris]
    M = len(pairs)
    out = []
    for mask in range(1, 1 << M):
        T = [i for i, m in enumerate(tmask) if mask & m == m]
        if not T:
            continue
        cov = 0
        for i in T:
            cov |= tmask[i]
        if cov != mask:
            continue
        # connectivity of triangles via shared edges (BFS over triangles)
        seen = {T[0]}
        stack = [T[0]]
        while stack:
            i = stack.pop()
            for j in T:
                if j not in seen and bin(tmask[i] & tmask[j]).count('1') == 1:
                    seen.add(j); stack.append(j)
        if len(seen) != len(T):
            continue
        out.append(frozenset(pairs[i] for i in range(M) if mask >> i & 1))
    return out

def e(u, v):
    return (u, v) if u < v else (v, u)

def nbrs(Eset, u):
    return {b if a == u else a for (a, b) in Eset if a == u or b == u}

def encode(F, r, variant='new'):
    adj = {}
    for (a, b) in F:
        adj.setdefault(a, set()).add(b); adj.setdefault(b, set()).add(a)
    K = {r}; W = set(r); Q = deque([r]); rec = []
    Kadj = {r[0]: {r[1]}, r[1]: {r[0]}}
    weight_items = []  # list of item types for weight identity
    while Q:
        x, y = Q.popleft()
        Z = sorted(adj[x] & adj[y])
        labels = []; b1 = []; newedges = []
        if variant == 'new':
            Kb = set(K); Wb = set(W); Kadjb = {u: set(s) for u, s in Kadj.items()}
            for z in Z:
                ex, ey = e(x, z), e(y, z)
                ix, iy = ex in Kb, ey in Kb
                if ix and iy:
                    continue
                if not ix and not iy:
                    typ = 'A' if z not in Wb else 'B2'
                    labels.append(z); weight_items.append(typ)
                    newedges.append((z, [ex, ey]))
                elif iy:  # yz in K, new edge xz
                    pool = sorted(Kadjb.get(y, set()) - {x})
                    b1.append(('y', pool.index(z))); weight_items.append('B1')
                    newedges.append((z, [ex]))
                else:
                    pool = sorted(Kadjb.get(x, set()) - {y})
                    b1.append(('x', pool.index(z))); weight_items.append('B1')
                    newedges.append((z, [ey]))
            for z, es in newedges:  # canonical order: by z, then the listed edges
                for ed in es:
                    K.add(ed); Q.append(ed)
                    a, b = ed; Kadj.setdefault(a, set()).add(b); Kadj.setdefault(b, set()).add(a)
                W.add(z)
            rec.append((frozenset(labels), frozenset(b1)))
        else:  # memo 4: sequential, ordered list, types recorded
            items = []
            for z in Z:
                ex, ey = e(x, z), e(y, z)
                ix, iy = ex in K, ey in K
                if ix and iy:
                    continue
                if not ix and not iy:
                    typ = 'A' if z not in W else 'B2'
                    items.append((typ, z)); weight_items.append(typ); es = [ex, ey]
                elif iy:
                    pool = sorted(Kadj.get(y, set()) - {x})
                    items.append(('B1', 'y', pool.index(z))); weight_items.append('B1'); es = [ex]
                else:
                    pool = sorted(Kadj.get(x, set()) - {y})
                    items.append(('B1', 'x', pool.index(z))); weight_items.append('B1'); es = [ey]
                for ed in es:
                    K.add(ed); Q.append(ed)
                    a, b = ed; Kadj.setdefault(a, set()).add(b); Kadj.setdefault(b, set()).add(a)
                W.add(z)
            rec.append(tuple(items))
    return tuple(rec), K, weight_items

def decode(r, rec, variant='new'):
    K = {r}; W = set(r); Q = deque([r]); Kadj = {r[0]: {r[1]}, r[1]: {r[0]}}
    it = iter(rec)
    while Q:
        x, y = Q.popleft()
        node = next(it)
        if variant == 'new':
            labels, b1 = node
            newedges = []
            for z in labels:
                newedges.append((z, [e(x, z), e(y, z)]))
            for side, i in b1:
                if side == 'y':
                    z = sorted(Kadj[y] - {x})[i]; newedges.append((z, [e(x, z)]))
                else:
                    z = sorted(Kadj[x] - {y})[i]; newedges.append((z, [e(y, z)]))
            newedges.sort()
            zs = [z for z, _ in newedges]
            assert len(set(zs)) == len(zs), 'apex repeated'
            for z, es in newedges:
                for ed in es:
                    assert ed not in K
                    K.add(ed); Q.append(ed)
                    a, b = ed; Kadj.setdefault(a, set()).add(b); Kadj.setdefault(b, set()).add(a)
                W.add(z)
        else:
            for item in node:
                if item[0] in ('A', 'B2'):
                    z = item[1]; es = [e(x, z), e(y, z)]
                else:
                    _, side, i = item
                    if side == 'y':
                        z = sorted(Kadj[y] - {x})[i]; es = [e(x, z)]
                    else:
                        z = sorted(Kadj[x] - {y})[i]; es = [e(y, z)]
                for ed in es:
                    assert ed not in K
                    K.add(ed); Q.append(ed)
                    a, b = ed; Kadj.setdefault(a, set()).add(b); Kadj.setdefault(b, set()).add(a)
                W.add(z)
    rest = list(it)
    assert not rest, 'record longer than exploration'
    return frozenset(K)

def check(n, allroots=True):
    Fs = enum_tc(n)
    print('n =', n, 'triangle-connected sets:', len(Fs), flush=True)
    for variant in ('new', 'old'):
        seen = {}
        bad = 0; maxlab = 0; maxb1 = 0; checked = 0
        for F in Fs:
            V = {u for ed in F for u in ed}
            D = max(len(nbrs(F, u)) for u in V)
            roots = sorted(F) if allroots else [min(F)]
            for r in roots:
                rec, K, items = encode(F, r, variant)
                checked += 1
                if K != F:
                    bad += 1; print('exploration did not cover F', sorted(F), r); continue
                if decode(r, rec, variant) != F:
                    bad += 1; print('DECODE FAIL', variant, sorted(F), r)
                key = (r, rec)
                if key in seen and seen[key] != F:
                    bad += 1; print('COLLISION', variant, sorted(F), sorted(seen[key]), r)
                seen[key] = F
                # pool-size and structure checks
                assert len(rec) == len(F), 'each edge processed exactly once'
                nA = items.count('A'); nB2 = items.count('B2'); nB1 = items.count('B1')
                assert 1 + 2 * nA + 2 * nB2 + nB1 == len(F)
                assert 2 + nA == len(V)
                if variant == 'new':
                    lab0, b10 = rec[0]
                    assert len(lab0) >= 1 and not b10, 'root list nonempty, labels only'
                    for (labels, b1) in rec:
                        maxlab = max(maxlab, len(labels))
                        for side in ('x', 'y'):
                            ids = [i for s, i in b1 if s == side]
                            assert all(0 <= i < D - 1 for i in ids), ('B1 index out of pool', D, ids)
                            maxb1 = max(maxb1, len(ids))
                    assert items[:len(lab0)] == ['A'] * len(lab0), 'root apices all type A'
        print(' variant', variant, 'records checked', checked, 'distinct keys', len(seen), 'failures', bad,
              'max labels per node', maxlab, 'max B1 per side', maxb1, flush=True)

if __name__ == '__main__':
    n = int(sys.argv[1]); allroots = (sys.argv[2] == 'all') if len(sys.argv) > 2 else True
    check(n, allroots)
