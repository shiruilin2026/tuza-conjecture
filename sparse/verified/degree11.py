"""Finite proof of the degree-11 and degree-12 assertions in sparse.tex.
Run from this directory with Python 3.10 or later, without -O.
The only data are the triangle-free link census from gen12.cpp.
"""
import sys
from pathlib import Path
from itertools import combinations, permutations, product
from collections import Counter, defaultdict
from functools import lru_cache
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent / 'Tuza_Sparse_Certificates'))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'Tuza_Sparse_Certificates'))
from reduce_density137 import dom, failures
if not __debug__:
    raise RuntimeError('Assertions are required.')
rows = []
for line in open('rows12.txt'):
    n, a, b, t = map(int, line.split())
    m = a << 64 | b
    N = [0] * n
    for j in range(n):
        for i in range(j):
            if m >> j * (j - 1) // 2 + i & 1:
                N[i] |= 1 << j
                N[j] |= 1 << i
    rows.append((n, m, tuple(N)))

def elements(A):
    while A:
        yield ((A & -A).bit_length() - 1)
        A &= A - 1

def subs(A, k):
    for t in combinations(elements(A), k):
        yield sum((1 << u for u in t))

def matching(N, W):
    if not W:
        yield (0, ())
        return
    u = (W & -W).bit_length() - 1
    W ^= 1 << u
    yield from matching(N, W)
    for v in elements(N[u] & W):
        for U, M in matching(N, W ^ 1 << v):
            e = 1 << u | 1 << v
            yield (U | e, M + (e,))
names = ['a' * 4 + 'o' * 4 + 'h', 'b' * 4 + 'i' * 4 + 'j', 'c' * 4 + 'd' * 2 + 'k' * 2 + 'l', 'e' + 'f' * 4 + 'p' * 2 + 'm' * 2, 'g' * 10, 'n' * 10]

def R(k, x):
    return names[k][x]

@lru_cache(None)
def choices(N, W, T, A):
    """Enumerate matchings and covers. W indexes the terminal link.
 T consists of reserved joint tips and A lists the cross-center contacts.
 The returned fields are excess cost, missed contacts, matching, cover.
 Restrict the search to convenient witnesses. Every successful witness
 is independently checked after transport to the identified graph.
 """
    P = set()
    for U, M in matching(N, W):
        if any((U >> t & 1 for t in T)):
            continue
        edges = {1 << u | 1 << v for u in elements(W) for v in elements(W & N[u])}
        F = edges - set(M)
        for r in range(len(M) - 1, len(M) + 4):
            if r < 0:
                continue
            for C in subs(W, r):
                if any((e & C == 0 for e in F)):
                    continue
                miss = sum((1 << j for j, y in enumerate(A) if 1 << y & C == 0))
                P.add((r - len(M), miss, M, C))
    X = []
    for p, m, U, C in P:
        if any((b <= p and m & l == l and ((b, l) != (p, m)) for b, l, V, D in P)):
            continue
        X.append((p, m, U, C))
    return sorted(X)

def getlow():
    """One candidate per root orbit. Orbit assertions appear in root_check."""
    done = set()
    for k, (n, m, N) in enumerate(rows[:6]):
        for x in range(n):
            if R(k, x) in done:
                continue
            done.add(R(k, x))
            yield (R(k, x), N, x, tuple(elements(N[x])))
L0 = {p[0]: p[1:] for p in getlow()}

def gethigh(m, a, b):
    H = next((N for _, z, N in rows if m == z))
    U = tuple(elements(H[a]))
    V = tuple(elements(H[b]))
    return (H, (1 << len(H)) - 1 ^ 1 << a ^ 1 << b, U, V)

def filterchoices(N, W, T, Z, threshold):
    A = choices(N, W, T, Z)
    return tuple((a for a in A if a[0] <= threshold))

@lru_cache(None)
def basechoices(m, a, b, z, t):
    H, W, U, V = gethigh(m, a, b)
    T = tuple((i for i in (z, t) if i >= 0))
    Z = tuple(sorted(set(U) | set(V)))
    out = set()
    for y, M, edges, C in filterchoices(H, W, T, Z, len(T)):
        F = sum((1 << i for i, v in enumerate(U) if not C >> v & 1))
        G = sum((1 << i for i, v in enumerate(V) if not C >> v & 1))
        out.add((y, F, G, edges, C))
    return sorted(out)

@lru_cache(None)
def sidechoices(r, z, B):
    N, x, U = L0[r]
    W = (1 << len(N)) - 1 ^ 1 << x
    T = () if z < 0 else (U[z],)
    out = []
    for y, M, edges, C in filterchoices(N, W, T, U, 1 + int(z >= 0)):
        miss = sum((1 << i for i, b in enumerate(B) if M >> b & 1))
        out.append((y, miss, edges, C))
    return sorted(out)

def triples(m, a, b, r, s, B, C):
    """Combine local certificates using the two possible joint triangles."""
    H, W, U, V = gethigh(m, a, b)
    for z, t in product((-1,) + U, (-1,) + V):
        if z == t >= 0:
            continue
        p = (z >= 0) + (t >= 0)
        V0 = basechoices(m, a, b, z, t)
        if not V0:
            continue
        Y = sidechoices(r, B[U.index(z)] if z >= 0 else -1, B)
        Z = sidechoices(s, C[V.index(t)] if t >= 0 else -1, C)
        for f in V0:
            if f[0] + int(z >= 0) + int(t >= 0) > 2 * p:
                break
            for g in Y:
                if f[0] + g[0] + int(t >= 0) + int(bool(f[1] & g[1])) > 2 * p:
                    continue
                for h in Z:
                    if f[0] + g[0] + h[0] + int(bool(f[1] & g[1])) + int(bool(f[2] & h[1])) <= 2 * p:
                        yield (z, t, f, g, h)
bydeg = defaultdict(list)

def E(N):
    return [(i, j) for i in range(len(N)) for j in elements(N[i]) if i < j]
for k, (n, m, N) in enumerate(rows[:6]):
    for x in range(n):
        bydeg[N[x].bit_count()].append((k, x, dom(n, E(N), x)))

def generatecases(roots):
    for n, m, N in rows[6:216]:
        flags = []
        for x in range(n):
            d = N[x].bit_count()
            A = dom(n, E(N), x)
            f = ''.join(sorted(set((R(k, y) for k, y, B in bydeg[d] if R(k, y) in roots and failures(A, B, d)))))
            flags.append(f)
        for x, y in combinations(range(n), 2):
            if not flags[x] or not flags[y] or N[x] >> y & 1:
                continue
            p, q = sorted((x, y), key=lambda z: flags[z])
            yield (m, p, q, flags[p], flags[q], (N[p] & N[q]).bit_count())

def autos(N, fix=()):
    n = len(N)
    L = [i for i in range(n) if i not in fix]
    order = sorted(L, key=lambda i: sum((1 for j in L if N[i].bit_count() == N[j].bit_count())))

    def rec(T, k):
        if k == len(order):
            yield tuple((T[i] for i in range(n)))
            return
        i = order[k]
        for j in L:
            if N[i].bit_count() != N[j].bit_count() or j in T.values():
                continue
            if all((N[i] >> u & 1 == N[j] >> v & 1 for u, v in T.items())):
                T[i] = j
                yield from rec(T, k + 1)
                del T[i]
    yield from rec({i: i for i in fix}, 0)

@lru_cache(None)
def representatives(N, x):
    A = tuple(elements(N[x]))
    aut = tuple(autos(N, (x,)))
    P = {tuple((A.index(p[i]) for i in A)) for p in aut}
    return tuple((b for b in permutations(range(len(A))) if not any((tuple((p[i] for i in b)) < b for p in P))))

def positions(r):
    return representatives(*L0[r][:2])

def incidence(N, x, U, B):
    A = tuple(elements(N[x]))
    n = len(N)
    D = [i for i in range(n) if i != x and i not in A]
    return ({A[b]: u for b, u in zip(B, U)}, D)

def sides_graph(m, a, b, r, s, B, C):
    """Map the neighbors of a and b to global labels. Vertex 11 is the
 central vertex. Labels 0 to 10 are its neighbors, including a and b.
 For every other position of b, try a fresh vertex or an identification
 with an unused external neighbor of a respecting the old adjacencies.
 """
    H, W, U, V = gethigh(m, a, b)
    R, x, _ = L0[r]
    S, y, _ = L0[s]
    T, D = incidence(R, x, U, B)
    Z, F = incidence(S, y, V, C)
    T[x] = 11
    Z[y] = 11
    T.update({u: 12 + k for k, u in enumerate(D)})
    A = tuple(((next((i for i in T if T[i] == v)), j) for j, v in Z.items() if v in T.values()))

    def rec(i, A, Z):
        if i == len(F):
            yield (tuple((T[u] for u in range(len(R)))), tuple((Z[u] for u in range(len(S)))))
            return
        f = F[i]
        for d in D:
            if T[d] in Z.values():
                continue
            if all((R[d] >> u & 1 == S[f] >> v & 1 for u, v in A)):
                Z[f] = T[d]
                yield from rec(i + 1, A + ((d, f),), Z)
                del Z[f]
        Z[f] = 12 + len(D) + i
        yield from rec(i + 1, A, Z)
        del Z[f]
    yield from rec(0, A, Z)

@lru_cache(None)
def eg(N, T):
    return frozenset((1 << T[u] | 1 << T[v] for u, v in E(N)))

@lru_cache(None)
def repl(M, T):
    return frozenset((sum((1 << T[i] for i in elements(e))) for e in M))

def safe(J, K, L, MX, MY, MZ):
    """The other matchings have pairwise disjoint ends within each matching,
 so summing their edge masks gives their endpoint masks.
 """
    P = MX | MY | MZ
    for A, B, C, U, V in ((J, K, L, MY, MZ), (K, L, J, MX, MZ), (L, J, K, MX, MY)):
        F = sum(U) | sum(V)
        for e in A - B - C - P:
            if not e & F:
                return True
    return False

def transported(a, b, T, Z, links, record):
    """Rebuild a selected witness on its actual vertex labels.
    Verify the packed triangles, the cover of every triangle at a
    center, payment of every deleted terminal edge, and a surviving
    terminal edge. The search stores no precomputed inequality here.
    """
    t, u, h, i, j = record
    centers = (11, a, b)
    pack = []
    pay = set()

    def edge(e, f):
        return (min(e, f), max(e, f))

    def triangle(p, q, r):
        assert len({p, q, r}) == 3
        return {edge(p, q), edge(q, r), edge(r, p)}
    for p in (t, u):
        if p < 0:
            continue
        q = a if p == t else b
        pack.append(triangle(11, q, p))
    for center, labels, M, C in [(11, tuple(range(11)), h[3], h[4]), (a, T, i[2], i[3]), (b, Z, j[2], j[3])]:
        for e in M:
            d, f = (labels[v] for v in elements(e))
            pay.add(edge(d, f))
            pack.append(triangle(center, d, f))
        for k in elements(C):
            pay.add(edge(center, labels[k]))
    at_centers = set()
    known = set()
    for center, terminals in zip(centers, links[:3]):
        for e in terminals:
            d, f = elements(e)
            tri = triangle(center, d, f)
            known.update(tri)
            at_centers.add(frozenset(tri))
            if not pay & tri:
                raise AssertionError(('uncovered terminal edge', center, d, f))
    for q, W in [(a, T), (b, Z)]:
        root = W.index(11)
        vertex = links[3] if q == a else links[4]
        for index in elements(vertex[root]):
            tri = triangle(11, q, W[index])
            known.update(tri)
            at_centers.add(frozenset(tri))
            if not pay & tri:
                pay.add(edge(11, q))
    assert all((frozenset(tri) in at_centers for tri in pack))
    used = set().union(*pack)
    assert len(used) == 3 * len(pack)
    assert pay <= known and len(pay) <= 2 * len(pack)
    assert all((pay & tri for tri in at_centers))
    assert all(({d, f} & set(centers) or (d, f) in pay for d, f in used))
    for d, f in known:
        if (d, f) in used or {d, f} & set(centers):
            continue
        through = [p for p in centers if frozenset(triangle(d, f, p)) in at_centers]
        if len(through) != 1:
            continue
        if any(({d, f} & set(pair) and set(pair).isdisjoint(centers) for tri in pack if not any((through[0] in pair for pair in tri)) for pair in tri)):
            continue
        return
    raise AssertionError('no safety edge')

def testcase(m, a, b, r, s, B, C, until=0):
    H, W, U, V = gethigh(m, a, b)
    J = frozenset((1 << u | 1 << v for u, v in E(H) if a not in (u, v) and b not in (u, v)))
    R, x, _ = L0[r]
    S, y, _ = L0[s]
    cands = []
    ci = set()

    def candidates():
        for y in cands:
            yield y
        for z, t, f, g, h in gen:
            idx = (f[3], g[2], h[2])
            if idx in ci:
                continue
            ci.add(idx)
            out = (frozenset(f[3]), g[2], h[2], (z, t, f, g, h))
            cands.append(out)
            yield out
    gen = triples(m, a, b, r, s, B, C)
    count = 0
    fail = 0
    unsafe = 0
    first = []
    for T, Z in sides_graph(m, a, b, r, s, B, C):
        global allowed
        left = {t for i, t in enumerate(T) if t != 11 and marked(r, i)}
        right = {t for i, t in enumerate(Z) if t != 11 and marked(s, i)}
        if 'j' in (r, s) and left & right:
            allowed += 1
            continue
        if 'j' in (r, s) and permitted(m, a, b, r, s):
            special_count[m] += 1
            continue
        count += 1
        K = frozenset((e for e in eg(R, T) if not e >> 11 & 1))
        L = frozenset((e for e in eg(S, Z) if not e >> 11 & 1))
        ok = 0
        for M, N, O, record in candidates():
            Y = repl(N, T)
            F = repl(O, Z)
            if Y & F:
                continue
            ok = 1
            # An overlap here would give adjacent common neighbors of adjacent centers.
            assert not M & (Y | F)
            if safe(J, K, L, M, Y, F):
                transported(a, b, T, Z, (J, K, L, R, S), record)
                break
        else:
            if ok:
                unsafe += 1
            else:
                fail += 1
            if not first:
                first = [T, Z, ok]
            if until and unsafe + fail >= until:
                break
    return (count, fail, unsafe, first)

def distinct_cases(roots):
    """Each low root receives every bijection, up to its own symmetries."""
    for m, p, q, f, g, t in generatecases(roots):
        H, W, U, V = gethigh(m, p, q)
        if any(((a[p], a[q]) < (p, q) for a in autos(H))):
            continue
        for r, s in product(f, g):
            for B, C in product(positions(r), positions(s)):
                yield (m, p, q, r, s, B, C)

@lru_cache(None)
def marked(r, i):
    """A marked position is ordinary. Only position 8 of B is special."""
    N = L0[r][0]
    k = next((k for k, row in enumerate(rows[:6]) if row[2] == N))
    return R(k, i) != 'j'
special_count = Counter()

@lru_cache(None)
def permitted(m, a, b, r, s):
    H, W, U, V = gethigh(m, a, b)
    for y, z, c in [(a, b, s)] * (r == 'j') + [(b, a, r)] * (s == 'j'):
        dy = [H[t].bit_count() for t in elements(H[y])]
        dz = [H[t].bit_count() for t in elements(H[z])]
        if (m, y, z) not in [(16004910334932992, 5, 0), (14207007804854016, 5, 4), (14207007804854016, 4, 5), (14418524731564032, 6, 0)]:
            return False
        if H[z].bit_count() <= 3:
            if c == 'j' or max(dy) > 4 or min(dz) < 5:
                return False
        elif c not in 'hjl' or sum((x >= 5 for x in dy)) > 2 or sum((x >= 5 for x in dz)) > 2:
            return False
        if c == 'i':
            return False
    return True

def root_check():
    """Check the three exceptions, the low root orbits, degree twelve,
    and the degree-eleven independence condition.
    """
    for m, p in [(16004910334932992, [(5, 0)]), (14207007804854016, [(5, 4), (4, 5)]), (14418524731564032, [(6, 0)])]:
        H = next((N for n, k, N in rows if m == k))
        pairs = {(a[y], a[z]) for y, z in p for a in autos(H)}
        for z in range(len(H)):
            assert len({u for u, v in pairs if v == z}) <= 1
    assert Counter((n for n, m, N in rows)) == Counter({9: 4, 10: 2, 11: 210, 12: 34})
    assert [m for n, m, N in rows[:6]] == [4067537664, 4135170816, 4202041088, 27632108976, 761755033760, 1034927321856]
    assert [n for n, m, N in rows] == sorted((n for n, m, N in rows))
    for k, (n, m, N) in enumerate(rows[:6]):
        orbit = list(autos(N))
        for x in range(n):
            r = R(k, x)
            assert N == L0[r][0] and any((p[x] == L0[r][1] for p in orbit))
    hist = Counter()
    for n, m, N in rows[216:]:
        flags = []
        for x in range(n):
            d = N[x].bit_count()
            A = dom(n, E(N), x)
            f = {R(k, y) for k, y, B in bydeg[d] if failures(A, B, d)}
            if f:
                flags.append(f)
        assert len(flags) <= 4
        if len(flags) > 2:
            assert all((f == {'j'} for f in flags))
        if any(('b' in f for f in flags)):
            assert len(flags) == 1
        hist[len(flags)] += 1
    print('Degree 12 flags by number of possible positions', sorted(hist.items()))
    rooted = 0
    adjacent = 0
    endpoint = 0
    for n, m, N in rows[6:216]:
        P = set()
        for x in range(n):
            d = N[x].bit_count()
            A = dom(n, E(N), x)
            if any(R(k, y) in 'ac' and failures(A, B, d) for k, y, B in bydeg[d]):
                for p, g in permutations(elements(N[x]), 2):
                    if N[p].bit_count() == 4 and N[g].bit_count() == 5:
                        endpoint += 1
                        assert (N[p] & N[g]).bit_count() >= 3
            if any((R(k, y) == 'b' and failures(A, B, d) for k, y, B in bydeg[d])):
                P.add(x)
                # A contact to a low link B at one of positions 0 through 3.
                for p in elements(N[x]):
                    if N[p].bit_count() < 4:
                        continue
                    if N[p].bit_count() == 4:
                        for g in range(n):
                            if N[g].bit_count() == 5:
                                adjacent += 1
                                assert (N[x] | N[p]) >> g & 1
                    for g in elements(N[p]):
                        if N[g].bit_count() == 5:
                            rooted += 1
                            assert not N[x] & ~N[g]
        assert not any((u in P and v in P for u, v in E(N)))
    assert endpoint == 10
    print('Endpoint triples', endpoint)
    assert rooted == 45 and adjacent == 46
    print('Rooted tests for inclusion and adjacency', rooted, adjacent)

def main():
    global allowed
    root_check()
    allowed = 0
    total = 0
    per = Counter()
    assignments = 0
    for case in distinct_cases('abcdefghijklmnop'):
        n, f, g, x = testcase(*case, until=1)
        assert not f and (not g), (case, x)
        total += n
        assignments += 1
        per['j' in case[3:5]] += n
        if assignments % 100 == 0:
            repl.cache_clear()
    assert assignments == 33475 and (per[False], per[True], allowed) == (387177, 2388, 276845)
    assert sorted(special_count.values()) == [3, 45, 75]
    print('Link assignments', assignments)
    print('Reductions without and with a special position', per[False], per[True])
    print('Overlaps settled by the second alternative', allowed)
    print('Exceptional profiles by link', sorted(special_count.items()))
    print('Total profiles', total + allowed + sum(special_count.values()))
if __name__ == '__main__':
    main()
