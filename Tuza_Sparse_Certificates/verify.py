"""Exact certificate checker for Tuza_Sparse.tex, sections on general graphs.

Run python3 verify.py with profiles.jsonl in the same directory.
All sets of edges use two-character strings with the endpoints in order.
Enumeration uses a single character per vertex. No external package is needed.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Run without -O or -OO so assertions are checked")
folder = Path(__file__).resolve().parent
V7 = '0123456'
V8 = V7 + '7'


def edge(x, y):
    return x + y if x < y else y + x


def mask_edges(V):
    return frozenset(edge(x, y) for x, y in combinations(V, 2))


def transform(E, p):
    return frozenset(edge(p.get(x, x), p.get(y, y)) for x, y in E)


def canon(E, perms):
    return min(''.join(sorted(transform(E, p))) for p in perms)


def decode(g):
    assert len(g) % 2 == 0
    E = frozenset(g[i:i+2] for i in range(0, len(g), 2))
    assert all(x < y for x, y in E)
    return E


def N(E, x):
    return {v for e in E if x in e for v in e if v != x}


def cert(E, centers, p, c, z, chain=(), complete=False):
    """Check a local deduction. All center neighborhoods must be complete.
    The final witness uses precisely the terminal edges of the packing
    as its additional deletions. Intermediate witnesses give explicit
    deletion bit masks on E in lexicographic order.
    """
    V = set(''.join(E))
    S = set(centers)
    assert S <= V
    core = {e for e in E if set(e) & S}
    unknown = set() if complete else (mask_edges(V - S) - E)
    for x in S:
        unknown -= mask_edges(N(E, x))
    ts = [mask_edges(t) for t in combinations(V, 3) if mask_edges(t) <= E]
    free_of_exterior = set()

    def check(pack, cover, d=None):
        C = decode(cover)
        assert pack and all(len(t) == len(set(t)) == 3 for t in pack)
        D = set().union(*(mask_edges(t) for t in pack))
        assert D <= E and len(D) == 3*len(pack) and C <= E
        if d is None:
            removed = core | D
        else:
            assert 0 <= d < (1 << len(E))
            removed = core | {e for i, e in enumerate(sorted(E)) if (d >> i) & 1}
            assert D <= removed
        assert removed <= core | C | free_of_exterior
        assert all(t & C or not t & removed for t in ts)
        return removed, 2*len(pack) - len(C)

    for group in chain:
        new = set()
        for e, i, P, j, Q in group:
            lost, a = check(*P, d=i)
            keep, b = check(*Q, d=j)
            assert a == b == 0 and e in lost - keep and e not in core
            assert not any(set(e) & set(f) for f in unknown)
            assert not any(e in t and not t & keep for t in ts)
            new.add(e)
        free_of_exterior.update(new)

    assert len(p) % 3 == 0
    removed, gain = check([p[i:i+3] for i in range(0, len(p), 3)], c)
    if z == '-':
        assert gain > 0
    else:
        assert gain == 0 and len(z) == len(set(z)) == 4 and set(z) <= V - S
        a, b, x, y = z
        assert mask_edges(a+b+x) | mask_edges(a+b+y) <= E - removed
        assert edge(x, y) not in (E - removed) | unknown


def certificates():
    centers = {'77':'vw', '78':'vw', 'small':'vw', '58':'vw', 'one':'v',
               '79':'vw', 'close':'vw', 'end':'vw', 'Y':'vwx', '777':'vwx'}
    w = defaultdict(set)
    result = Counter()
    for line in open(folder / 'profiles.jsonl'):
        kind, g, p, c, z, *history = json.loads(line)
        E = decode(g)
        assert E not in w[kind]
        # The two nonadjacent small centers at overlap three include
        # all cross-edge assignments, as checked in small().
        complete = (kind == 'small' and ('vw' in E or
                    len(N(E, 'v') & N(E, 'w')) == 3))
        cert(E, centers[kind], p, c, z, *history, complete=complete or kind=='Y')
        w[kind].add(E)
        result[kind, 'chain' if history else 'diamond' if z != '-' else 'strict'] += 1
    print("Certificates checked by family and final rule")
    for k, n in sorted(result.items()):
        print("  ", *k, n)
    return w


def red(L, E):
    """Endpoint-local matching test."""
    g = sorted(E & mask_edges(L))
    for m in range(1, len(L)//2 + 1):
        for M in combinations(g, m):
            W = set(''.join(M))
            if len(W) < 2*m:
                continue
            J = [e for e in g if e not in M and W.intersection(e)]
            if any(all(set(C).intersection(e) for e in J) for C in combinations(L, m)):
                return True
    return False


def normalize(V, E, refine=False):
    """Canonical representative by degree classes, refining at order eight."""
    A = {x:N(E, x) for x in V}
    D = {x:len(A[x]) for x in V}
    while refine:
        keys = {x:(D[x], tuple(sorted(D[t] for t in A[x]))) for x in V}
        classes = sorted(set(keys.values()))
        refine = len(classes) > len(set(D.values()))
        D = {x:classes.index(keys[x]) for x in V}
    parts = defaultdict(list)
    for x in V:
        parts[D[x]].append(x)
    orders = product(*(permutations(parts[d]) for d in sorted(parts)))
    return canon(E, (dict(zip(''.join(''.join(t) for t in b), V)) for b in orders))


def perfect_witness(E):
    """Order eight only. Can deletion of a perfect matching leave
    a prescribed half-set independent?
    """
    @lru_cache(None)
    def pm(U):
        if not U:
            return True
        v = min(U)
        return any(pm(U - {v, w}) for w in N(E, v) & U)

    for B in combinations(V8, 4):
        forced = E & mask_edges(B)
        K = set(''.join(forced))
        if len(K) == 2*len(forced) and pm(frozenset(V8) - K):
            return True
    return False


def links():
    orders = [1, 1, 2, 4, 11, 34, 156, 1044, 12346]
    graphs = {''}
    seven, eight = [], []
    for n in range(1, 9):
        V = V8[:n]
        graphs = {normalize(V, decode(g) | {x+V[-1] for i, x in enumerate(V[:-1])
                                            if (b >> i) & 1}, n == 8)
                  for g in graphs for b in range(1 << (n-1))}
        assert len(graphs) == orders[n]
        if n == 6:
            all6 = {decode(normalize(V,decode(g),True)) for g in graphs}
            assert len(all6) == 156
        if n == 7:
            all7 = {decode(normalize(V7, decode(g), True)) for g in graphs}
            assert len(all7) == 1044
        for g in sorted(graphs):
            E = decode(g)
            A = {x:N(E, x) for x in V}
            if min(map(len, A.values())) < 2:
                continue
            if any(len(A[x]) == len(A[y]) == 2 and A[x] & A[y] for x, y in E):
                continue
            if n == 8:
                if not perfect_witness(E):
                    eight.append(E)
                continue
            U = {V[0]}
            for _ in V:
                U = set.union(U, *(A[x] for x in U))
            if len(U) < n or red(V, E):
                continue
            assert n >= 5
            if n < 7:
                absent = mask_edges(V) - E
                assert len(set(''.join(absent))) == 2*len(absent)
            else:
                seven.append(E)
    print("Candidate seven- and eight-links", len(seven), len(eight))
    assert len(seven) == 109 and len(eight) == 514
    return seven, eight, all6, all7

# Enumerate rooted pairs at an edge of multiplicity four or more.
def pairs(seven):
    groups = defaultdict(lambda: defaultdict(set))
    for E in seven:
        for x in '0123456':
            N = ''.join((y for y in '0123456' if ''.join(sorted(x + y)) in E))
            d = len(N)
            if d < 4:
                continue
            X = ''.join((y for y in '0123456' if y not in x + N))
            key = 'abcdef'[:d]
            other = 'pq'[:6 - d]
            W = transform(E, dict(zip(x + N + X, 'w' + key + other)))
            shared = mask_edges(key)
            forms = []
            best = None
            for order in permutations(key):
                p = dict(zip(key, order))
                J = transform(W & shared, p)
                sig = ''.join(sorted(J))
                if best == None or sig < best:
                    best = sig
                    forms = []
                if sig == best:
                    forms.extend((transform(W, dict(zip(key + other, order + z))) for z in permutations(other)))
            uniq = set(forms)
            k = min((''.join(sorted(F)) for F in uniq))
            groups[d, best][k] |= uniq
    for (d, sig), data in sorted(groups.items()):
        key = 'abcdef'[:d]
        R = 'pq'[:6 - d]
        S = 'rs'[:6 - d]
        sw = dict(zip('vwpqrs', 'wvrs' + 'pq'))
        perms = [dict(zip(key + R + S, p + q + r)) for p, q, r in product(permutations(key), permutations(R), permutations(S)) if ''.join(sorted(transform({sig[i:i + 2] for i in range(0, len(sig), 2)}, dict(zip(key, p))))) == sig]
        perms += [{**p, **{k: sw[t] for k, t in p.items() if t in sw}, 'v': 'w', 'w': 'v'} for p in perms]
        seen = set()
        for i in sorted(data):
            e = min(data[i], key=lambda f: sorted(f))
            for j in sorted(data):
                if i > j:
                    continue
                for F in sorted(data[j], key=lambda f: sorted(f)):
                    Y = e | transform(F, sw) | {'vw'} | {'v' + z if z > 'v' else z + 'v' for z in key + R} | {'w' + z if z > 'w' else z + 'w' for z in key + S}
                    if Y in seen:
                        continue
                    seen.update((transform(Y, p) for p in perms))
                    yield (d, Y)


# Small-center cases. Profiles with a known missing pair use its assigned labels.
def lowpairs(r):
    V = 'abcde'
    W = V[:r] + 'fgh'[:5 - r]
    seen = set()
    pairs = [(x, y) for x in [None, *sorted(mask_edges(V))] for y in [None, *sorted(mask_edges(W))] if x not in mask_edges(W) and y not in mask_edges(V) or x == y]

    def cat(x):
        return 0 if not x else sum((v in W[:r] for v in x)) + 1
    for x, y in pairs:
        k = (tuple(sorted((cat(x), cat(y)))), int(bool(x and y and set(x) & set(y))))
        if k in seen:
            continue
        seen.add(k)
        E = mask_edges('v' + V) - {x} | mask_edges('w' + W) - {y}
        yield (E, x, y)


def profiles(case, d):
    A = 'abcd' if case < 2 else 'abc'
    extras = 'rstuz'[:d - len(A) - 1]
    core = mask_edges('vwabcd') - {0: set(), 1: {'ab'}, 2: {'dw'}}[case]
    L = 'v' + A + extras
    add = sorted(mask_edges(A + extras) - mask_edges(A))
    perms = [dict(zip(A + extras, ''.join(x + y))) for x in permutations(A) for y in permutations(extras) if case != 1 or set(x[:2]) == set('ab')]
    seen = set()
    for m in range(1 << len(add)):
        if m in seen:
            continue
        E = core | {e for i, e in enumerate(add) if m >> i & 1} | {''.join(sorted('w' + x)) for x in extras}
        if any((sum((1 for e in E if set(e) <= set(L) and x in e)) < 2 for x in extras)):
            continue
        for p in perms:
            EP = transform(E,p)
            seen.add(sum(1 << i for i,e in enumerate(add) if e in EP))
        if red(L, E):
            continue
        yield E


def small():
    yield mask_edges('vwabcd')
    yield (mask_edges('vwabcd') - {'ab'})
    A = mask_edges('vwabcd') - {'dw'} | mask_edges('rwabc')
    yield A
    yield (A | {'dr'})
    for j in (0, 1):
        yield from profiles(j, 7)
    for E in profiles(2, 7):
        if mask_edges('abcrst') <= E:
            continue
        for i in range(8):
            yield (E | {z for j, z in enumerate(('dr', 'ds', 'dt')) if i >> j & 1})
    for r in (4, 5, 3):
        for E, x, y in lowpairs(r):
            if r >= 4:
                yield E
            elif x is not None or y is not None:
                for i in range(16):
                    yield (E | {z for j, z in enumerate(('df', 'dg', 'ef', 'eg')) if i >> j & 1})


# Triple centers.
def check_577():
    for i, p, c in ((3, 'advatwbcvbdsbrwcdrcsw', 'adatawbcbrbsbvcrcscvdtrstw'), (2, 'acvadraswbdubvwcdscrw', 'acarasavbdbubwcrcscvdurstw'), (1, 'abvadqatwbcwbdrcdvrswacr', 'abacaqaratbcbrcrdqdudvrsswtwvw'), (0, 'abwacvadpbdvcdqcrwstwbcp', 'abacapawbcbpbwcpcqcrcwdqdudvrwst')):
        X = 'rst'
        Y = 'rst'[:i] + 'pqu'[i:]
        E = mask_edges('vwabcd') - {'dw'} | mask_edges('wabc' + X) | mask_edges('dabc' + Y)
        P = [p[j:j + 3] for j in range(0, len(p), 3)]
        C = decode(c)
        D = set().union(*(mask_edges(t) for t in P))
        assert C <= E and D <= E and (len(D) == 3 * len(P))
        assert all((len(set(t)) == 3 for t in P))
        assert all((set(e) & set('vwd') or e in C for e in D))
        for t in combinations(set(''.join(E)), 3):
            if set(t) & set('vwd') and mask_edges(t) <= E:
                assert mask_edges(t) & C
        if i:
            assert len(C) < 2 * len(P)
        else:
            assert len(C) == 2 * len(P)
            assert mask_edges('ars') | mask_edges('art') <= E - D and 'st' in D
    print('Verified four triple-center profiles.')


def triple():
    for extra in [set(), {'ad'}, {'ad', 'bd'}]:
        for i in range(3):
            X = 'pq'
            Y = 'pq'[:i] + 'rs'[i:]
            E = mask_edges('abc') - ({'ab'} if len(extra) == 2 else set()) | extra | {'vw', 'vx'}
            E = E | {a + b for a in 'abcd' for b in set('vwxu' + X + Y)} | {'uv'} | {p + 'w' for p in X} | {p + 'x' for p in Y}
            yield E



def small_centers(w):
    assert w['small'] == set(small())
    assert w['58'] == set(profiles(0,8)) | set(profiles(1,8))
    assert w['777'] == set(triple())

    # The degree-ten cases. Label s denotes the degree-ten vertex,
    # v,w the small vertices and x,t two degree-seven neighbors
    # of s, nonadjacent to one another. The single case omits t.
    A = mask_edges('svxabe') - {'ex'} | mask_edges('sxabcdf')
    Y = {A | mask_edges('swcdef') - {'ef'}}
    for r,p,q in ('ecd','fcd','fec','fac'):
        K = A | (mask_edges('swt'+r+p+q)-{r+'t'}) | mask_edges('st'+'abcdef'.replace(r,''))
        for add in (set(), {'ef'}):
            Y.add(K|add)
    assert w['Y'] == Y
    check_577()
    print("Small-center and triple-profile coverage checked")

# Colored signatures on links and their common neighborhoods. The key
# contains the color/degree sequence and the lexicographic minimum over
# permutations within equal cells, so equality requires an isomorphism.
@lru_cache(None)
def signature(V, E, H, root):
    E = E & mask_edges(V)
    parts = defaultdict(list)
    for x in V:
        parts[x == root, x in H, len(N(E, x))].append(x)
    keys = sorted(parts)
    degrees = tuple(k for k in keys for _ in parts[k])
    orders = product(*(permutations(parts[k]) for k in keys))
    code = canon(E, (dict(zip(''.join(''.join(t) for t in b), V7)) for b in orders))
    return degrees, code


def split_shape(E, V, r):
    """Four neighbors at r. Three independent positions, joined
    completely to the four. The four induce one of the three shapes
    checked by triple(): triangle plus isolate, triangle with a leaf, C4.
    """
    A = N(E, r)
    B = set(V) - A
    if len(A) != 4 or len(B) != 3 or E & mask_edges(B):
        return False
    if not all(N(E, u) == A for u in B):
        return False
    return sorted(len(A & N(E, x)) for x in A) in (
        [0,2,2,2], [1,2,2,3], [2,2,2,2])


def possible_roots(seven, w):
    counts = Counter()
    all_pairs = set()
    for d, E in pairs(seven):
        counts[d] += 1
        all_pairs.add(E)
    exceptions = all_pairs - w['77']
    assert w['77'] <= all_pairs and len(exceptions) == 24
    print("Seven-seven profiles by multiplicity", sorted(counts.items()))
    roots = set()
    for E in exceptions:
        A = N(E, 'v') & N(E, 'w')
        H = {u for u in A if len(N(E, u)) >= 8}
        assert len(A) == 4 and len(H) >= 3
        assert all(len(N(E,u)&H) >= 2 for u in H)
        if all(len(N(E,u)&A) >= 2 for u in A):
            assert all(len(N(E,u)&N(E,v)) >= 4 for v in 'vw' for u in A)
        for a, b in ('vw', 'wv'):
            V = frozenset(N(E, a))
            F = E & mask_edges(V)
            if split_shape(F, V, b):
                # At the other center the same shape is compulsory.
                W = N(E, b)
                assert split_shape(E & mask_edges(W), W, a)
            for j in range(7-len(H)):
                for X in combinations(V-H-{b}, j):
                    roots.add(signature(V, F, frozenset(H | set(X)), b))
    return roots


def seven_colors(seven, w):
    roots = possible_roots(seven, w)
    V = frozenset(V7)
    candidates = {E | {x+'v' for x in V7} for E in seven}
    assert w['one'] <= candidates and len(w['one']) == 33
    counts = Counter()
    for E in seven:
        if E | {x+'v' for x in V7} in w['one']:
            continue
        for j in range(8):
            for X in combinations(V7, j):
                H = frozenset(X)
                W = {r for r in V-H if len(N(E, r)) >= 4}
                if any(len(N(E, r)) != 4 or len(N(E, r) & H) < 3 or
                       signature(V, E, H, r) not in roots for r in W):
                    continue
                # Two roots with the same four neighbors force one of
                # the nine excluded three-center profiles.
                if any(split_shape(E,V,r) and
                       any(N(E, z) == N(E, r) for z in W - {r}) for r in W):
                    continue
                B = {x for x in H if len(N(E,x)) >= 4 and len(N(E,x)&H) >= 2}
                assert len(B) >= 4
                if len(B) == 4:
                    assert W and all(N(E,r)==B for r in W)
                    assert all(len(N(E,u)&B) >= 2 for u in B)
                counts[len(B)] += 1
                yield E, H, B
    print("Surviving seven-link colorings by recipient count", sorted(counts.items()))


def contact_signature(E, x, H):
    A = frozenset(N(E, x))
    return signature(A, E & mask_edges(A), A & H, None)


def tariffs(seven, w):
    """Upper payment per degree-seven neighbor before any additional
    information about degrees in the full pair profile.
    """
    table = defaultdict(list)
    for E, H, B in seven_colors(seven, w):
        for x in H:
            q = Fraction(1, len(B)) if x in B else 0
            table[contact_signature(E,x,H)].append((E,H,x,q,True))
    # A seven-vertex with a small neighbor has six high neighbors,
    # spanning K6. An eight-vertex can only occupy one of the last
    # three equivalent positions, as it cannot share the small neighbor.
    E = mask_edges("012345") | {"06","16","26"}
    H = frozenset("012345")
    table[contact_signature(E,'4',H)].append((E,H,'4',Fraction(1,6),False))
    return table


@lru_cache(None)
def bijections(A, X, F, B, Y, G):
    return tuple(u for u in permutations(B)
                 if {q for p,q in zip(A,u) if p in X} == Y
                 and transform(F, dict(zip(A,u))) == G)


@lru_cache(None)
def join(E, H, y, F, J, x, V=V8):
    """Join the eight- or nine-link E at root y and the seven-link F at root x.
    H marks all positions other than degree seven in E, J the high ones in F.
    """
    A = tuple(sorted(N(E,y)))
    D = tuple(sorted(N(F,x)))
    P = ''.join(sorted(set(V)-set(A)-{y}))
    Q = ''.join(sorted(set(V7)-set(D)-{x}))
    d = len(A)
    assert 4 <= d == len(D) <= 6
    B = 'abcdef'[:d]
    pe = dict(zip(y+''.join(A)+P, 'w'+B+'rstu'[:len(P)]))
    e = transform(E,pe) | {'vw'} | {edge('v',pe[i]) for i in V}
    output = set()
    maps = bijections(A,H & frozenset(A),E & mask_edges(A),
                      D,J & frozenset(D),F & mask_edges(D))
    assert maps
    for u in maps:
        pf = dict(zip(x+''.join(u)+Q, 'v'+B+'pq'[:len(Q)]))
        g = e | transform(F,pf) | {edge('w',pf[i]) for i in V7}
        if any(len(N(g,pe[i])) > 7 for i in set(V)-H):
            continue
        if any(len(N(g,pe[i]) & N(g,pe[j])) >= 5
               for i in set(V)-H for j in N(E,i)-H):
            continue
        output.add(g)
    return output


def check_eight(eight, table, w):
    fees = {s:max(row[3] for row in rows) for s,rows in table.items()}
    counts = Counter()
    used = set()
    for E in eight:
        A = {x:N(E,x) for x in V8}
        # Fewer than two marks prevent all payments. At least seven
        # leave at most one payment, each at most one quarter.
        for j in range(2,7):
            for X in combinations(V8,j):
                H = frozenset(X)
                U = set(V8)-H
                if any(len(A[y]) >= 7 for y in U):
                    continue
                if sum(len(A[y]) >= 4 and len(A[y]&H) >= 2 for y in U) <= 1:
                    continue
                if any(len(A[y]&A[z]) > 3 for y in U for z in A[y]&U):
                    continue
                S = {y:contact_signature(E,y,H) for y in U}
                if any(s not in table for s in S.values()):
                    continue
                if sum(fees[s] for s in S.values()) <= Fraction(1,4):
                    continue
                counts['pairs needed'] += 1
                total = 0
                safe_total = 0
                local_total = 0
                single_nine = True
                no_small = min(len(X) for X in A.values()) >= 4
                for y,s in S.items():
                    if len(A[y]) < 4:
                        continue
                    best = None
                    safe_best = None
                    local_best = None
                    some_pair = False
                    for F,J,x,fee,ordinary in table[s]:
                        for g in join(E,H,y,F,J,x):
                            if g in w['78']:
                                used.add(g)
                                continue
                            value = fee
                            if fee:
                                C = N(g, 'v') & N(g, 'w')
                                high = {u for u in C if len(N(g, u)) >= 8}
                                # Every counted common neighbor has degree
                                # at least nine and is an eligible recipient.
                                # In the seven-link it sees the eight-position
                                # and at least three other neighbors,
                                # including at least one more high neighbor.
                                m = sum(len(N(g,u)) >= 9 and
                                        len(N(g,u) & N(g,'w')) >= 4 and
                                        bool(N(g,u) & high) for u in high)
                                if m >= 4:
                                    value = 0
                                else:
                                    value = Fraction(4-m, 4*(fee.denominator-m))
                            # In the absence of a vertex with at least ten
                            # nonsmall neighbors the following pair is impossible.
                            protected = (no_small and ordinary and
                                any(len(N(g,i)) >= 10 for i in N(g,'v')))
                            if not protected and (safe_best is None or safe_best < value):
                                safe_best = value
                            # Assume x has no neighbor of degree at least nine.
                            if sum(max(len(N(g,i))-8, 0) for i in N(g,'v')) <= 1:
                                some_pair = True
                            if all(len(N(g,i)) <= 8 for i in N(g,'v')):
                                if local_best is None or local_best < value:
                                    local_best = value
                            if best is None or best < value:
                                best = value
                    if best is None:
                        counts['infeasible'] += 1
                        break
                    total += best
                    single_nine = single_nine and some_pair
                    if local_best is None:
                        local_total = None
                    elif local_total is not None:
                        local_total += local_best
                    if safe_best is None:
                        safe_total = None
                    elif safe_total is not None:
                        safe_total += safe_best
                else:
                    assert total <= Fraction(1,3), (E, H, total)
                    counts['charge bounded'] += 1
                    if total > Fraction(1,5):
                        if single_nine:
                            counts['single nine'] += 1
                            assert mask_edges(V8)-E == mask_edges(U) and len(U)==2
                        # Marked neighbors of the distinguished large position
                        # are restricted to the three other degree-eight vertices.
                        for x in H:
                            if len(A[x] & H) <= 3:
                                C = A[x] & U
                                assert len(C) <= 3
                                counts['five payer positions'] += 1
                                if len(C) == 3:
                                    b = sum(1+len(A[y] & A[x] & H) for y in C)
                                    assert b >= 9
                                    counts['five payer sum '+str(b)] += 1

                    if local_total is None or local_total <= Fraction(1,5):
                        counts['no large neighbor'] += 1
                    else:
                        assert mask_edges(V8)-E == mask_edges(U) and len(U)==2
                        counts['near clique'] += 1
                    if total > Fraction(1,4): counts["over quarter"] += 1
                    if safe_total is None or safe_total <= Fraction(1,4):
                        counts['safe'] += 1
                    else:
                        missing = mask_edges(V8)-E
                        assert (len(U) == 2 and mask_edges(U) <= missing
                                and len(missing) in (1,2)
                                and all(set(e) & U for e in missing)), (E,H,safe_total)
                        counts['dense'] += 1
    print("Eight-link coloring checks", sorted(counts.items()))
    assert used <= w['78']



def check_nine(unlabelled7, table, w):
    """The only case requiring tests here is seven paying neighbors,
    in which two other positions see all seven and each paying position
    has degree four, five or six in the link.
    """
    H = frozenset('ab')
    count = 0
    for F in unlabelled7:
        if any(not 2 <= len(N(F, y)) <= 4 for y in V7):
            continue
        if any(len(N(F, y) & N(F, z)) > 1 for y, z in F):
            continue
        for pair in (set(), {'ab'}):
            E = F | pair | {x + y for x in V7 for y in H}
            S = {y:contact_signature(E,y,H) for y in V7}
            if any(not any(t[3] for t in table[s]) for s in S.values()):
                continue
            alternatives = []
            for y,s in S.items():
                choices = set()
                for J,high,x,fee,_ in table[s]:
                    if fee:
                        choices.update(join(E,H,y,J,high,x,'0123456ab'))
                alternatives.append(choices)
            if all(alternatives):
                count += 1
                assert any(D <= w['79'] for D in alternatives)
    print("Nine-link colorings requiring joint certificates", count)


def six_payer_candidates(graph6, graph7):
    """Nine-link, six distinguished paying positions, and either
    three high positions or two high and one other degree-seven position.
    All payers see at least two high positions inside the link.
    """
    H = frozenset('abc')
    for K in [set(), {'ab'}, {'ab', 'ac'}, mask_edges(H)]:
        sym = [dict(zip('abc', p)) for p in permutations('abc')
               if transform(K,dict(zip('abc',p))) == K]
        words = [q for q in product('abc-', repeat=6)
                 if all(tuple(p.get(x,x) for x in q) >= q for p in sym)]
        for F in graph6:
            A = [N(F,str(i)) for i in range(6)]
            if any(not 1 <= len(B) <= 4 for B in A):
                continue
            shared = [(int(a), int(b), len(A[int(a)] & A[int(b)])) for a,b in F]
            if any(n > 2 for a,b,n in shared):
                continue
            for q in words:
                if any(not 4 <= len(A[i])+2+(q[i]=='-') <= 6 for i in range(6)):
                    continue
                for a,b,n in shared:
                    m = 3-len({q[a],q[b]} - {'-'})
                    if m+n > 3 or (m+n == 3 and m < 2):
                        break
                else:
                    P = '012345'
                    E = F | K | {x+h for x in P for h in H if q[int(x)] != h}
                    if min(len(N(E,i)) for i in H) >= 2:
                        yield E,H,P

    H = frozenset('ab')
    for F in graph7:
        A = {x:N(F,x) for x in V7}
        for u in V7:
            P = V7.replace(u,'')
            if any(not 2 <= len(A[x]) <= 4 for x in P):
                continue
            for J in ('','a','ab'):
                for K in (set(), {'ab'}):
                    E = F | K | {x+h for x in P for h in H} | {u+h for h in J}
                    if not 2 <= len(N(E,u)) <= 6:
                        continue
                    if any(len(N(E,x)&N(E,y)) > 3 for x,y in F):
                        continue
                    yield E,H,P


def check_six_payers(graph6, graph7, table, witnesses):
    counts = Counter()
    allowed = {s for s,L in table.items() if any(q[3] for q in L)}
    for E,H,P in six_payer_candidates(graph6, graph7):
        counts[len(H),'generated'] += 1
        A = {y:contact_signature(E,y,H) for y in P}
        if not all(s in allowed for s in A.values()):
            continue
        counts[len(H),'compatible'] += 1
        options = []
        for y,s in A.items():
            valid = set()
            for F,J,x,fee,ordinary in table[s]:
                if fee:
                    assert ordinary
                    V = '012345abc' if len(H)==3 else '0123456ab'
                    for g in join(E,H,y,F,J,x,V):
                        if all(len(N(g,t)) <= 9 for t in N(g,'v')):
                            valid.add(g)
            options.append(valid)
        if all(options):
            counts[len(H),'need certificate'] += 1
            assert any(R <= witnesses['end'] for R in options)
    print("Nine-link checks with six payers", sorted(counts.items()))



def check_closed(seven, eight, witnesses):
    """Equality in the density bound. All degrees seven or eight.
    A degree-seven vertex has exactly five eligible positions.
    Every degree-eight vertex has exactly one payer.
    """
    roots = defaultdict(list)
    for F,J,B in seven_colors(seven,witnesses):
        if len(B) != 5 or any(len(N(F,i)) >= 4 for i in set(V7)-J):
            continue
        assert all(len(N(F,i)) < 4 for i in J-B)
        for x in J:
            roots[contact_signature(F,x,J)].append((F,J,B,x))
    cases = set()
    for E in eight:
        A = {x:N(E,x) for x in V8}
        for y in V8:
            if not 4 <= len(A[y]) <= 6:
                continue
            choices = [x for x in V8 if len(A[x]) <= 3]
            for n in range(len(choices)+1):
                for extra in combinations(choices,n):
                    H = frozenset(set(V8)-set(extra)-{y})
                    if any(contact_signature(E,x,H) not in roots for x in extra):
                        continue
                    for F,J,B,x in roots.get(contact_signature(E,y,H), ()):
                        if x not in B:
                            continue
                        for g in join(E,H,y,F,J,x):
                            if g in witnesses['78']:
                                continue
                            if any(len(N(g,t)) > 8 for t in N(g,'v')):
                                continue
                            cases.add(g)
    print('Degree seven, eligible cases at equality', len(roots), sum(map(len,roots.values())))
    print('Additional profiles at equality by multiplicity',
          sorted(Counter(len(N(g,'v') & N(g,'w')) for g in cases).items()))
    assert cases == witnesses['close']



if __name__ == '__main__':
    witnesses = certificates()
    small_centers(witnesses)
    seven, eight, all6, all7 = links()
    table = tariffs(seven,witnesses)
    check_eight(eight,table,witnesses)
    check_nine(all7,table,witnesses)
    check_six_payers(all6,all7,table,witnesses)
    check_closed(seven, eight, witnesses)
    print("All checks passed.")

