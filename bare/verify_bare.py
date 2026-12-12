"""Small exact certificates for the bare triangle section. Run python3 -B verify_bare.py."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Enable assertions")


def edge(a, b):
    return "".join(sorted((a, b)))


def edges(t):
    return frozenset(edge(*pair) for pair in combinations(t, 2))


def triangles(E):
    vertices = sorted(set("".join(E)))
    return {''.join(t): edges(t) for t in combinations(vertices, 3) if edges(t) <= E}


def graph_from(packing, extra):
    blue = set().union(*(edges(t) for t in packing))
    red = {edge(*r) for r in extra}
    assert len(blue) == 3 * len(packing)
    assert not (blue & red)
    return blue, red


def reduced_score(E, reward):
    """Optimize (3p+a + #unused reward edges, -p) by a finite recurrence."""
    T = triangles(E)
    groups = {s: 3 for s in T.values()}
    for a, b in combinations(T.values(), 2):
        if a & b:
            groups[a | b] = 4
    assert len(T) == 27 and len(groups) == 127
    index = {e: 1 << i for i, e in enumerate(sorted(E))}
    options = [(sum(index[e] for e in s), v - len(s & reward))
               for s, v in groups.items()]

    @lru_cache(None)
    def best(mask):
        active = [(s, v) for s, v in options if s & mask == s]
        if not active:
            return (0, 0)
        support = 0
        counts = Counter()
        for s, _ in active:
            support |= s
            while s:
                b = s & -s
                counts[b] += 1
                s ^= b
        if support != mask:
            return best(support)
        b = max(counts, key=counts.get)
        ans = best(mask ^ b)
        for s, value in active:
            if s & b:
                x, y = best(mask ^ s)
                ans = max(ans, (x + value, y - 1))
        return ans

    x, y = best(sum(index.values()))
    return x + len(reward), y


def double_obstruction():
    core = ["acy", "abx", "bcz", "adt", "cdw", "bye", "dyf", "cxg", "cth"]
    red0 = ["xy", "ty", "zt", "wx"]
    lengths = {"ay": 1, "ax": 2, "bz": 3, "at": 2, "dw": 3}
    backbone, unused = graph_from(core, red0)
    extra_value = reduced_score(backbone | unused, set(lengths))
    assert extra_value == (27, -9)
    P, R = core[:], red0[:]
    chars = iter("ABCDEFGHIJKLMNOPQRSTUVWXYZ")
    for ab, l in lengths.items():
        a, b = ab
        for _ in range(l):
            u, v = next(chars), next(chars)
            P.append(a+u+v)
            R.append(b+u)
    blue, red = graph_from(P, R)
    G = blue | red
    T = triangles(G)
    assert (len(set("".join(G))), len(G), len(T)) == (35, 75, 49)
    assert all(len(t & blue) >= 2 for t in T.values())
    assert extra_value[0] + 3*(len(P)-len(core)) == 3*len(P) == 60
    contacts = [t for t in T.values() if len(t & blue) == 2]
    at = {e: [t for t in contacts if e in t] for e in blue}
    rows = [('ac', 'cy', 'ay'), ('ab','bx','ax'), ('bc','cz','bz'),
            ('ad','dt','at'), ('cd','cw','dw')]
    for i, row in enumerate(rows):
        assert [len(at[e]) for e in row] == [0, (2 if i == 0 else 1), 3]
    assert all(max(len(at[e]) for e in edges(tr)) < 3 for tr in P[5:])
    assert {next(iter(t & red)) for t in at['cy']} == {'xy', 'ty'}
    aux = []
    for _, short, _ in rows[1:]:
        t, = at[short]
        aux.append((next(iter(t & red)), next(iter((t & blue)-{short}))))
    assert len(set(x for x, _ in aux)) == len(set(y for _, y in aux)) == 4
    # Four matching rounds. Rounds 0 and 1 need the exclusion at acy.
    for j in range(4):
        omit = [{*('ab','bc')},{*('ad','cd')},set(),set()][j]
        bad = [t for t, e in T.items() if (e & blue) <= omit | {'ac'}]
        assert bad == [['abc'], ['acd'], [], []][j]
        if j >= 2:
            omit.add('ac')
        assert all((t & blue) - omit for t in T.values())
    print("Double obstruction:",len(P),"groups, score 60, min p=20, matching edges", aux)
    print("Without the exclusion, the two bad rounds miss abc and acd respectively.")


def cycle_example():
    E = (set(edges("xabcd")) - {'ad'}) | {'bw','cw'}
    T = triangles(E)
    def optimal(size):
        return [p for p in combinations(T, size)
                if len(set().union(*(T[t] for t in p))) == 3*size]
    P = optimal(3)
    assert len(P) == 2 and len(E) == 11
    for p in P:
        blue = set().union(*(T[t] for t in p))
        assert all(len(t & blue) >= 2 for t in T.values())
    assert all(t & {'bx','cx','bc'} for t in T.values())
    print("Six-vertex obstruction: n=t=3, packings", P)


def cone():
    n = 33
    D = {a*i % n for a in [1, 6, 10, 15] for i in (-1, 1)}
    assert not D & {(i+j) % n for i, j in product(D, repeat=2)}
    # Count independent sets through zero. Translation covers all nonempty sets.
    counts = Counter()
    def count(S, candidates):
        counts[len(S)] += 1
        for i, v in enumerate(candidates):
            count(S + (v,), [w for w in candidates[i+1:] if (w-v) % n not in D])
    count((0,), [v for v in range(1,n) if v not in D])
    assert max(counts) == 8
    I = {0, 2, 4, 7, 9, 11, 16, 28}
    assert not {(u-v) % n for u, v in product(I,repeat=2)} & D
    assert not I & {(v+1) % n for v in I}
    print("Independent sets at zero, counts by size", sorted(counts.items()))
    print("Cone: n=33, t=50, C=99, p=33, d=0.")


def mean_contacts():
    from fractions import Fraction as Q
    from math import comb
    f = [Q(1)]
    for i in range(1, 16):
        f.append((1 + i*(i-1)*f[-1]) / (i*i+1))
    def mean(a, k):
        return sum(comb(k,j)*a[j] for j in range(k+1))/2**k
    F = [Q(1,2)-mean(f[1:], i) for i in range(5)]
    assert F == [0, Q(1,20), Q(9,100), Q(417,3400), Q(331,2210)]
    lower = []
    mi = []
    for d in range(15):
        m = min(i*F[max(0, 4-d+i)] + (d-i)*F[max(0,4-i)]
                for i in range(d+1))
        mi.append(m)
        w = min(Q(1, 32), Q(1, 2**(d+1))) if 3 <= d <= 6 else Q(0)
        y = mean(f,d)/2 + w*m - Q(d*max(0,5-d), 640)
        target = Q(617-42*d, 2000)
        assert y >= target
        lower.append(int(100000*y))
    assert mi[3:7] == [Q(57,170), Q(9,25), Q(37,100), Q(3,10)]
    assert lower[:7] == [50000,36875,29062,25360,22558,20363,18310]
    assert lower[7] >= 16700 and lower[8] >= 15600 and lower[9] >= 14700
    assert lower[14] >= 11600 and 617 < 42*15
    print("Mean contact degree proof, lower bounds scaled by 100000 and floored", lower)


if __name__ == "__main__":
    double_obstruction()
    cycle_example()
    cone()
    mean_contacts()
