"""Exact checks for the degree-eight, degree-nine and degree-ten extensions.
Use Python >=3.10 without -O. The folder Tuza_Sparse_Certificates from
the base paper should be next to the folder containing this script.
"""
import sys, gzip
from pathlib import Path
home = Path(__file__).resolve().parent
base = home.parent / 'Tuza_Sparse_Certificates'
if not base.exists():
    base = home.parent.parent / 'Tuza_Sparse_Certificates'
sys.path.insert(0, str(base))
from verify import *
if not __debug__:
    raise RuntimeError('Assertions are required.')

def proofs(name):
    with gzip.open(home / (name + '.gz'), 'rt', encoding='ascii') as stream:
        for line in stream:
            yield line.split()

def loadcerts(name):
    W = set()
    for g, p, c, z in proofs(name):
        E = decode(g)
        assert g == ''.join(sorted(E))
        cert(E, 'vw', p, c, z)
        W.add(g)
    return W

def closer(seven, eight, witnesses):
    """Enumerate marks and the single eligible position. Complete the
 remaining profiles only when a direct two-center certificate is absent.
 """
    S = list(seven_colors(seven, witnesses))
    assert all((len(N(F, i)) < 4 for F, J, B in S for i in J - B))
    roots = defaultdict(list)
    for F, J, B in S:
        for x in J:
            roots[contact_signature(F, x, J)].append((F, J, B, x))
    F = mask_edges('012345') | {'06', '16', '26'}
    J = frozenset('012345')
    roots[contact_signature(F, '4', J)].append((F, J, J, '4'))
    byb = defaultdict(set)
    for E in eight:
        A = {x: N(E, x) for x in V8}
        for y in V8:
            if not 4 <= len(A[y]) <= 6:
                continue
            choices = [x for x in V8 if len(A[x]) <= 3]
            for n in range(len(choices) + 1):
                for extra in combinations(choices, n):
                    H = frozenset(set(V8) - set(extra) - {y})
                    if any((contact_signature(E, x, H) not in roots for x in extra)):
                        continue
                    for F, J, B, x in roots.get(contact_signature(E, y, H), ()):
                        if x not in B:
                            continue
                        for g in join(E, H, y, F, J, x):
                            if g in witnesses['78'] or g in witnesses['close']:
                                continue
                            if any((len(N(g, t)) > 8 for t in N(g, 'v'))):
                                continue
                            byb[len(B)].add(g)
    print('Additional profiles by recipient count', sorted(((b, len(t)) for b, t in byb.items())))
    assert {b: len(t) for b, t in byb.items()} == {5: 21, 6: 3850, 7: 1457}
    X = {''.join(sorted(g)) for t in byb.values() for g in t}
    W = loadcerts('eight')
    print('Unique, direct, for completion', len(X), len(W), len(X - W))
    assert W <= X and len(X - W) == 38
    covered = set()
    for s, g, p, c, z in proofs('full'):
        E = decode(g)
        assert g == ''.join(sorted(E))
        cert(E, s, p, c, z, complete=True)
        covered.add((s, g))
    pending = set()
    for g in X - W:
        E = decode(g)
        S = frozenset({'v', 'w'} | {i for i in N(E, 'v') & N(E, 'w') if len(N(E, i)) == 8})
        Q = tuple(sorted(mask_edges(set(g) - {'v', 'w'}) - E - mask_edges(N(E, 'v')) - mask_edges(N(E, 'w'))))
        for val in range(1 << len(Q)):
            J = E | frozenset((x for j, x in enumerate(Q) if val >> j & 1))
            if any((len(N(J, t)) > 8 for t in N(E, 'v'))):
                continue
            pending.add((''.join(sorted(S)), ''.join(sorted(J))))
    assert pending == covered
    print('Certified completions', len(pending))

@lru_cache(None)
def local(E, U):
    return tuple(sorted(((i, j) for i, j in combinations(range(len(U)), 2) if edge(U[i], U[j]) in E)))

def patterns(S):
    """Index the allowed colored contact graphs at an eligible root by
 their two internal edge sets. Values record the required cross edges.
 """
    D = defaultdict(set)
    for F, H, B in S:
        for x in B:
            lo = N(F, x) - H
            hi = N(F, x) & H
            if len(hi) > 4:
                continue
            for U in permutations(lo):
                for V in permutations(hi):
                    k = (len(U), len(V), local(F, U), local(F, V))
                    D[k].add(tuple((tuple((j for j, v in enumerate(V) if edge(u, v) in F)) for u in U)))
    return D

@lru_cache(None)
def universal(n):
    G = {''}
    for j in range(1, n + 1):
        T = V8[:j]
        G = {normalize(T, decode(g) | {x + T[-1] for i, x in enumerate(T[:-1]) if b >> i & 1}) for g in G for b in range(1 << j - 1)}
    return [decode(g) for g in sorted(G)]

def generate(S):
    """Combine the demands of all five payers. Reconcile all forced edges
 and nonedges before branching on unspecified cross edges.
 """
    D = patterns(S)
    nc = Counter()
    for t in (4, 3):
        H = 'abcd'[:t]
        X = '012345'[:9 - t]
        E = set()
        for U in universal(t):
            K = transform(U, dict(zip('0123', H)))
            for J in universal(9 - t):
                for a in X if t == 3 else '-':
                    P = X.replace(a, '')
                    Q = []
                    poss = True
                    for x in P:
                        A = tuple(sorted(N(J, x)))
                        opts = set()
                        for m in range(2, t + 1):
                            if not 4 <= m + len(A) <= 6:
                                continue
                            for V in combinations(H, m):
                                k = (len(A), m, local(J, A), local(K, V))
                                for B in D[k]:
                                    ones = {x + y for y in V}
                                    zeros = {x + y for y in H if y not in V}
                                    for u, idx in zip(A, B):
                                        ones.update((u + V[j] for j in idx))
                                        zeros.update((u + V[j] for j in range(m) if j not in idx))
                                    opts.add((frozenset(ones), frozenset(zeros)))
                        if not opts:
                            poss = False
                            break
                        Q.append(opts)
                    if not poss:
                        continue
                    Q.sort(key=len)

                    def rec(i, ones, zeros):
                        if i == len(Q):
                            W = [] if t == 4 else [a + h for h in H if a + h not in ones | zeros]
                            for r in range(1 << len(W)):
                                Z = J | K | ones | frozenset((e for j, e in enumerate(W) if r >> j & 1))
                                nc[t, 'pattern'] += 1
                                if any((len(N(Z, h)) < 2 for h in H)):
                                    continue
                                if t == 3 and (not 2 <= len(N(Z, a)) <= 3):
                                    continue
                                if any((len(N(Z, b) & N(Z, c)) > 3 for b, c in J)):
                                    continue
                                yield Z
                            return
                        for one, zero in Q[i]:
                            if not (one & zeros or zero & ones):
                                yield from rec(i + 1, ones | one, zeros | zero)
                    for Z in rec(0, frozenset(), frozenset()):
                        nc[t, 'candidate'] += 1
                        E.add((Z, frozenset(H), P))
        print('counts', nc, 'distinct', len(E), flush=True)
        for row in sorted(E, key=lambda q: (''.join(sorted(q[0])), q[2])):
            yield row

def allopts(E, H, P, table):
    V = '012345abc' if len(H) == 3 else '01234abcd'
    O = []
    for y in P:
        S = contact_signature(E, y, H)
        W = set()
        for F, J, x, fee, ordinary in table[S]:
            if not fee:
                continue
            assert ordinary
            for g in join(E, H, y, F, J, x, V):
                if all((len(N(g, u)) <= 9 for u in N(g, 'v'))):
                    W.add(g)
        if not W:
            return None
        O.append(W)
    return O

def check_five(seven, w):
    """Reject if too many neighbors must have degree nine. Otherwise
 require every option at one common payer to have a certificate.
 """
    S = list(seven_colors(seven, w))
    table = tariffs(seven, w)
    certs = loadcerts('nine')
    cases = Counter()
    for E, H, P in generate(S):
        cases[len(H), 'input'] += 1
        if sum((len(N(E, h)) >= 8 for h in H)) > len(H) - 2:
            cases[len(H), 'saturated'] += 1
            continue
        options = allopts(E, H, P, table)
        if not options:
            continue
        cases[len(H), 'pairs'] += 1
        assert any((all((''.join(sorted(g)) in certs for g in L)) for L in options)), (E, H, P)
    print('Degree-nine test', sorted(cases.items()), len(certs), 'certificates')

def clique(V):
    return frozenset((''.join(sorted(e)) for e in combinations(V, 2)))

def candidates():
    """Degree ten with two overlapping four-sets. Enumerate the 16
 remaining binary entries modulo permutations of the marked four-sets.
 """
    A = 'abcd'
    for B, q in [('efgh', 'gh'), ('aefg', 'fg'), ('cefg', 'cg'), ('cefg', 'fg')]:
        p = 'cd'
        V = 'abcdefgh'
        E = clique(A + 'xv') - {'cd'} | clique(B + 'xw') - {q} | frozenset((''.join((i, 'x')) for i in V))
        Y = sorted(clique(V) - clique(A) - clique(B))
        print('group', B, q, len(Y), flush=True)
        aut = []
        for P in permutations(V):
            R = dict(zip(V, P))
            f = lambda seq: frozenset((R[i] for i in seq))
            if (f(A), f(B), f(p), f(q)) not in [(frozenset(A), frozenset(B), frozenset(p), frozenset(q)), (frozenset(B), frozenset(A), frozenset(q), frozenset(p))]:
                continue
            aut.append(tuple((1 << Y.index(''.join(sorted(f(e)))) for e in Y)))
        seen = set()
        print('set stabilizer size', len(aut))
        for i in range(1 << len(Y)):
            if i in seen:
                continue
            I = [j for j in range(len(Y)) if i >> j & 1]
            for a in aut:
                seen.add(sum((a[j] for j in I)))
            F = E | {Y[j] for j in I}
            if any((sum((a in e for e in F)) < 3 for a in V)):
                continue
            yield ('vwx', ''.join(sorted(F)))

def check_ten_profiles():
    counts = Counter()
    for (s, g), (p, c, z) in zip(candidates(), proofs('ten'), strict=True):
        E = decode(g)
        cert(E, s, p, c, z, complete=True)
        counts['strict' if z == '-' else 'diamond'] += 1
    assert sum(counts.values()) == 38242
    print('Degree-ten test', sorted(counts.items()))
if __name__ == '__main__':
    w = certificates()
    seven, eight, _, _ = links()
    closer(seven, eight, w)
    check_ten_profiles()
    check_five(seven, w)
    print('All new general checks passed.')
