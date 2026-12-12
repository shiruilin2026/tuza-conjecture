"""Verify the two overlapping cone obstruction. Python 3, no libraries needed."""
from itertools import combinations


def edge(a, b):
    assert a != b
    return frozenset((a, b))


def pairs(t):
    return {edge(a, b) for a, b in combinations(t, 2)}


def complete_triangles(V, E):
    return {frozenset(t) for t in combinations(V, 3) if pairs(t) <= E}


def check_packing(S, T):
    assert S <= T
    Z = set().union(*(pairs(t) for t in S))
    assert len(Z) == 3 * len(S)
    return Z


def cone(n, labels, center, independent, mates):
    rim = set(labels)
    assert len(rim) == n
    F = {edge(labels[a], labels[b]) for a, b in combinations(range(n), 2)
         if (b - a) % 13 in (1, 5, 8, 12)}
    assert not complete_triangles(rim, F)
    I = {labels[a] for a in independent}
    assert len(I) == 4 and not (pairs(I) & F)
    assert not any(not (pairs(W) & F) for W in combinations(rim, 5))
    C = {edge(center, a) for a in rim - I}
    E = F | {edge(center, a) for a in rim}
    A = {frozenset((center, labels[a], labels[b]))
         for a, b in zip(independent, mates)}
    M = {frozenset((center, labels[i], labels[i + 1]))
         for i in range(0, 12, 2)}
    return rim, F, E, C, A, M


# The second rim's vertices 6,5 coincide with the first rim's 3,8.
R, F, E, C, A, M = cone(13, list(range(13)), 13,
                        (0, 2, 4, 6), (5, 7, 9, 11))
labels = list(range(14, 26))
labels[6], labels[5] = 3, 8
S, F2, E2, C2, A2, M2 = cone(12, labels, 26,
                             (0, 2, 6, 9), (8, 3, 5, 10))
common = edge(3, 8)
assert E & E2 == {common}
assert not any(not (pairs(W) & (F2 - {common})) for W in combinations(S, 5))
assert len(C | C2) == 17
V = R | S | {13, 26}
G = E | E2
T = complete_triangles(V, G)
assert len(V) == 25 and len(T) == len(F) + len(F2)
assert all(len(pairs(t) & (C | C2)) in (1, 2) for t in T)
assert all(len(pairs(t) & (C | C2)) == 1 for t in A | A2)
packed = check_packing(A | A2, T)
assert len(A | A2) == 8
assert not complete_triangles(V, G - packed)
U = (C | C2) - packed
assert len(U) == 9
private = {t for t in T if len(pairs(t) & (C | C2)) == 1}
neighbors = {s for s in A | A2 for t in private
             if pairs(t) & U and pairs(t) & pairs(s)}
assert len(neighbors) <= 8
check_packing(M | M2, T)
assert len(M | M2) == 12
print('n', len(V), 'edges', len(G), 'triangles', len(T), 'red', len(C | C2))
print('independence numbers 4, 4, and 4 after shared-edge deletion in second rim')
print('private optimum', len(A | A2), 'remaining triangles 0',
      'unused reds', len(U), 'private neighbors', len(neighbors))
print('ordinary packing', len(M | M2))
