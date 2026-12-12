"""2026-12-12. Independent recheck of reduce_cones.py and both repairs."""
from itertools import combinations
from collections import Counter


def edges(vertices):
    return set(combinations(sorted(vertices), 2))


def triangle_set(vertices, graph):
    return {tri for tri in combinations(sorted(vertices), 3) if edges(tri) <= graph}


def link(n):
    return {(x, y) for x, y in combinations(range(n), 2)
            if y - x in (1, 5, 8, 12)}


def alpha4(vertices, graph, witness):
    assert len(witness) == 4 and not edges(witness) & graph
    assert all(edges(w) & graph for w in combinations(vertices, 5))


def tri(center, labels, rim_edges):
    return {tuple(sorted([center, labels[x], labels[y]])) for x, y in rim_edges}


def matching(triangles, G):
    assert set(triangles) <= T
    used = set().union(*(edges(t) for t in triangles))
    assert len(used) == 3 * len(triangles)
    return G - used


def count_private(triangles):
    return sum(len(edges(t) & C) == 1 for t in triangles)


# Vertices 0,...,12 on the first rim; 13 and 26 are cone centers.
A, B = list(range(13)), list(range(14, 26))
B[5:7] = [8, 3]
P, Q = {0, 2, 4, 6}, {0, 2, 6, 9}
assert not triangle_set(range(13), link(13))
alpha4(range(13), link(13), P)
alpha4(range(12), link(12), Q)
alpha4(range(12), link(12) - {(5, 6)}, Q)
F, L = tri(13, A, link(13)), tri(26, B, link(12))
E1 = set().union(*(edges(t) for t in F))
E2 = set().union(*(edges(t) for t in L))
assert E1 & E2 == {(3, 8)}
G = E1 | E2
V = set(A+B+[13, 26])
T = triangle_set(V, G)
assert T == F | L
C = {(A[x], 13) for x in range(13) if x not in P}
C |= {(B[x], 26) for x in range(12) if x not in Q}
blue_spokes = {(A[x], 13) for x in P} | {(B[x],26) for x in Q}
assert all(1 <= len(edges(t) & C) <= 2 for t in T)
assert all(edges(t) & blue_spokes for t in T if len(edges(t) & C) == 1)
assert len(C) == (13-4) + (12-4) == 17
assert len(blue_spokes) == 8
print('vertices, edges, triangles, cover, private ceiling:', len(V), len(G),
      len(T), len(C), len(blue_spokes))
X1 = tri(13, A, [(0,5), (2,7), (4,9), (6,11)])
X2 = tri(26, B, [(0,8), (2,3), (6,5), (9,10)])
X = X1 | X2
assert count_private(X) == len(X) == 8
assert not triangle_set(V, matching(X,G))
Y = X - tri(26,B,[(6,5)]) | tri(26,B,[(6,1)])
assert count_private(Y) == len(Y) == 8
free = triangle_set(V, matching(Y,G))
assert free == tri(13,A,[(3,8)]) | tri(26,B,[(5,4)])
matching(Y|free,G)
assert len(Y|free) == 10
coin = [(i,i+1) for i in range(0,12,2)]
Z = tri(13,A,coin) | tri(26,B,coin)
matching(Z,G)
assert len(Z) == 13//2 + 12//2 == 12 and count_private(Z) == 8
print('old residual 0, one change gives', sorted(free), 'total', len(Y|free))
print('consecutive pairs on both rims give',count_private(Z),'private,',len(Z),'total')
# Enumerate all maximum private packings. Compute the conditional distribution.
def saturate(independent, labels, hub, n):
    private = sorted(independent)
    used = set()
    def dfs(j, result):
        if j == len(private):
            yield set(result)
            return
        x = private[j]
        for y in range(n):
            if y in independent or y in used or tuple(sorted((x,y))) not in link(n):
                continue
            used.add(y)
            yield from dfs(j+1, result | tri(hub,labels,[(x,y)]))
            used.remove(y)
    yield from dfs(0,set())


def extensions(options):
    # Return maximum size among pairwise edge-disjoint subfamilies.
    if not options:
        return 0
    t = min(options)
    others = options - {t}
    return max(extensions(others), 1 + extensions({s for s in others
                                                   if not edges(s) & edges(t)}))


hist = Counter()
left = list(saturate(P,A,13,13))
right = list(saturate(Q,B,26,12))
for x in left:
    for y in right:
        if (3,8,13) in x and (3,8,26) in y:
            continue
        remainder = matching(x|y,G)
        available = {t for t in T if edges(t) <= remainder}
        hist[8+extensions(available)] += 1
print('all optima, indexed by total after best extension:',dict(sorted(hist.items())))
assert hist == {8:1, 9:105, 10:1687, 11:6647, 12:3035}
