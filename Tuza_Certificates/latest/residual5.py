"""Ten-vertex witness requiring 5d edges for the three-spoke family.
The pair 'ij' encodes edge ij. Only a maximum score with minimum p
is used. All optima are computed afresh by branching at an edge.
"""
from itertools import combinations
from functools import lru_cache
from collections import Counter
if not __debug__:raise SystemExit("Enable assertions")
V=range(10)
def e(i,j):
    i,j=sorted((int(i),int(j)))
    assert i<j
    return 1<<(j*(j-1)//2+i)
def edges(S):
    return sum(e(i,j) for i,j in combinations(S,2))
def group(base,tips):
    return e(*base)|sum(e(a,b) for a in base for b in tips)
G=31866495809188
spec=[("18","24"),("23","59"),("47","36"),("05","78"),("69","01")]
S=edges("789")
books=[group(a,b) for a,b in spec]
spokes=[group(a,b)^e(*a) for a,b in spec]
def together(items):
    total=0
    for h in items:
        assert not total&h
        total|=h
    return total
O=together(books+[S])
assert O&~G==0
assert all(not (G&e(*b)) or O&e(*b) for a,b in spec)
T=[edges(t) for t in combinations(V,3) if not edges(t)&~G]
B=[group(b,t) for b in combinations(V,2) for t in combinations(set(V)-set(b),2) if not group(b,t)&~G]
H=[h for h in T if sum(bool(h&sp) for sp in spokes)==3]
assert set(H)=={edges(t) for t in ("146","357","067","258","129")}
assert together(H).bit_count()==15
def options(g,U):return [t for t in U if not t&~g]
@lru_cache(None)
def tau(g):
    L=options(g,T)
    if not L:return 0
    t=L[0]
    return 1+min(tau(g^a) for a in (1<<i for i in range(45)) if a&t)
@lru_cache(None)
def solve(g):
    L=options(g,T)
    if not L:return (0,0),0
    c=Counter(1<<i for t in L for i in range(45) if t&(1<<i))
    a=max(c,key=c.get)
    best,pack=solve(g^a)
    for t in L+options(g,B):
        if not t&a:continue
        (score,neg_p),nu=solve(g^t)
        best=max(best,(score+(3 if t.bit_count()==3 else 4),neg_p-1))
        if t.bit_count()==3:pack=max(pack,nu+1)
    return best,pack
assert solve(G)==((23,-6),7)
assert tau(G)==9
print('order 10, graph',G,'score 23, p=6, nu=7, tau=9, residual cost=5, d=1')

