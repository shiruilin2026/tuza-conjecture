"""Independent finite spot checks for audit_7d.md and audit_cycle.md.

Run with Python 3.10+. The research notes contain the proofs. This file
does not assert that any bounded search suffices for the graph theorem.
"""
from itertools import combinations
from functools import lru_cache

def edge(u,v):
    return tuple(sorted((u,v)))

def complete(V):
    return frozenset(edge(u,v) for u,v in combinations(V,2))

def spokes(book):
    a,b,x,y = book
    return {edge(u,v): v for u in [a,b] for v in [x,y]}

def support(book):
    return frozenset(spokes(book)) | {edge(*book[:2])}

def conflicts():
    u,v,x,y,r,s = range(6)
    P=(u,v,x,y)
    U=complete((u,x,r))
    V=complete((v,x,s))
    # A further book containing a spoke at each triangle has at most
    # two other vertices. Up to relabelling the universe below suffices.
    vertices = range(8)
    checked = [0,0]
    for base in combinations(vertices,2):
        for tips in combinations(set(vertices)-set(base),2):
            B=base+tips
            if support(P) & support(B):
                continue
            a=support(B)&U
            b=support(B)&V
            if len(a)!=1 or len(b)!=1:
                continue
            a,b=next(iter(a)),next(iter(b))
            page=spokes(B)
            if a not in page or b not in page or page[a]==page[b]:
                continue
            if a==edge(u,r):
                assert base==edge(r,s) and edge(*tips)==edge(u,v)
                assert b==edge(v,s)
                checked[0]+=1
            else:
                assert a==edge(x,r) and b==edge(x,s)
                assert x in base and edge(*tips)==edge(r,s)
                checked[1]+=1
    assert all(checked)
    print("Common-book alternatives I,II", checked)

def tau_nu(triangles):
    # Bitmask of other triangles intersecting triangle i.
    by_edge={}
    for i,t in enumerate(triangles):
        for e in t:
            by_edge[e]=by_edge.get(e,0)|(1<<i)
    @lru_cache(None)
    def exact(I):
        if not I:
            return (0,0)
        i=(I&-I).bit_length()-1
        a,b,c=(by_edge[e] for e in triangles[i])
        tau=1+min(exact(I&~e)[0] for e in (a,b,c))
        nu=max(exact(I&~(1<<i))[1],1+exact(I&~(a|b|c))[1])
        return tau,nu
    return exact((1<<len(triangles))-1)

def test_cycle(k,shared_center):
    r=list(range(k))
    c=2*k
    V=range(2*k+int(shared_center))
    books=[(r[i],k+i,c,r[(i+1)%k]) if shared_center else
           (r[i-1],k+i,r[i],r[(i+1)%k]) for i in r]
    K=[complete(B) for B in books]
    E=frozenset().union(*K)
    O=frozenset().union(*(support(B) for B in books))
    assert O==E and len(E)==5*k
    for i,B in enumerate(books):
        assert edge(*B[2:]) in spokes(books[(i+1)%k])
    H=[complete(T) for T in combinations(V,3) if complete(T)<=E]
    assert len(H)==4*k and all(any(F<=L for L in K) for F in H)
    core={edge(*B[:2]) for B in books}
    D=tau_nu([T for T in H if not T&core])[0]
    tau,nu=tau_nu(H)
    assert D==nu==k and tau==k+(k+1)//2
    print("cone" if shared_center else "square",k,len(V),len(E),len(H),D,tau,nu)

if __name__=="__main__":
    conflicts()
    print("kind k vertices edges triangles D tau nu")
    for kind,nmin in [(True,4),(False,7)]:
        for n in range(nmin,13):
            test_cycle(n,kind)
