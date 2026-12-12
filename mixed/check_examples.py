"""Private-first loss near equality and a fixed-packing obstruction to the star criterion."""
from itertools import combinations
from collections import Counter


def eg(t):
    return set(combinations(sorted(t),2))


def triples(vertices,G):
    return {t for t in combinations(vertices,3) if eg(t)<=G}


def packings(T,H=()):
    if not T:
        yield H
        return
    t=min(T)
    yield from packings(T-{t},H)
    yield from packings({u for u in T if not eg(u)&eg(t)},H+(t,))


def covers(T,G,k):
    for c in combinations(sorted(G),k):
        if all(eg(t).intersection(c) for t in T):
            yield set(c)


def private_loss():
    G=eg([1,2,6,8])|eg([3,4,5,7,8])|{(0,5),(0,6),(0,7),(6,7)}
    C={(0,7),(1,2),(3,4),(5,7),(5,8),(6,8),(7,8)}
    mask=lambda G:sum(1<<(y*(y-1)//2+x) for x,y in G)
    assert mask(G)==68436616708 and mask(C)==60198748676
    T=triples(range(9),G)
    assert len(T)==17
    # If a six-element cover existed, its intersections with the
    # two clique components would exhaust the budget, missing 067.
    assert not list(covers(T,G,6))
    optima=list(covers(T,G,7))
    assert C in optima
    ps=list(packings(T))
    assert max(len(R) for R in ps)==5
    def lex(c):
        return max((sum(len(eg(t)&c)==1 for t in P),len(P)) for P in ps)
    assert lex(C)==(4,4)
    print('nine-vertex example, all minimum covers by (a,q):',sorted(Counter(lex(c) for c in optima).items()))
    print('example minimum cover reaching unrestricted optimum:',min(sorted(c) for c in optima if lex(c)[1]==5))


def limit():
    V=set(range(10))
    d={tuple((v,v+5)) for v in range(5)}
    F=d|{tuple(sorted((k+i,k+(i+1)%5))) for k in (0,5) for i in range(5)}
    assert len(F)==15 and not triples(V,F)
    layers=[F]+[{e} for e in sorted(F)]
    G=F|{(x,i+10) for i,H in enumerate(layers) for e in H for x in e}
    assert len(G)==55 and len(triples(range(26),G))==30
    for move in [False,True]:
        P={e:(i if move or e not in d else 0) for i,e in enumerate(sorted(F),1)}
        used={(x,i) for e,i in P.items() for x in e}
        assert len(used)==30
        marked={(x,i) for i,H in enumerate(layers) for e in H for x in e} - used
        D=set()
        while True:
            old=set(marked)
            for e,j in P.items():
                for i,H in enumerate(layers):
                    if e not in H:continue
                    if all((x,i) not in used for x in e):D.add(e)
                    for x,y in [e,e[::-1]]:
                        if (x,i) in marked and (y,i) not in used: marked.add((x,j))
            if old==marked:break
        J={e for e,j in P.items() if all((x,j) not in marked for x in e)
           and any(e in H and all((x,i) in marked for x in e) for i,H in enumerate(layers))}
        assert (D,J)==((F,set()) if move else (d,F-d))
        def cost(X):
            return len(D&eg(V-X))-len(D&eg(X))+len(J&eg(X))
        best=min(cost(set(z)) for r in range(11) for z in combinations(V,r))
        assert best==(-15 if move else 1)
        print('26-vertex example, move to individual centers',move,
              'movable',len(D),'other rims',len(J),'minimum correction',best)



def girth_conflict(r):
    """Verify the two colliding relocation paths on a (2r+1)-cycle."""
    assert r >= 2
    layers = {}
    assignments = {}
    vertex = 0
    def new():
        nonlocal vertex
        vertex += 1
        return vertex
    def edge(x,y):
        return tuple(sorted((x,y)))
    arms = [[new() for _ in range(r)] + [0] for _ in range(2)]
    base = edge(arms[0][0],arms[1][0])
    layers['start'] = set(arms[0][:2]+arms[1][:2])
    layers['end'] = {0,arms[0][-2],arms[1][-2]}
    required = {base:{'start'}}
    times = {}
    for sign,arm in enumerate(arms):
        c = ['start'] + [(sign,i) for i in range(1,r)] + ['end']
        for i in range(r):
            e=edge(arm[i],arm[i+1])
            assignments[e]=c[i]
            times[e]=r-i
            required[e]={c[i],c[i+1]}
            if i+1 < r:
                tip=new()
                a=edge(arm[i],tip)
                assignments[a]=c[i+1]
                times[a]=1
                layers[c[i+1]] = set(arm[i:i+3]+[tip])
                layers['leaf',tip] = set(a)
                required[a]={c[i+1],('leaf',tip)}
    F=set(required)
    assert len(F)==4*r-1
    assert not triples(range(vertex+1),F)
    options = {e:{i for i,V in layers.items() if set(e)<=V} for e in F}
    assert options==required
    assert max(sum(x in S for S in layers.values()) for x in range(vertex+1)) <= 4
    used={(x,i) for e,i in assignments.items() for x in e}
    assert len(used)==2*len(assignments)==2*len(F)-2
    # Try to pack every rim. Unit propagation suffices for these examples.
    remaining=dict(options)
    taken=set()
    while remaining:
        e=min(remaining,key=lambda e:len(remaining[e]))
        L=remaining.pop(e)
        assert len(L)<=1
        if not L:
            break
        i=next(iter(L))
        taken.update((x,i) for x in e)
        for g,j in remaining.items():
            remaining[g]={k for k in j if all((x,k) not in taken for x in g)}
    else:
        raise AssertionError("all rims can be packed")
    free={(x,i) for i,V in layers.items() for x in V}-used
    marked=set(free)
    for t in range(1,r+1):
        front={e for e,j in assignments.items() if all((x,j) not in marked for x in e)
               and any(all((x,i) in marked for x in e) for i in options[e])}
        assert front=={e for e,s in times.items() if s==t}
        marked.update((x,assignments[e]) for e in front for x in e)
        while True:
            before=len(marked)
            for e,j in assignments.items():
                for x,y in [e,e[::-1]]:
                    if any((x,i) in marked and (y,i) in free for i in options[e]):
                        marked.add((x,j))
            if len(marked)==before: break
        assert all((x,'start') in marked for x in base)==(t==r)


if __name__=='__main__':
    private_loss()
    limit()
    for r in range(2,26): girth_conflict(r)
    print('Two-path collisions confirmed for every round from 2 to 25')
