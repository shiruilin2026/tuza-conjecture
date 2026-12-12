"""Excluding a classified remainder after one to seven deletions.
Python 3.10+, standard library. Run without -O. Vertices and edges are
zero-based integers and ordered pairs of integers. The partial assignments
in this file are a relaxation. No positive feasibility claim uses them.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from fractions import Fraction
if not __debug__:
    raise SystemExit("Enable assertions.")

def canonical(n,edges):
    degrees=Counter(v for e in edges for v in e)
    cells=[[x for x in range(n) if degrees[x]==d] for d in sorted(set(degrees.values()))]
    def image(perm):
        pos={x:i for i,x in enumerate(sum(perm,()))}
        return tuple(sorted(tuple(sorted((pos[x],pos[y]))) for x,y in edges))
    return min(map(image,product(*(permutations(c) for c in cells))))

@lru_cache(None)
def connected(m):
    if m==1:return [((0,1),)]
    # Delete a leaf or a non-bridge to obtain the previous graph.
    types=set()
    for old in connected(m-1):
        n=max(max(e) for e in old)+1
        for e in combinations(range(n+1),2):
            if e not in old:types.add(canonical(n+(e[1]==n),old+(e,)))
    return sorted(types)

def graphs(m,lower=(1,())):
    if m==0:
        yield ()
        return
    for i in range(lower[0],m+1):
        for e in connected(i):
            if (i,e)<lower:continue
            n=max(max(a) for a in e)+1
            for rest in graphs(m-i,(i,e)):
                yield e+tuple((x+n,y+n) for x,y in rest)

def projections(n,S,N):
    for q,t in product((4,5),(1,2)):
        for r in combinations(range(n),q-t):
            R=set(r)
            if any(u in N[v] for u,v in combinations(R,2)):continue
            Q=R|set(range(n,n+t))
            pts=sorted(x for x in S-R if N[x]&R)
            options=[sorted(Q-N[x])+[None] for x in pts]
            choices=[]
            for f in product(*options):
                # Unexposed edges must be a matching.
                missing=set(combinations(sorted(Q),2))
                for x,y in zip(pts,f):
                    adj=(N[x]&R)|({y} if y is not None else set())
                    missing.difference_update(combinations(sorted(adj),2))
                if 2*len(missing)==len(set(u for e in missing for u in e)):
                    choices.append(dict(zip(pts,f)))
            if choices:yield R,t,choices

def check(D):
    n=max(max(e) for e in D)+1
    S=set(range(n))
    N=[set() for _ in S]
    for x,y in D:N[x].add(y);N[y].add(x)
    B={x for x in S if len(N[x])>=2}
    P=list(projections(n,S,N))
    # Reject two-clique contradictions before searching larger families.
    def compatible(i,j):
        R,_,L=P[i]
        T,_,V=P[j]
        if len(R&T)>1:return False
        if not R&T:return True
        common=next(iter(R&T))
        return (any(all(f.get(z,common)==common for z in T-R) for f in L) and
                any(all(f.get(z,common)==common for z in R-T) for f in V))
    later=[sum(1<<j for j in range(i+1,len(P)) if compatible(i,j))
           for i in range(len(P))]
    @lru_cache(None)
    def optimistic(mask):
        if not mask:return 0
        i=(mask&-mask).bit_length()-1
        return max(optimistic(mask^(1<<i)),P[i][1]+optimistic(mask&later[i]))

    def forced_sharing(family):
        known=[set() for _ in S]
        for i in family:
            R,t,L=P[i]
            for x in R:known[x].update(R-{x})
        total=0
        for i in family:
            R,t,L=P[i]
            fixed={}
            for z in S-R:
                adj=known[z]&R
                if len(adj)>1:return None
                if adj:fixed[z]=next(iter(adj))
            min_shared=3
            outside=B-R-fixed.keys()
            for f in L:
                if any(f.get(z,y)!=y for z,y in fixed.items()):continue
                # A vertex in exactly one clique needs 6-q more neighbors.
                # Its extra edges are triangle-free in F, so their far
                # endpoints have degree at least two in the deleted graph.
                bad=sum(sum(f.get(z,x)==x for z in outside)<6-len(R)-t
                        for x in range(n,n+t))
                min_shared=min(min_shared,bad)
            if min_shared==3:return None
            total+=min_shared
        return (total+1)//2

    def maximum(mask):
        best=0
        def visit(mask,family,count):
            nonlocal best
            while mask and count+optimistic(mask)>best:
                i=(mask&-mask).bit_length()-1
                mask^=1<<i
                nxt=mask&later[i]
                newcount=count+P[i][1]
                if newcount+optimistic(nxt)<=best:continue
                penalty=forced_sharing(family+(i,))
                if penalty is None:continue
                best=max(best,newcount-penalty)
                visit(nxt,family+(i,),newcount)
        visit(mask,(),0)
        return best
    answer=n+maximum((1<<len(P))-1)
    optimistic.cache_clear()
    return len(P),answer

@lru_cache(None)
def M(n):
    return max([n*n//4]+[q*(q-1)//2+n-q+M(n-q) for q in range(3,min(n,5)+1)])

def one(n,limit=3):
    return max(q*(q-1)//2+n-q+M(n-q) for q in range(limit,6))
def two(n):
    return max(q*(q-1)//2+n-q+one(n-q) for q in (4,5))

if __name__=='__main__':
    print('m types projections order_upper_bound')
    for m in range(1,8):
        checks=[check(D) for D in graphs(m)]
        shapes,no=zip(*checks)
        assert max(no)<=17
        print(m,len(checks),sum(shapes),max(no),flush=True)
    for n in range(6,18):
        upper=(M(n) if n<=13 else one(n,4) if n<=16 else two(n))+7
        thresh=Fraction(1831*n,466)
        print('order',n,'upper',upper,'allowed floor',int(thresh))
        assert upper<=thresh
    assert M(14)==49 and one(14,4)<49
    print('PASS. The triangle-free order-fourteen equality case is handled in the proof.')
