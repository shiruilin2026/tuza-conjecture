"""Exact verification for 137/13 in Tuza_Sparse.tex. First run
./reduce_jointgen 11 > reduce_jointgen.log. No nonstandard dependencies."""
from itertools import permutations,combinations
from collections import defaultdict, Counter
from functools import lru_cache
if not __debug__: raise RuntimeError("Use Python without -O")
def read():
    for line in open('reduce_jointgen.log'):
        n,m,t=line.split();n=int(n);m=int(m)
        L=[(i,j) for j in range(n) for i in range(j) if (m>>(j*(j-1)//2+i))&1]
        yield n,m,L
def dom(n,L,x):
    W=((1<<n)-1)^(1<<x)
    N=[sum(1<<i for i in neighbors(L,v))&W for v in range(n)]
    Z=sorted(neighbors(L,x))
    k=n-1
    @lru_cache(None)
    def mat(S):
        if not S:return 0
        v=(S&-S).bit_length()-1
        U=S^(1<<v)
        b=mat(U)
        V=U&N[v]
        while V:
            b=max(b,1+mat(U^(V&-V)))
            V&=V-1
        return b
    choices=set()
    if len(Z)>4:return choices
    for d in range((k+1)//2+1):
        for C in combinations([i for i in range(n) if W>>i&1],d):
            mask=sum(1<<i for i in C)
            R=W^mask
            K=0
            f=R
            while f:
                i=(f&-f).bit_length()-1
                j=N[i]&R
                if j&(j-1):break
                K|=j
                f&=f-1
            else:
                d0=d-K.bit_count()//2
                miss=frozenset(i for i,v in enumerate(Z) if R>>v&1)
                if d0<=mat(W^K):choices.add((None,miss,0,False))
                for i,v in enumerate(Z):
                    if K>>v&1:continue
                    if d0<=1+mat(W^K^(1<<v)):choices.add((i,miss,1,False))
    return frozenset((w,X,t,s) for w,X,t,s in choices if not any(v==w and Y<X for v,Y,_,_ in choices))
def neighbors(L,x):
    return {a for a,b in L if b==x}|{b for a,b in L if a==x}
def matchings(L,V):
    if not V:
        yield frozenset()
        return
    v=min(V)
    yield from matchings(L,V-{v})
    for u in neighbors(L,v)&V:
        for M in matchings(L,V-{u,v}):
            yield M|{tuple(sorted([u,v]))}
def options(n,L,x):
    """List options (joint_w, uncovered contacts, c-m, safety)."""
    V=set(range(n))-{x}
    Z=sorted(neighbors(L,x))
    E=set(e for e in L if x not in e)
    out={}
    for M in matchings(E,V):
        U=set(i for e in M for i in e)
        F=E-M
        saf=any(not set(e)&set(Z) for e in F)
        # Under the one-vertex WKE obstruction c-m>=0. If packing a joint triangle, c-m>=1 by including the root in C.
        for size in range(len(M),len(M)+3):
            for C in combinations(V,size):
                C=set(C)
                if any(a not in C and b not in C for a,b in F):continue
                miss=frozenset(i for i,z in enumerate(Z) if z not in C)
                for w in [None]+[i for i,z in enumerate(Z) if z not in U]:
                    key=(w,miss,size-len(M))
                    if key not in out or saf:out[key]=saf
    return Z,{(w,miss,t,s) for (w,miss,t),s in out.items() if not any(w==v and t>=u and miss>=Y and s<=r and (u<t or miss>Y or s<r) for (v,Y,u),r in out.items())}
def paired(A,B,p,safe):
    for w,X,a,s in A:
        for t,Y,b,r in B:
            if w!=(None if t==None else p[t]):continue
            if safe and not(s or r):continue
            if a+b+int(any(p[y] in X for y in Y))<=2*int(t!=None):return True
    return False
@lru_cache(None)
def failures(A,B,d):
    return tuple(p for p in permutations(range(d)) if not paired(A,B,p,False))
def main():
    low=list(read())[:6]
    assert [m for _,m,N in low]==[4067537664,4135170816,4202041088,27632108976,761755033760,1034927321856]
    # payment in units 1/130 according to index in link of low vertex
    cost=[[30]*8+[0],[30]*4+[20]*4+[0],[30]*6+[10]*2+[0],[30]*7+[0]*2,[7]*10,[7]*10]
    bydeg=defaultdict(list)
    for k,(n,m,L) in enumerate(low):
        assert n==9+int(k>=4) and sum(cost[k])>=1370-130*n
        for x in range(n):
            # Verify safety for each retained option.
            Z=neighbors(L,x)
            U=set(range(n))-{x}-Z
            if not any(len(neighbors(L,i)&U)>=2 for i in U):
                safe=options(n,L,x)[1]
                assert all((w,X,t,True) in safe for w,X,t,s in dom(n,L,x)),(k,x)
            bydeg[len(Z)].append((k,x,dom(n,L,x)))
    exc=[]
    for d,rows in bydeg.items():
        for i,(k,x,A) in enumerate(rows):
            for l,y,B in rows[i:]:
                f=failures(A,B,d)
                if f:exc.append((k,x,l,y,d,len(f)))
    print('exceptional roots',exc)
    assert exc==[(1,8,1,8,4,16)]
    assert sum(cost[1][:8])==200
    hist=Counter()
    for n,m,L in list(read())[6:]:
        assert n==11
        flags=[]
        for x in range(11):
            d=len(neighbors(L,x))
            A=dom(n,L,x)
            flags.append([(k,y) for k,y,B in bydeg[d] if failures(A,B,d)])
        # The only possible adjacent low vertices have type B and share
        # exactly four neighbors, the positions 0..3 in their links.
        P={i for i in range(11) if any(k==1 and y<4 for k,y in flags[i])}
        assert all(not neighbors(L,i)&P for i in P),m
        # All low neighbors at a degree-11 vertex are independent.
        M=[max([0]+[cost[k][y] for k,y in flags[i]]) for i in range(11)]
        val=0
        for size in range(1,6):
            for X in combinations(range(11),size):
                if all(a not in X or b not in X for a,b in L):val=max(val,sum(M[i] for i in X))
        assert val<=60,m
        hist[val]+=1
    assert sum(hist.values())==210
    print('degree 11 maximum outgoing in 1/130',sorted(hist.items()))

from itertools import combinations,combinations_with_replacement
def order12_links():
    V=set(range(5))
    patterns=[(X,Y) for X in combinations(V,2) for Y in combinations(V-set(X),2) if X<Y]
    aa,bb=patterns[0]
    for rest in combinations_with_replacement(patterns,2):
        L=set()
        for i,(X,Y) in enumerate([(aa,bb),*rest]):
            x,y=5+2*i,6+2*i
            L.add((x,y))
            L.update((z,x) for z in X);L.update((z,y) for z in Y)
        for q in range(2,5):
            for U in combinations(V,q):
                J=L|{(z,11) for z in U}
                if all(sum(1 for e in J if v in e)>=2 for v in V):yield J
def wke(L,n):
    N=[sum(1<<b for a,b in L if a==x)+sum(1<<a for a,b in L if b==x) for x in range(n)]
    @lru_cache(None)
    def mat(S):
        if not S:return 0
        v=(S&-S).bit_length()-1;U=S^(1<<v)
        b=mat(U);V=U&N[v]
        while V:
            b=max(b,1+mat(U^(V&-V)))
            V&=V-1
        return b
    W=(1<<n)-1
    for c in range(mat(W),0,-1):
        for C in combinations(range(n),c):
            U=W^sum(1<<x for x in C)
            J=0;R=U
            while R:
                v=(R&-R).bit_length()-1
                q=U&N[v]
                if q&(q-1):break
                J|=q;R&=R-1
            else:
                if c<=J.bit_count()//2+mat(W^J):return C
    return None

if __name__=='__main__':
    main()
    cnt=0
    for G in order12_links():
        assert wke(G,12) is not None
        cnt+=1
    print('Order 12 candidate patterns checked',cnt)
