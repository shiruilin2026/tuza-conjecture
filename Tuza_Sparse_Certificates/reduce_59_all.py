"""Verify degree-five against degree-nine neighborhoods.
c++ -std=c++17 -O3 reduce_59gen.cpp -o reduce_59gen
./reduce_59gen > reduce_59.inputs
python3 reduce_59_all.py
Use assertions enabled. This verifier is independent of the certificate search.
"""
from collections import Counter
from itertools import combinations
if not __debug__:raise RuntimeError("Use Python without -O")
def mask_edges(V):return frozenset(''.join(sorted(e)) for e in combinations(V,2))
def decode(g):return frozenset(g[i:i+2] for i in range(0,len(g),2))
def N(E,x):return {z for e in E if x in e for z in e if z!=x}
def red(L,E):
    g=sorted(E&mask_edges(L))
    for m in range(1,len(L)//2+1):
        for M in combinations(g,m):
            W=set(''.join(M))
            if len(W)<2*m:continue
            J=[e for e in g if e not in M and W.intersection(e)]
            if any(all(set(C).intersection(e) for e in J) for C in combinations(L,m)):return True
    return False
def variants(E):
    Y=sorted(N(E,'r')-{'w'})
    assert len(Y)==4
    add=[''.join(sorted(x+y)) for x in Y for y in 'jk']+['jk']
    for i in range(512):
        F=E|{'jr','kr'}|{e for j,e in enumerate(add) if i>>j&1}
        if min(len(N(F,x)) for x in 'jk')<3:continue
        if red(set(Y)|set('wjk'),F):continue
        yield F
def verify(E,line,centers='vw',extra=0):
    p,c,z=line.split()
    W=set(centers)
    C=decode(c)
    P=[p[i:i+3] for i in range(0,len(p),3)]
    D=set().union(*(mask_edges(t) for t in P))
    assert C<=E and D<=E and len(D)==3*len(P)
    assert all(len(t)==3 and len(set(t))==3 for t in P)
    assert all(W.intersection(e) or e in C for e in D)
    for v in W:
        for x,y in combinations(N(E,v),2):
            if ''.join(sorted([x,y])) not in E:continue
            assert mask_edges(v+x+y)&C
    if z=='-':
        assert len(C)+extra<2*len(P)
        return 'strict'
    assert len(C)+extra==2*len(P)
    assert len(z)==len(set(z))==4 and not set(z)&(W|set('jk'))
    a,b,x,y=z
    assert mask_edges(a+b+x)|mask_edges(a+b+y)<=E-D
    assert not mask_edges(x+y)<=E-D
    return 'diamond'
def main():
    counts=Counter()
    with open('reduce_59_all.certs') as f:
        for row in open('reduce_59.inputs'):
            _,g=row.split()
            E=decode(g)
            assert N(E,'v')==set('abcdw') and N(E,'w')==set('abcdrstuv')
            case='complete' if 'ab' in E else 'incomplete'
            line=next(f).strip()
            if line!="residual":
                counts[case,verify(E,line)]+=1
                continue
            assert case=="complete"
            assert not [y for y in "rstu" if len(N(E,y))==5 and mask_edges(N(E,y))<=E and len(N(E,y)&N(E,"v"))<=3]
            counts['complete','residual']+=1
            for y in 'rstu':
                d=len(N(E,y))
                if d<5 or d>7:continue
                line=next(f).strip()
                if line!='expand':
                    counts['third',verify(E,line,'vw'+y,7-d)]+=1
                    continue
                assert y=='r' and d==5
                counts['third','expanded']+=1
                for F in variants(E):
                    counts['expanded',verify(F,next(f),'vwr')]+=1
        assert next(f,None) is None
    print(sorted(counts.items()))
    assert sum(n for (k,_),n in counts.items() if k=='complete')==5623
    assert sum(n for (k,_),n in counts.items() if k=='incomplete')==24543
if __name__=='__main__':main()
