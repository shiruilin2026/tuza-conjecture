"""Independent exact checks for the adjacent seven-, eight-, nine-link argument.
Usage: python3 audit_sparse_profiles.py [folder holding profiles.jsonl].
Matrices are tuples of integer rows, with the low bit in column 0.
This implementation does not import the manuscript verifier.
"""
from itertools import combinations,product,permutations
from functools import lru_cache
from collections import Counter,defaultdict
from math import comb
from fractions import Fraction as Q
import json,sys
from pathlib import Path

def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit

def full(G): return (1<<len(G))-1
def bit(i): return 1<<i

def graph(n,edges):
    A=[0]*n
    for u,v in edges:
        assert u!=v
        A[u]|=bit(v)
        A[v]|=bit(u)
    return tuple(A)

def edges(A):
    return [(i,j) for i,row in enumerate(A) for j in vertices(row) if i<j]

def matrix(A,order):
    M=[0]*len(order)
    for a,x in enumerate(order):
        for b in range(a):
            if A[x] & bit(order[b]):
                M[a] |= bit(b)
                M[b] |= bit(a)
    return tuple(M)

def twins(A,part):
    if len(part)<2:
        return True
    x=part[0]
    return all(not ((A[x]^A[y]) & ~(bit(x)|bit(y))) for y in part[1:])

def stable(A,palette):
    D=defaultdict(list)
    for i,c in enumerate(palette):
        D[c,A[i].bit_count()].append(i)
    parts=[D[k] for k in sorted(D)]
    while True:
        sets=[sum(bit(i) for i in block) for block in parts]
        pieces=[]
        for block in parts:
            if twins(A,block):
                pieces.append(block)
                continue
            D=defaultdict(list)
            for i in block:
                D[tuple((A[i]&B).bit_count() for B in sets)].append(i)
            pieces.extend(D[k] for k in sorted(D))
        if len(parts)==len(pieces):
            return parts
        parts=pieces

def canonical(A,palette=None):
    if palette is None: palette=(0,)*len(A)
    parts=stable(A,palette)
    options=[(part,) if twins(A,part) else permutations(part) for part in parts]
    best=min(matrix(A,[x for block in order for x in block]) for order in product(*options))
    return tuple(palette[v] for part in parts for v in part), best

@lru_cache(None)
def iso(A,U,B,V):
    """Enumerate every color-preserving map from V(A) to V(B)."""
    assert len(A)==len(B)
    source=sorted(range(len(A)),key=lambda i: -A[i].bit_count())
    z=[None]*len(A)
    def extend(k,unused):
        if not unused:
            yield tuple(z)
            return
        v=source[k]
        for w in vertices(unused):
            if bool(bit(v)&U)!=bool(bit(w)&V):continue
            if A[v].bit_count()!=B[w].bit_count():continue
            if any(bool(A[v]&bit(i))!=bool(B[w]&bit(z[i])) for i in source[:k]):continue
            z[v]=w
            yield from extend(k+1,unused^bit(w))
    return tuple(extend(0,full(A)))

def all_graphs(n):
    census=[{()}]
    for r in range(n):
        layer=set()
        for A in census[-1]:
            for row in range(1<<r):
                G=tuple(A[v] | (bit(r) if row&bit(v) else 0) for v in range(r))+(row,)
                layer.add(canonical(G)[1])
        print("unlabelled order",r+1,"count",len(layer),flush=True)
        census.append(layer)
    return census

def matchings(A,free=None,matched=0,mates=(),perfect=False):
    if free is None: free=full(A)
    if not free:
        yield matched,mates
        return
    i=next(vertices(free))
    free ^= bit(i)
    if not perfect:
        yield from matchings(A,free,matched,mates,perfect)
    for j in vertices(A[i]&free):
        yield from matchings(A,free^bit(j),matched|bit(i)|bit(j),mates+((i,j),),perfect)

def link_ok(A):
    if any(r.bit_count() < 2 for r in A): return False
    if any(A[i].bit_count()==A[j].bit_count()==2 and A[i]&A[j] for i,j in edges(A)):
        return False
    if len(A)<=7:
        # Check connectedness by reachability.
        found=1
        while True:
            f=found
            for i in vertices(found):
                found |= A[i]
            if f==found: break
        if found!=full(A): return False
    for W,M in matchings(A,perfect=len(A)==8):
        if not W: continue
        # Complement of a cover must induce no unmatched edge touching W.
        K=list(A)
        for i,j in M:
            K[i] ^= bit(j)
            K[j] ^= bit(i)
        for Utuple in combinations(range(len(A)),len(A)-len(M)):
            U=sum(bit(i) for i in Utuple)
            if not any(K[i]&U for i in vertices(U&W)):
                return False
    return True

def code(s):
    return frozenset(s[i:i+2] for i in range(0,len(s),2))

def face(t):
    return frozenset("".join(sorted(uv)) for uv in combinations(t,2))

def verify_chain(row,centers=None):
    kind,encoded,p,c,z,*chain=row
    G=code(encoded)
    V=set(encoded)
    if centers is None: centers=set("v" if kind=="one" else ("vwx" if kind in ("777", "Y") else "vw"))
    common=V-centers
    for e in G:
        assert len(e)==2 and e[0]<e[1]
    assert centers<=V
    center_edges={e for e in G if set(e)&centers}
    links={v:set("".join(e for e in G if v in e))-{v} for v in centers}
    all_known=kind=="Y" or kind=="small" and ('vw' in G or len(links['v']&links['w'])==3)
    unknown=set() if all_known else face(common)-G-set().union(*(face(T) for T in links.values()))
    triangles=[face(t) for t in combinations(V,3) if face(t)<=G]
    waived=set()
    def witness(arr,C,deleted=None):
        assert all(len(x)==len(set(x))==3 for x in arr)
        pack=frozenset().union(*(face(t) for t in arr))
        assert len(arr)>0 and len(pack)==3*len(arr) and pack<=G
        if deleted is None:
            D=center_edges|pack
        else:
            assert 0<=deleted<bit(len(G))
            D=center_edges|{e for i,e in enumerate(sorted(G)) if deleted & bit(i)}
            assert pack<=D
        cost=code(C)
        assert cost<=G and (D-center_edges-waived)<=cost
        assert all(T&cost for T in triangles if T&D)
        return D, 2*len(arr)-len(cost)
    for stage in (chain[0] if chain else []):
        gained=set()
        for e,i,P,j,Q0 in stage:
            D,a=witness(*P,deleted=i)
            D0,b=witness(*Q0,deleted=j)
            assert a==b==0 and e in D-D0-center_edges
            assert not any(set(e)&set(f) for f in unknown)
            assert all(T&D0 for T in triangles if e in T)
            gained.add(e)
        waived.update(gained)
    D,gain=witness([p[i:i+3] for i in range(0,len(p),3)],c)
    if z=="-":
        assert gain>0
    else:
        assert len(z)==len(set(z))==4 and set(z)<=common and gain==0
        # A literal induced diamond, including all unknown-edge statuses.
        assert len(face(z)&(G-D))==5 and not face(z)&unknown
    return kind,G,centers,"chain" if chain else "strict" if z=="-" else "diamond"

def profile(A,centers=2):
    return canonical(A,(1,)*centers+(0,)*(len(A)-centers))

def check_data(path):
    proofs=defaultdict(set)
    types=Counter()
    for line in path.read_text().splitlines():
        kind,G,roots,method=verify_chain(json.loads(line))
        types[kind,method]+=1
        if kind not in ('one','77','777','78','79','Y','end','close'):continue
        names=sorted(roots)+sorted(set("".join(G))-roots)
        A=graph(len(names),((names.index(x),names.index(y)) for x,y in G))
        if kind=="Y":
            proofs[kind].add(G)
        elif kind=="one":
            proofs[kind].add(canonical(matrix(A,range(1,len(A))))[1])
        else:
            proofs[kind].add(profile(A,len(roots)))
    print("certificate counts",dict(types),flush=True)
    return proofs

@lru_cache(None)
def rooted(A,r,H=0):
    return canonical(A,tuple(2*(i==r)+int(bool(bit(i)&H)) for i in range(len(A))))

@lru_cache(None)
def contact(A,r,H=0):
    W=tuple(vertices(A[r]))
    C=matrix(A,W)
    M=sum(bit(i) for i,t in enumerate(W) if bit(t)&H)
    return canonical(C,tuple(int(bool(bit(i)&M)) for i in range(len(C))))

def combine(A,r,H,B,t,J):
    # Vertex 0 has link A (root 1), vertex 1 has link B (root 0).
    U=tuple(vertices(A[r]))
    V=tuple(vertices(B[t]))
    assert len(U)==len(V)
    A0=matrix(A,U)
    B0=matrix(B,V)
    U0=sum(bit(i) for i,x in enumerate(U) if H&bit(x))
    V0=sum(bit(i) for i,x in enumerate(V) if J&bit(x))
    X={r:1}
    for u in range(len(A)):
        if u!=r: X[u]=len(X)+1
    extra={u:len(A)+1+k for k,u in enumerate(v for v in range(len(B)) if v!=t and v not in V)}
    orders=iso(A0,U0,B0,V0)
    assert orders
    for perm in orders:
        Y={t:0,**extra}
        Y.update({V[j]: X[U[i]] for i,j in enumerate(perm)})
        n=len(A)+1+len(extra)
        full_edges=[(X[i],X[j]) for i,j in edges(A)]+[(0,x) for x in X.values()]
        full_edges += [(Y[i],Y[j]) for i,j in edges(B)]+[(1,y) for y in Y.values()]
        G=graph(n,full_edges)
        assert len(set(Y.values()))==len(B) and len(set(X.values()))==len(A)
        assert matrix(G,[X[i] for i in range(len(A))])==A
        assert matrix(G,[Y[i] for i in range(len(B))])==B
        yield G,X,Y

def first(census):
    for n in range(1,9):
        eligible=[G for G in census[n] if link_ok(G)]
        if n<=4: assert not eligible
        if n in (5,6):
            assert all(all(row.bit_count()>=n-2 for row in A) for A in eligible)
        print("non-excluded links at",n,len(eligible),flush=True)
        if n==7: links7=eligible
        if n==8: links8=eligible
    assert len(links7)==109 and len(links8)==514
    return links7,links8


def triple_shape(A,u):
    W=A[u]
    if W.bit_count()!=4: return False
    forms=[(0,2,2,2),(1,2,2,3),(2,2,2,2)]
    deg=tuple(sorted((A[x]&W).bit_count() for x in vertices(W)))
    return deg in forms and all(A[x]==W for x in vertices(full(A)^W))

def triple_profiles(proofs):
    signatures=set()
    for missing in ([(0,3),(1,3),(2,3)],[(0,3),(1,3)],[(0,2),(1,3)]):
        for coincidence in range(3):
            base=[3,4,5,6]
            A=[(base[i],base[j]) for i,j in combinations(range(4),2) if (i,j) not in missing]
            # 0 is v, 1 is w, 2 is x, 7 is the third independent neighbor.
            X=[8,9]
            Y=([8,9][:coincidence]+[10,11][:2-coincidence])
            n=12-coincidence
            A+=[(a,x) for a in base for x in (0,1,2,7,*X,*Y)]
            A+=[(0,j) for j in (1,2,7)]+[(1,i) for i in X]+[(2,i) for i in Y]
            signatures.add(profile(graph(n,A),3))
    assert len(signatures)==9 and signatures==proofs['777']

def survivors77(seven,proofs):
    rooted_graphs=defaultdict(dict)
    for A in seven:
        for r in range(7):
            if A[r].bit_count()>=4:
                rooted_graphs[contact(A,r)][rooted(A,r)]=(A,r)
    pairs={}
    for same in rooted_graphs.values():
        choices=list(same.values())
        for k,(A,r) in enumerate(choices):
            for B,t in choices[k:]:
                for G,X,Y in combine(A,r,0,B,t,0):
                    pairs[profile(G)]=G
    counts=Counter((G[0]&G[1]).bit_count() for G in pairs.values())
    print("77 joint profiles",dict(counts),flush=True)
    assert counts=={4:2917,5:831,6:41} and proofs['77']<=pairs.keys()
    rem=[G for key,G in pairs.items() if key not in proofs['77']]
    assert len(rem)==24
    matches=set()
    for G in rem:
        S=G[0]&G[1]
        forced=sum(bit(i) for i in vertices(S) if G[i].bit_count()>=8)
        assert S.bit_count()==4 and forced.bit_count()>=3
        assert all((G[v]&forced).bit_count()>=2 for v in vertices(forced))
        if all((G[v]&S).bit_count()>=2 for v in vertices(S)):
            assert all((G[v]&G[i]).bit_count()>=4 for v in vertices(S) for i in (0,1))
        shapes=[]
        for i in (0,1):
            order=tuple(vertices(G[i]))
            A=matrix(G,order)
            r=order.index(1-i)
            shapes.append(triple_shape(A,r))
            fh=sum(bit(j) for j,w in enumerate(order) if forced&bit(w))
            for H in range(128):
                if H&bit(r) or H&fh!=fh:continue
                matches.add(rooted(A,r,H))
        assert shapes[0]==shapes[1]
    print("77 residual profiles",len(rem),"marked ends",len(matches),flush=True)
    return matches

def marked7(seven,proofs,matches):
    eligible=Counter()
    assert len(proofs['one'])==33 and proofs['one']<=set(seven)
    for A in seven:
        if A in proofs['one']:continue
        for H in range(128):
            U=full(A)^H
            tested=[r for r in vertices(U) if A[r].bit_count()>=4]
            if any(rooted(A,r,H) not in matches for r in tested):continue
            if any(triple_shape(A,r) and (U&~A[r]).bit_count()>=2 for r in tested):continue
            B={x for x in vertices(H) if A[x].bit_count()>=4 and (A[x]&H).bit_count()>=2}
            assert len(B)>=4 and (tested or len(B)>=5)
            if len(B)==4:
                assert tested and all(set(vertices(A[r]))==B for r in tested)
                assert all(len(set(vertices(A[v]))&B)>=2 for v in B)
            eligible[len(B)]+=1
            yield A,H,B
    print("surviving marked 7 links",dict(eligible),flush=True)
    assert eligible=={4:12,5:95,6:84,7:26}

def compatible(all6,all7,seven,eight,proofs):
    triple_profiles(proofs)
    matches=survivors77(seven,proofs)
    all_colors=list(marked7(seven,proofs,matches))
    tariffs(all6,all7,eight,all_colors,proofs)
    if "close" in proofs: closed(eight,all_colors,proofs)

def marked_pairs(A,H,y,choices,proofs,n):
    # There is no search for certificates here. Only profiles already
    # supported by independent checks of explicit witnesses are excluded.
    for B,t,J,b,ordinary in choices:
        if n==9 and not b:continue
        for G,X,Y in combine(A,y,H,B,t,J):
            Y7=[X[i] for i in vertices(full(A)^H)]
            if any(G[i].bit_count()>7 for i in Y7):
                continue
            if any(G[i]&bit(j) and (G[i]&G[j]).bit_count()>4
                   for i,j in combinations(Y7,2)):
                continue
            if profile(G) in proofs[f"7{n}"]:
                yield None
                continue
            enhanced="Y" in proofs
            forces_rich=(enhanced and ordinary and min(q.bit_count() for q in A)>=4
                         and any(G[j].bit_count()>=10 for j in vertices(G[0])))
            forces_large=sum(max(0,G[j].bit_count()-8) for j in vertices(G[0]))
            if not b:
                yield Q(),forces_rich,forces_large
                continue
            common=G[0]&G[1]
            high=sum(bit(i) for i in vertices(common) if G[i].bit_count()>=8)
            known=sum(1 for i in vertices(common)
                      if G[i].bit_count()>=9 and ((G[i]&(G[1] if enhanced else common)).bit_count()>=(4 if enhanced else 3))
                      and G[i]&high)
            assert known<=b
            yield (Q(4-known,4*(b-known)) if known<4 else Q()),forces_rich,forces_large

def tariffs(all6,all7,eight,colors,proofs):
    # Ordinary seven-link alternatives; quotient by color and by the root.
    table=defaultdict(dict)
    for B,J,eligible in colors:
        for t in vertices(J):
            root=rooted(B,t,J)
            k=contact(B,t,J)
            table[k][root]=(B,t,J,len(eligible) if t in eligible else 0,True)
    C=graph(7,[*combinations(range(6),2),(0,6),(1,6),(2,6)])
    table[contact(C,4,63)][None]=(C,4,63,6,False)
    by_common={s:list(records.values()) for s,records in table.items()}
    maximum={s:max((Q(1,b) if b else Q()) for _,_,_,b,_ in choices)
             for s,choices in by_common.items()}
    print("7-link colored common graphs",len(by_common),flush=True)
    eight_cases(eight,by_common,maximum,proofs)
    nine_cases(all7,by_common,maximum,proofs)
    if "end" in proofs:
        endpoint(all6,all7,by_common,maximum,proofs)

def eight_cases(eight,table,maximum,proofs):
    counts=Counter()
    surviving=Counter()
    d95=Counter()
    cache={}
    for A in eight:
        for H in range(256):
            U=full(A)^H
            if H.bit_count()<2 or U.bit_count()<=1:continue
            if any(A[y].bit_count()>=7 for y in vertices(U)):continue
            if any(A[i]&bit(j) and (A[i]&A[j]).bit_count()>=4
                   for i,j in combinations(vertices(U),2)):continue
            possible=[y for y in vertices(U) if A[y].bit_count()>=4 and (A[y]&H).bit_count()>=2]
            if len(possible)<2:continue
            signatures={y:contact(A,y,H) for y in vertices(U)}
            if not set(signatures.values())<=table.keys():continue
            if sum(maximum[s] for s in signatures.values())<=Q(1,4 if "Y" in proofs else 3):continue
            counts["needs pairing"]+=1
            total=Q()
            no_rich=Q()
            no_large=Q()
            single_nine=True
            for y,s in signatures.items():
                if A[y].bit_count()<4:continue
                key=rooted(A,y,H)
                if key not in cache:
                    costs=set(marked_pairs(A,H,y,table[s],proofs,8))
                    cache[key]=costs-{None}
                if not cache[key]:
                    counts["excluded"]+=1
                    break
                total+=max(q for q,_,_ in cache[key])
                quiet=[q for q,r,g in cache[key] if not g]
                if not any(g<=1 for _,_,g in cache[key]): single_nine=False
                if not quiet:
                    no_large=None
                elif no_large is not None:
                    no_large+=max(quiet)
                restricted=[q for q,r,_ in cache[key] if not r]
                if not restricted:
                    no_rich=None
                elif no_rich is not None:
                    no_rich+=max(restricted)
            else:
                assert total<=Q(1,3), (A,H,total)
                counts["bounded"]+=1
                surviving[total]+=1
                if "Y" in proofs and total>Q(1,5):
                    if single_nine:
                        assert U.bit_count()==2
                        missing=[(i,j) for i,j in combinations(range(8),2) if not A[i]&bit(j)]
                        assert missing==[tuple(vertices(U))]
                        counts['single nine']+=1
                    for u in vertices(H):
                        if (H&A[u]).bit_count()>3:continue
                        C=tuple(vertices(U&A[u]))
                        assert len(C)<=3
                        d95[len(C)]+=1
                        if len(C)==3:
                            b=len(C)+sum((A[i]&A[u]&H).bit_count() for i in C)
                            d95['sum '+str(b)]+=1
                            assert b>=9
                if "Y" in proofs and no_large is not None and no_large>Q(1,5):
                    absent=[(i,j) for i,j in combinations(range(8),2) if not A[i]&bit(j)]
                    assert U.bit_count()==2 and absent==[tuple(vertices(U))]
                    counts["near clique"]+=1
                if "Y" in proofs and no_rich is not None and no_rich>Q(1,4):
                    absent=[(i,j) for i,j in combinations(range(8),2) if not A[i]&bit(j)]
                    assert U.bit_count()==2 and tuple(vertices(U)) in absent
                    assert 1<=len(absent)<=2 and all((bit(i)|bit(j))&U for i,j in absent)
                    counts["dense exceptional"]+=1
    print("Five-payer D9 condition",dict(d95),flush=True)
    print("8-link full tests",dict(counts),flush=True)
    print("8-link surviving payments",sorted((str(q),j) for q,j in surviving.items()),flush=True)
    if "Y" in proofs:
        assert counts["needs pairing"]==5148 and counts["dense exceptional"]<=3
    else:
        assert counts["needs pairing"]==4936

def nine_cases(all7,table,maximum,proofs):
    count=Counter()
    H=bit(7)|bit(8)
    for B in all7:
        if any(not 2<=r.bit_count()<=4 for r in B):continue
        if any((B[i]&B[j]).bit_count()>=2 for i,j in edges(B)):continue
        for high_adj in (0,1):
            A=graph(9,edges(B)+[(i,j) for i in range(7) for j in (7,8)]
                    +([(7,8)] if high_adj else []))
            count['initial']+=1
            labels=[contact(A,r,H) for r in range(7)]
            if any(not maximum.get(k) for k in labels):continue
            count['compatible signatures']+=1
            sets=[set(marked_pairs(A,H,r,table[k],proofs,9)) for r,k in enumerate(labels)]
            if not all(sets):continue
            count['needs joint tests']+=1
            assert any(possibilities=={None} for possibilities in sets)
    print("9-link full tests",dict(count),flush=True)
    assert count["needs joint tests"]==8

def check_special_ten(proofs):
    # First use the paper labels. Then convert to the data file labels.
    cases=set()
    for extra in (set(),{"ef"}):
        E=((face("xvyabe")-{"ey"}) | (face("xwzacf")-{"fz"})
             | face("xyabcdf") | face("xzabcde") | extra)
        pack=["aby","afw","axv","bev","cdy","cxw","fxy"]
        cover="ab ac af ax av be by cd cf cx dy fx xv zw".split()
        G=''.join(sorted(E))
        verify_chain(["Y",G,"".join(pack),"".join("".join(sorted(e)) for e in cover),"aecd"],centers=set("vwy"))
        names=dict(zip("xyz","sxt"))
        cases.add(frozenset("".join(sorted(names.get(i,i) for i in e)) for e in E))
    if len(proofs["Y"])>2:
        first=(face("xvyabe")-{"ey"}) | face("xyabcdf")
        profiles={first | (face("xwcdef")-{"ef"})}
        for r,a,b in ("fcd","ecd","fac","fec"):
            for ef in [set(),{"ef"}]:
                profiles.add(first | (face("xwz"+a+b+r)-{"".join(sorted(r+"z"))})
                             | face("xz"+"abcdef".replace(r,"")) | ef)
        assert len(profiles)==8
        cases={frozenset("".join(sorted(names.get(i,i) for i in e)) for e in E)
               for E in profiles}
        pack="aby axv bev cfy cxw dfw dxy".split()
        cover="ab ae ax ay be by cd cf cx df dx ew fx xv".split()
        E=first | (face("xwcdef")-{"ef"})
        verify_chain(["Y","".join(sorted(E)),"".join(pack),"".join("".join(sorted(e)) for e in cover),"cdab"],centers=set("vwy"))
    assert cases==proofs["Y"]
    print("special-ten certificate checked in both paper and data labels")


@lru_cache(maxsize=16384)
def common_signature(M,H):
    return canonical(M,tuple(int(bool(bit(i)&H)) for i in range(len(M))))

def common_restricted(A,i,H):
    U=tuple(vertices(A[i]))
    M=matrix(A,U)
    h=sum(bit(k) for k,v in enumerate(U) if H&bit(v))
    return common_signature(M,h)

def equal_cases_3(all6):
    for local_edges in ([],[(0,1)],[(0,1),(1,2)],[(0,1),(1,2),(0,2)]):
        B=graph(3,local_edges)
        # Orbit representatives for six high-neighbor sets of size 2 or 3.
        actions=[]
        for s in iso(B,0,B,0):
            actions.append({m:sum(bit(s[v]) for v in vertices(m)) for m in (3,5,6,7)})
        words=[]
        for W in product((3,5,6,7),repeat=6):
            if any(tuple(action[q] for q in W)<W for action in actions):continue
            words.append(W)
        H=7<<6
        for C in all6:
            if any(not 1<=r.bit_count()<=4 for r in C):continue
            common=[(i,j,(C[i]&C[j]).bit_count()) for i,j in edges(C)]
            if any(t>=3 for i,j,t in common):continue
            for high in words:
                if any(not 4<=(C[i].bit_count()+high[i].bit_count())<=6 for i in range(6)):continue
                if any(t+(high[i]&high[j]).bit_count()>3 or t==2 for i,j,t in common):continue
                # t=2 forces exactly one shared high position to stay
                # below four. But equality at three would require two.
                A=tuple(C[i]|(high[i]<<6) for i in range(6))+tuple(
                         (B[k]<<6)|sum(bit(i) for i in range(6) if high[i]&bit(k))
                         for k in range(3))
                yield A,H,tuple(range(6))

def equal_cases_2(all7):
    H=3<<7
    for B in all7:
        for extra in range(7):
            pay=tuple(i for i in range(7) if i!=extra)
            if any(not 2<=B[i].bit_count()<=4 for i in pay):continue
            for n in range(3):
                if not 2<=B[extra].bit_count()+n<=6:continue
                for high_neighbor in (0,1):
                    link=[r|H for r in B]+[full(B),full(B)]
                    for k in range(n,2):
                        link[extra] ^= bit(k+7)
                        link[k+7] ^= bit(extra)
                    if high_neighbor:
                        link[7]|=bit(8)
                        link[8]|=bit(7)
                    if any((link[i]&link[j]).bit_count()>3 for i,j in edges(B)):continue
                    yield tuple(link),H,pay

def endpoint(all6,all7,table,maximum,proofs):
    for nh,cases in [(2,equal_cases_2(all7)),(3,equal_cases_3(all6))]:
        tested=compatible=hard=0
        for A,H,payers in cases:
            if min(q.bit_count() for q in A)<2:continue
            tested+=1
            colors=[common_restricted(A,r,H) for r in payers]
            if not all(maximum.get(c) for c in colors):continue
            compatible+=1
            possibilities=[]
            for r,c in zip(payers,colors):
                possible=set()
                for B,t,J,b,ordinary in table[c]:
                    if not b:continue
                    assert ordinary
                    for G,X,Y in combine(A,r,H,B,t,J):
                        if max(G[i].bit_count() for i in vertices(G[0]))>=10:continue
                        Y7=[X[i] for i in vertices(full(A)^H)]
                        if any(G[i].bit_count()>7 for i in Y7):continue
                        if any(G[i]&bit(j) and (G[i]&G[j]).bit_count()>4
                               for i,j in combinations(Y7,2)):continue
                        possible.add(profile(G))
                possibilities.append(possible)
            if not all(possibilities):continue
            hard+=1
            assert any(C<=proofs['end'] for C in possibilities)
        print("endpoint high count",nh,"generated, colors, final",tested,compatible,hard,flush=True)
        assert (tested,compatible,hard)==({2:(3098,88,0),3:(81348,138,3)}[nh])

def closed(eight,colors,proofs):
    # Every seven-link has precisely five recipients and no edge of
    # multiplicity four or higher to a seven-vertex in the equality case.
    table=defaultdict(list)
    for A,H,B in colors:
        if len(B)!=5 or any(A[i].bit_count()>=4 for i in vertices(full(A)^H)):continue
        assert B==set(i for i,row in enumerate(A) if row.bit_count()>=4)
        for x in vertices(H):table[contact(A,x,H)].append((A,H,B,x))
    print("equality colored signatures, roots",len(table),sum(map(len,table.values())),flush=True)
    visited=set()
    paired=set()
    for A in eight:
        for H in range(1,255):
            U=full(A)^H
            payers=[i for i in vertices(U) if A[i].bit_count()>=4]
            if len(payers)!=1:continue
            y=payers[0]
            if A[y].bit_count()>6:continue
            if any(contact(A,i,H) not in table for i in vertices(U)):continue
            key=rooted(A,y,H)
            if key in visited: continue
            visited.add(key)
            for B,J,R,t in table[contact(A,y,H)]:
                assert t in R
                for G,X,Y in combine(A,y,H,B,t,J):
                    seven=[X[i] for i in vertices(U)]
                    if any(G[i].bit_count()>7 for i in seven):continue
                    if any(G[i]&bit(j) and (G[i]&G[j]).bit_count()>4 for i,j in combinations(seven,2)):continue
                    if any(G[i].bit_count()>8 for i in vertices(G[0])): continue
                    P=profile(G)
                    if P in proofs['78']:continue
                    assert P in proofs['close'],(A,H,G)
                    paired.add(P)
    print("equality checks",len(visited),"unlabeled residuals",len(paired),"available",len(proofs['close']),flush=True)

def main():
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent/'side'
    proofs=check_data(folder if folder.is_file() else folder/'profiles.jsonl')
    census=all_graphs(8)
    seven,eight=first(census)
    compatible(census[6],census[7],seven,eight,proofs)
    if "Y" in proofs:
        check_special_ten(proofs)
    print("PASS adjacent-profile check")

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Run with assertions enabled.")
    main()
