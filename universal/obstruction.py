"""A realizable conflict between long omissions and short requests.

Vertices are single characters. A triangle 'abc' gives all its edges.
A book 'abxy' has base ab, tips x,y. No external dependencies.
"""
from functools import lru_cache
from itertools import combinations
if not __debug__: raise SystemExit("Run with assertions enabled.")

def edge(uv): return ''.join(sorted(uv))
def edges(group):
    return frozenset(edge(uv) for uv in combinations(group,2)) - (
        {edge(group[2:])} if len(group)==4 else set())
def pair():
    return (['raA','rbB','rcC','rdD','rhH','riI','AxuX','CvxX','BywY','DzyY'],
        ['ru','rv','rw','rz','aC','bD','ah','bi','ch','ci','dh','di','Hi','Ih'])

def enumerate_graph(groups,exterior):
    vertices=sorted(set(''.join(groups+exterior)))
    E=frozenset().union(*(edges(g) for g in groups),map(edge,exterior))
    assert sum(len(edges(g)) for g in groups)+len(exterior)==len(E)
    T={''.join(t):edges(t) for t in combinations(vertices,3) if edges(t)<=E}
    B={}
    for t,u in combinations(T,2):
        if T[t]&T[u]:
            g=''.join(sorted(set(t)&set(u)))+''.join(sorted(set(t)^set(u)))
            B[g]=T[t]|T[u]
            assert B[g]==edges(g)
    return vertices,E,T,B

def exact(groups,exterior,detail=True):
    V,E,T,B=enumerate_graph(groups,exterior)
    # Enumerate all disjoint sets of triangle or book supports.
    # State is a bit set of groups that remain feasible. Branching at
    # edge e either leaves it unused or chooses exactly one group at e.
    # The second returned optimum uses only singles (the packing number).
    G=list(T)+list(B)
    support=T|B
    incidence={e:sum(1<<i for i,g in enumerate(G) if e in support[g]) for e in E}
    incident=list(incidence.values())
    conflicts=[sum(1<<i for i,h in enumerate(G) if support[h]&support[g]) for g in G]
    def component(mask):
        found=0
        queue=mask&-mask
        while queue:
            bit=queue&-queue;found|=bit
            queue=(queue|conflicts[bit.bit_length()-1])&mask&~found
        return found
    @lru_cache(None)
    def best(mask):
        if mask==0:return (0,0)
        part=component(mask)
        if part!=mask:
            s,p=best(part);x,y=best(mask^part)
            return s+x,p+y
        options=max((m&mask for m in incident),key=int.bit_count)
        ans=best(mask^options)
        while options:
            bit=options&-options;options-=bit;i=bit.bit_length()-1
            s,p=best(mask&~conflicts[i])
            ans=max(ans,(len(G[i])+s,p-1))
        return ans
    # Minimum transversal of triangles by branching on one triangle.
    @lru_cache(None)
    def cover(mask):
        if not mask:return 0
        part=component(mask)
        if part!=mask:return cover(part)+cover(mask^part)
        g=G[(mask&-mask).bit_length()-1]
        return 1+min(cover(mask&~incidence[e]) for e in support[g])
    tri=(1<<len(T))-1
    all_groups=(1<<len(G))-1
    assert component(tri)==tri
    C,negative_p=best(all_groups)
    n,_=best(tri)
    t=cover(tri)
    assert n%3==0
    if detail:
        print('vertices edges triangles books',len(V),len(E),len(T),len(B))
        print('score, p, nu, tau',C,-negative_p,n//3,t)
    return C,-negative_p,n//3,t

def outcome(groups,red):
    V,E,T,B=enumerate_graph(groups,red)
    reds=set(map(edge,red))
    books=[g for g in groups if len(g)==4]
    singles=[g for g in groups if len(g)==3]
    released={edge(g[:2]) for g in books if edge(g[2:]) in E}
    assert all(edge(g[2:]) not in reds for g in books)
    assert all(any(edge(e)==edge(g[2:]) and edge(e)!=edge(h[:2])
                   for h in books for e in edges(h))
               for g in books if edge(g[2:]) in E)
    compulsory={edge(g[:2]) for g in books}-released
    single_edges=set().union(*(edges(g)for g in singles))
    spokes=E-reds-single_edges-released-compulsory
    def contacts(e,full):
        blue=single_edges|spokes|(released if full else set())
        return {t for t,es in T.items() if edge(e) in es and len(es&blue)==2
                and len(es&reds)==1}
    assert len(singles)==6 and released=={edge('Cv'),edge('Dz')}
    for x,X in zip('abcdhi','ABCDHI'):
        f,g,h='r'+x,'r'+X,x+X
        assert len(contacts(f,False))>=2
        assert not contacts(h,True)
        assert len(contacts(g,False))==1
        assert len(contacts(g,True))==1+int(x in 'cd')
        if x in 'ab':
            i='u' if x=='a' else 'w'
            assert edge(X+i) in spokes
            assert all(not (T[t]&(spokes|released|{edge('r'+i)})) for t in contacts(f,True))
        if x in 'cd':
            j='v' if x=='c' else 'z'
            assert edge(X+j) in released
            assert all(edge('r'+j) not in T[t] for t in contacts(f,True))
    # r gets bit zero. The selected pages are Axu and Byw.
    ones=set('abCDvz')
    def cross(e): return len(set(e)&ones)==1
    baseline=compulsory|{e for e in E-reds if not cross(e)}
    # Long demands other than ra and rb do not cross. The only two
    # active contacts are the requests at rC and rD. Both J's are inactive.
    active={t for t,es in T.items() if not es&baseline}
    print('unpaid after the two long omissions',sorted(active))
    assert active=={'Car','Dbr'} and not T['Car']&T['Dbr']
    assert not any(not es&(baseline|{edge('ra'),edge('rb')}) for es in T.values())
    return active

if __name__=='__main__':
    assert exact(*pair())==(34,10,10,12)
    outcome(*pair())
    print('PASS')
