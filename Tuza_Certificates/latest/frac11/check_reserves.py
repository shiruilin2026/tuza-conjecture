"""Local finite checks for v11 regular choices with empty basic demands.

No external packages. Intended for the verification report. Exhausts
geometric candidate-tip and mark placements for three local witness
selection steps under explicit necessary conditions. This does not test
global realizability, optimality of a packing, or the universal theorem.
In particular, any graph satisfying the hypotheses maps into these
coarse data, but many accepted input patterns need not come from graphs.
"""
from itertools import combinations, product
from functools import lru_cache
from collections import Counter

if not __debug__:
    raise SystemExit('Run with assertions enabled')

# Single and spoke incidences may be treated together ('B'). A contact
# record consists of a red edge (Mark or Exterior), one blue demand
# and a partner edge of type B or base ('P'). Blocks are assigned later.
def e(a,b):
    assert a!=b
    return min(a,b)+max(a,b)

def pairs(vertices):
    return tuple(e(a,b) for a,b in combinations(vertices,2))

def contact(demand,tip,red,second=False,partner='B'):
    a,b=demand
    if second:
        a,b=b,a
    return ((e(a,b),'B'),(e(a,tip),red),(e(b,tip),partner))

def record_edges(rec):
    return frozenset(a for a,_ in rec)

def red(rec):
    return rec[1][0]

def merge(records):
    D={}
    for rec in records:
        for edge,what in rec:
            if D.setdefault(edge,what)!=what:
                return None
    return D

def fixed_edges(s,t,extra=()):
    S={a:'B' for a in pairs(s)+pairs(t)}
    for edge,typ in extra:
        assert S.setdefault(edge,typ)==typ
    return tuple(S.items())

# Anonymous tips are canonical in order of their first appearance.
def choices(pools,previous=''):
    if not pools:
        yield previous
        return
    anon=tuple(chr(65+i) for i in range(len(set(previous)&set('ABCD'))+1))
    for t in (*pools[0],*anon):
        if len(previous)%2 and previous[-1]==t:
            continue
        yield from choices(pools[1:],previous+t)

# All partitions of the set of marked edges.
@lru_cache(None)
def partitions(n):
    if n==0: return ((),)
    return tuple(p+(x,) for p in partitions(n-1)
                 for x in range(max(p,default=-1)+2))

def valid(D,h):
    """No B with two loose edges. No loose/B on an unused edge."""
    blue=[x for x,c in D.items() if c=='B']
    loose=[x for x,c in D.items() if c in 'EML']
    for x,y in combinations(loose,2):
        if x[0] not in y and x[1] not in y:
            continue
        r=next(a for a in x if a not in y)
        s=next(a for a in y if a not in x)
        if D.get(e(r,s))=='B':
            return False
    for edge in h:
        a,b=edge
        for x in loose:
            if a in x and D.get(e(b,next(c for c in x if c!=a)))=='B':
                return False
            if b in x and D.get(e(a,next(c for c in x if c!=b)))=='B':
                return False
    return True

def block_profiles(D,unused,preclude,different):
    """Color every prescribed mark by its block.

    Distinct blocks have disjoint edges. Every pair on mandatory vertices
    of a block must itself be a block edge (possibly an input). Loose and
    ordinary edges have disjoint roles. Different choices in one R short
    list have different blocks, as do the three transversal marks at T.
    """
    if not valid(D,unused): return
    rows=[x for x,t in D.items() if t=='M']
    pairs_distinct=[(x,y) for group in different for x,y in combinations(group,2)
                    if D[x]==D[y]=='M']
    for p in partitions(len(rows)):
        ids=dict(zip(rows,p))
        if any(ids[x]==ids[y] for x,y in pairs_distinct):
            continue
        blocks=[set() for i in range(max(p,default=-1)+1)]
        for edge,i in ids.items():
            blocks[i].update(edge)
        if any(len(b)>4 for b in blocks):
            continue
        if any(len(x&y)>=2 for x,y in combinations(blocks,2)):
            continue
        D2=D.copy()
        if any(D2.setdefault(x,'L') not in 'ML' for b in blocks for x in pairs(b)):
            continue
        if any(D2.get(x) in ('M','L','E') for x in preclude):
            continue
        if valid(D2,unused):
            yield ids

def actual_candidates(demand,tips,pattern):
    # BB = two basic choices. BM = basic and marked reserve.
    # MM = two marked reserves from distinct inputless blocks.
    for a,b in product((False,True),repeat=2):
        yield (contact(demand,tips[0],pattern[0],a),
               contact(demand,tips[1],pattern[1],b))

def works(marked,core,mandatory,chosen):
    # Every edge of a chosen extra witness except its demand must avoid
    # all edges in the two affected singles. This ensures any single
    # partner lies outside. The red edges requested must be in different
    # blocks. Common partners outside the singles need their own exchange.
    already=set()
    blocks=set()
    for rec in mandatory+chosen:
        edges=record_edges(rec)
        if not already.isdisjoint(edges): return False
        already.update(edges)
        if red(rec) in marked:
            j=marked[red(rec)]
            if j in blocks: return False
            blocks.add(j)
    for rec in chosen:
        if any(edge in core for edge,t in rec[1:]): return False
    return True

def indep():
    """The two other demands after a shared contact at ru,rw."""
    core=fixed_edges('ruv','rwz')
    singles=dict(core)
    stat=Counter()
    for gs,gt in product(('rv','uv'),('rz','wz')):
        unused=(e(*('rv' if gs=='uv' else 'uv')),e(*('rz' if gt=='wz' else 'wz')))
        # If rvz is a second shared witness, another exchange was used.
        preclude=('vz',) if gs=='rv' and gt=='rz' else ()
        for ws in 'EM':
            W=contact('ru','w',ws,True)
            for ps,pt in product(('EE','EM','MM'),repeat=2):
                for tips in choices(('wz','wz','uv','uv')):
                    for S in actual_candidates(gs,tips[:2],ps):
                        for T in actual_candidates(gt,tips[2:],pt):
                            D=merge((core,W)+S+T)
                            if D is None: continue
                            separate=[tuple(map(red,group)) for group in (S,T)]
                            for block in block_profiles(D,unused,preclude,separate):
                                if not any(works(block,singles,(W,),(A,B))
                                           for A in S for B in T):
                                    raise AssertionError((W,S,T,block))
                                stat[tuple(sorted([ps,pt]))]+=1
    return stat

def dominate():
    """One regular demand against W and the spoke witness xzd."""
    stat=Counter()
    for (r,c),g in product((('y','z'),('z','y')),('front','back')):
        demand=r+'v' if g=='front' else 'uv'
        h='uv' if g=='front' else r+'v'
        core=fixed_edges('xyz',r+'uv')
        singles=dict(core)
        unused=('xy',e(*h))
        # If xvz is a second shared witness, use the other exchange.
        preclude=(e('x','v'),) if r=='z' and g=='front' else ()
        for wcolor in 'EM':
            W=contact(r+c,'u',wcolor,True)
            A=contact('xz','d','E',True)
            for profile in ('EE','EM','MM'):
                for tips in choices(('x'+c+'d',)*2):
                    for Z in actual_candidates(demand,tips,profile):
                        D=merge((core,W,A)+Z)
                        if D is None: continue
                        for block in block_profiles(D,unused,preclude,[tuple(map(red,Z))]):
                            assert any(works(block,singles,(W,A),(V,)) for V in Z), (W,A,Z,block)
                            stat[g,profile]+=1
    return stat

def guard():
    """One witness at S and one base contact from the pair at T."""
    stat=Counter()
    core=fixed_edges('uvx','uwy')
    singles=dict(core)
    for g in ('ux','vx'):
        unused=(e(*('ux' if g=='vx' else 'vx')),)
        preclude=(e('x','y'),) if g=='ux' else ()
        for (i,j),(r,b) in product((('u','w'),('u','y'),('y','w')),
                                  (('r','b'),('x','b'),('r','x'))):
            for cw,cy,cz in product('EM',repeat=3):
                W=contact('uv','w',cw,True)
                Y=contact('uy',r,cy,i=='u','P')
                Z=contact('wy',b,cz,j=='w','P')
                if merge((core,W,Y,Z)) is None: continue
                allowed=tuple(set('wy'+r+b)-set('uvx'))
                for profile in ('EE','EM','MM'):
                    for tips in choices((allowed,)*2):
                        for S in actual_candidates(g,tips,profile):
                            D=merge((core,W,Y,Z)+S)
                            if D is None: continue
                            separate=[tuple(map(red,S)),tuple(map(red,(W,Y,Z)))]
                            for block in block_profiles(D,unused,preclude,separate):
                                if not any(works(block,singles,(W,L),(A,)) for L in (Y,Z) for A in S):
                                    raise AssertionError((W,Y,Z,S,block))
                                stat[g,profile]+=1
    return stat

def supports(*groups):
    edges=set()
    for group in groups:
        assert len(group)==len(set(group)) in (3,4)
        subset=set(pairs(group))
        if len(group)==4: subset.remove(e(group[2],group[3]))
        assert edges.isdisjoint(subset)
        edges.update(subset)
    return edges

def substitution(old,new,loose,gain):
    assert supports(*new)-supports(*old)=={e(*a) for a in loose}
    assert sum(map(len,new))-sum(map(len,old))==gain

def exchange_tables():
    # Guard first claim. Either orientation of the first target works.
    for T in ('xtck','ctxk'):
        substitution(('uvx','uwy','yrxc','wbtk',T),
                     ('uvw','bwy','cry','ctx','ktbw','uxry'),
                     ('vw','ur','yb'),2)
    for T,new in (('axct',('acr','bwy','ruy','uvw','uxac','txby')),
                  ('atcx',('act','aux','bwy','uvw','txby','rucy'))):
        substitution(('uvx','uwy','urac','ybxt',T),new,
                     ('vw','yr','wb'),2)
    # Base rigidity. The separate spoke xd costs at most one point.
    for source,T,new,rededge in (
        ('xrpq','pdqy',('dpy','dqx','rpq','xzry'),'zr'),
        ('zrpq','pdqy',('dxy','rxz','pyz','pqdr'),'xr'),
        ('xrpq','pyqd',('rpq','rxz','qxy','dpxy'),'zr'),
        ('zrpq','pyqd',('dxy','rpq','rxz','yzpq'),'xr')):
        substitution(('xyz',source,T),new,(rededge,'xd'),2)
    print('guard and base-rigidity exchanges passed')

if __name__=='__main__':
    exchange_tables()
    for routine in (indep,dominate,guard):
        ans=routine()
        assert min(ans.values())>0
        print(routine.__name__,sum(ans.values()),dict(sorted(ans.items())),flush=True)
    print('PASS')
