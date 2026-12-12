"""Independent finite checks for the priority estimate.

Run with Python 3, no external packages. The universal proofs are in
giant.tex. This program checks the finite arithmetic, event probabilities
and edge sets in named exchange rows under the distinctness assumptions
in the paper. It does not establish the structural case analysis.
"""
from fractions import Fraction as Q
from itertools import combinations, product

if not __debug__:
    raise SystemExit('Run without -O to enable the checks')

F, P, target = Q(4), Q(4, 3), Q(4, 3)
heads, a, b = Q(1, 2), Q(9, 20), Q(3, 40)
charge = P*b
assert charge == Q(1,10)
half, quarter = Q(1,2), Q(1,4)

def verify(label, actual, expected):
    assert actual >= expected, (label, actual, expected)
    print(label, actual, '>=', expected, 'slack', actual-expected)

def contact(x,y,t):
    # Single edge xy, red xt, other blue edge yt.
    return x==t!=y

def prob(names, event):
    assert len(names)==len(set(names))
    vals = product([0,1], repeat=len(names))
    return Q(sum(bool(event(**dict(zip(names,row)))) for row in vals),
             2**len(names))

def edge(u,v):
    return ''.join(sorted((u,v)))

def support(*groups):
    edges=set()
    for group in groups:
        # A book is encoded by the two base endpoints, then its tips.
        assert len(group)==len(set(group)) in (3,4)
        add = {edge(x,y) for x,y in combinations(group,2)
               if x in group[:2] or y in group[:2]}
        assert len(add)==(3 if len(group)==3 else 5)
        assert edges.isdisjoint(add), ('overlap',groups,edges&add)
        edges.update(add)
    return edges

def exchange(name, old, new, extras, gain, must_free=()):
    old_edges=support(*old)
    new_edges=support(*new)
    extra_edges={edge(*e) for e in extras}
    assert new_edges-old_edges == extra_edges
    assert support(*new).isdisjoint({edge(*e) for e in must_free})
    assert sum(map(len,new))-sum(map(len,old)) == gain
    print('checked exchange',name,sorted(extra_edges),'score change',gain)

# Paired-opposite substitution. Both bases left available for insertions.
exchange('common endpoint',('sdax','seby','abxy'),
         ('dax','eby','say','sbx'),(),0,('sd','se'))
# Here vd and vz are the spokes on the single page dropped at P.
# The other page dzy is retained. The cost at the target of uz is separate.
exchange('different reds',('ruv','rwz','dzvy'),
         ('uwrz','rvz','uvd','dzy'),('uw','uz','ud'),3)
# Nine-vertex substitutions exclude a mixed edge through g.
for book,row in (('zatb',('ruw','rzt','atv','abz','evbr')),
                 ('tazb',('ruw','rzt','abe','erv','tvab'))):
    exchange('mixed '+book,('ruv','rwz',book,'veab'),row,
             ('uw','rt','re','vt'),2)

for label,full,plain,needed in (
    ('B',Q(1,16),half,Q(5,16)), ('C',0,half,half),
    ('U',Q(1,8),quarter,Q(3,8))):
    assert F*full+P*(plain+needed)==target
print('reference savings checked')

def grouped(j):
    return (1-Q(1,2**j))/2

verify('large class, j>=8',F*(quarter-Q(1,16))+P*(half-Q(1,16)),target)
# Conditional on A inactive but W active the separate payment costs 1/8.
extra = prob('abcu',lambda a,b,c,u: contact(a,b,u) and not contact(a,c,u))
assert extra == Q(1,8)
for k in (1,2):
    saving=F*heads*(grouped(k+1)-quarter)
    verify('all marks, k='+str(k),saving,P*extra)

# Independence bound. For d >= 4, 3(d+1)-d^2 decreases and the
# affine estimate follows automatically for i >= 3.
for d in range(5):
    assert 3*(d+1)-d*d <= 5
for i in range(4):
    deg=Q(i,2)
    lower=half*(Q(3,5)-deg/10+Q(2,5)*Q(1,2**i))
    verify('incidences '+str(i), lower,a-b*i)
assert Q(3,10)-Q(3,40)==a-3*b and b>Q(1,40)

# A-red pair. Encode which endpoint has the extra red at each J.
# For coincident tips only compatible choices occur, as in giant.tex.
for same_side,shared_tip in product((False,True),repeat=2):
    for red1,red2 in product((False,True),repeat=2):
        if shared_tip and red1!=red2:
            continue
        def pair_event(a,b,x,z,t,d):
            r=a if same_side else b
            e=t if shared_tip else d
            return (contact(a,x,b) and contact(r,z,b if same_side else a)
                    and not (contact(a,x,t) if red1 else contact(x,a,t))
                    and not (contact(r,z,e) if red2 else contact(z,r,e)))
        val=prob('abxztd',pair_event)
        assert val==(Q(1,16) if shared_tip else Q(1,32))
print('equal-red bit events checked')
for j in range(1,8):
    plain=Q(j,4)-grouped(j)
    full=0
    if j in (2,4):
        verify('only exceptional, j='+str(j),P*plain,charge*(j//2))
        full=Q(1,32)
    elif j>=5:
        full=Q(j,8)-grouped(j)
    verify('grouping, j='+str(j), P*plain+F*full,2*charge*(j*j//4))

# Both demands meet r, simultaneous sole option on the same tip.
def matched(r,v,z,t,e):
    A=contact(r,v,t),contact(r,v,e)
    B=contact(r,z,t),contact(r,z,e)
    return sum(A)==1 and A==B
on=prob('rvzte',matched)
assert on==Q(1,8)
for red1,red2 in product((False,True),repeat=2):
    def off(u,v,w,z,t,e):
        return (contact(u,v,w) and contact(w,z,u)
                and not (contact(u,v,t) if red1 else contact(v,u,t))
                and not (contact(w,z,e) if red2 else contact(z,w,e)))
    fee=prob('uvwzte',off)
    assert fee==Q(1,32)
print('option merger events checked')
gain1=F*heads*on/2
gain0=F*heads*fee
assert gain1==Q(1,8) and gain0==Q(1,16)

# Summation over symbolic counts, encoded as vectors of coefficients
# for an exact Farkas certificate. Only linear combinations are needed.
names='U B0 B1 p p0 m h l a z D'.split()
def form(**kwargs):
    assert set(kwargs)<=set(names)
    return tuple(Q(kwargs.get(k,0)) for k in names)
def combine(*terms):
    return tuple(sum(c*vec[i] for c,vec in terms) for i in range(len(names)))
# z=2(B0+B1)-2p-m-h. In the first case D=0 and m+l+a<=U.
# In the second D=h-m and h+l+a<=U. In either case deduce
# B1+2p+2m+h+l+a <= U+2B0+3B1-z-D.
balance=form(B0=2,B1=2,p=-2,m=-1,h=-1,z=-1)
incidences=form(B1=1,p=2,m=2,h=1,l=1,a=1)
bound=form(U=1,B0=2,B1=3,z=-1,D=-1)
for case in [0,1]:
    gap=form(U=1,m=case-1,h=-case,l=-1,a=-1)
    choice=form(h=case,m=-case,D=-1)
    assert combine((1,balance),(1,gap),(1,choice),(1,incidences))==bound
# Weighted deficit = required - affine savings + incidence charges
deficit=combine((P,form(U=Q(3,8)-a,B0=Q(5,16)-a,B1=Q(5,16)-a)),
                (charge,bound))
assert deficit==form(B0=Q(1,60),B1=Q(7,60),z=-charge,D=-charge)
gains=form(B1=gain1,p0=gain0,m=gain0)
# 2B0 <= 2p0+2m+D+z; all counts nonnegative.
gap=form(p0=2,m=2,D=1,z=1,B0=-2)
remaining=combine((1,gains),(-1,deficit),(-Q(1,120),gap))
assert all(v>=0 for v in remaining)
print('nonnegative remainder after subtracting (2p0+2m+D+z-2B0)/120')
print(', '.join(k+' * '+str(v) for k,v in zip(names,remaining) if v))
print('PASS')
