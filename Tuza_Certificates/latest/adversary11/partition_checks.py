"""Independent exact arithmetic audit of the local quotes in v11/partition.
This is a conditional calculation. The hypotheses about lists, grants,
charges and contacts are inputs to these tests, not their conclusions.
"""
from itertools import product
from fractions import Fraction as F
if not __debug__:
    raise SystemExit("Do not run with -O")
q=F(4,3)
def r(d):return F(1,d)
def bits(n):return product((0,1),repeat=n)
def full(name,f,p,plus=0):
    gain=4*f+q*p+plus
    assert gain>=q,(name,gain)
    print(f'{name}: {gain} (margin {gain-q})')
def heads(name,f,p,plus=0): full(name,f/2,p,plus)
# m,0,0
full('000',0,1)
heads('100',F(3,16),F(3,4))
heads('m00 none',r(2),r(2))
full('m00 two exterior classes',r(4),r(2))
heads('m00 one marked class',F(5,8),r(2))
full('200 one exterior option',r(8),F(5,8))
full('m00 one option and few marks',r(8)+r(24),r(2))
full('P and L',r(8),r(2)+r(8))
full('C',0,1)
full('B',r(16),r(2)+F(5,16))
full('U',r(8),r(4)+F(3,8))
# 1,1,0
full('110 h nonempty distinct',F(3,16),r(2))
heads('110 h many equal',r(8),F(5,8),min(4*r(16),q*F(3,8)))
heads('110 h few equal',r(4),F(5,8))
heads('110 i+j<=1',F(3,8),r(2))
heads('110 i=j=1 equal',r(4),F(5,8))
heads('110 i=j=1 distinct',r(4),r(2),min(4*r(16),q/4))
heads('110 i>=2,j=0',r(4),r(2),min(4*r(8),q/4))
heads('110 2,1 plain',F(3,16),F(3,4))
heads('110 2,1 full',F(11,32),r(2))
heads('110 2,2 both full',F(3,8),r(2))
heads('110 2,2 either plain',r(8),r(2),q/4+min(q/4,4*r(32)))
# m,1,0
full('m10 extra h other',r(4),F(3,8))
full('m10 extra h same',r(4),r(4))
full('m10 none',r(4),r(4))
full('m10 D full',r(8),r(4),r(2))
full('m10 D plain with mark',r(8)+r(16),r(2))
full('m10 two additions, f plain',F(5,64),F(3,8)+F(3,8),r(4))
full('m10 two additions, j<=3',F(3,32),F(3,8),2*r(8)+r(4))
for u,v in product((1,2),(0,1)):
    add=2*(2**u*r(32)-r(32))+(2-u)*r(6)+v*r(4)+(1-v)*r(3)+2**(u+v)*r(32)
    assert add>=F(9,16)
    # Check the shared-substitution estimate on heads with three old
    # and two new tips. The one possible repeated old tip can only
    # raise the probability of simultaneous old-tip inactivity.
    for repeated in ('fresh',0,1):
        total=0
        for f,g,t,s,b,c,a in bits(7):
            if repeated in (0,1):a=(b,c)[repeated]
            total+=bool(f and g and t!=s and (u==2 or not c) and (v==1 or not a))
        assert F(total,128)>=2**(u+v)*r(64)
    full(f'm10 two additions j=4,u={u},v={v}',F(5,64),F(3,8),add)
full('m10 at least three, both plain',F(3,32),F(6,8))
full('m10 at least three, one full',F(3,32),F(3,8),F(3,8)+r(6))
# All nonempty or (2,2,0)
full('211 distinct or growing',r(4),r(4))
full('211 pair',r(8),r(4),min(r(2),q*F(3,8)))
full('211 spoke',F(3,16),r(4),2*r(6))
full('220 without growth',r(4),r(4))
full('220 growth full',r(4),F(3,8))
full('220 growth plain',r(8),F(5,8))
# Candidate D cases and receiving singles
full('D pair average',r(8),r(4),(F(3,4)+q/4)/2)
full('D with regular/dispensable charge',r(8),r(2),r(6))
full('D with one regular fan',r(8),r(2),r(4))
full('fan without regular, two D charges',r(2),r(8),-r(3))
full('T with E',r(4),F(3,8),-r(6))
full('T with E and length 3',F(3,16),F(5,8),-r(6))
full('T allowance',r(4),r(2),-r(3))
full('T one cheaper class',F(3,8),r(4),-r(3))
# Direct check of the no-request bound, using 2^-floor(l/2)
# for even l and the rational lower bound 2/3 for 2^(-1/2).
for l in range(1,6):
    lower=r(2**(l//2))*(F(2,3) if l%2 else 1)
    assert 2*(1-lower)-F(l,3)<=r(3)
# Free purchase table for classes P=ad and Q=ce.
for forced in ('free','e=b'):
    trigger=0
    for c,d,e in bits(3):
        a,b=1,0
        if forced=='e=b':e=b
        A_ac=bool(a==d and a!=c)
        A_ab=bool(a==d and a!=b)
        B_ac=bool(c==e and c!=a)
        B_bc=bool(c==e and c!=b)
        oldcost=int(A_ac or A_ab)+int(B_ac or B_bc)
        if d==a and (c==a or c==e==b):
            trigger+=1
            # Taking ab for the P class, or ab, ac for both classes.
            if c==a:
                assert not A_ac and oldcost>=1+int(B_ac or B_bc)
            else:
                assert oldcost==2 and not B_bc
    assert F(trigger,8)>=F(3,8)
print('PASS')
