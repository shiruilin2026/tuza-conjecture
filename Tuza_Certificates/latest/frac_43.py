"""Arithmetic and elementary event checks for frac_priority43 and frac_weak43."""
from fractions import Fraction as F
from itertools import product
if not __debug__:
    raise SystemExit("Assertions must be enabled")
q=F(4,3)
def r(j):return F(1,j)
def g(h):return F(h,4)-(1-r(2**h))/2
def check(label,profit):
    print(label,profit,'slack',profit-q)
    assert profit>=q
alpha,beta=F(9,20),F(3,40)
assert q*beta==r(10)
for i in range(7):
    income=F(3,10)-F(i,40)+r(5*2**i)
    assert income>=alpha-i*beta
assert alpha-6*beta==0
check('U',4*r(8)+q*(r(4)+alpha-beta))
check('C',q)
b0=q-4*r(16)-q*(r(2)+alpha-2*beta)
b1=q-4*r(16)-q*(r(2)+alpha-3*beta)
assert b0==r(60) and b1==F(7,60)
assert r(8)>=b1 and r(16)>=b0 and r(10)>=b0/2
check('group at h=8',1+q/2-(4+q)/16)
for h in range(1,8):
    pair=0
    if h in (2,4):
        assert g(h)>=beta*(h//2)
        pair=r(32)
    if h>=5: pair=F(h,8)-(1-r(2**h))/2
    print('equal reds',h,g(h),pair)
    assert q*g(h)+4*pair>=2*beta*q*(h*h//4)
# Conditional on a fixed bit at one endpoint, simultaneous activations
# have the following probabilities. Additional tips prescribe one bit
# each; the same consistent bit test is allowed on both sides.
for coincident in (False,True):
    count=0
    for a,x,z,t,u in product((0,1),repeat=5):
        count+=bool(a==0 and x and z and t and (u or coincident))
    assert F(count,32)>=r(32)
count=0
for v,z,t,e in product((0,1),repeat=4):
    count+=bool(v and z and t!=e)
assert F(count,16)==r(8)
count=0
for w,v,z,t,e in product((0,1),repeat=5):
    count+=bool(w==0 and v and z and t and e)
assert F(count,32)==r(32)
assert 2*r(32)==r(16) and 2*r(8)==r(4)
assert 2*r(8)>=q/8 and 2*(F(7,16)-r(4))>=q/8
# k=2, V
base=4*F(5,64)+q*F(3,8)
assert base==F(13,16)
check('V2, both f plain',base+q*F(3,8)+r(4))
check('V2, j<=3',4*F(3,32)+q*F(3,8)+r(4)+2*r(8))
for u,v in product((1,2),(0,1)):
    gain=2*(F(2)**(u-5)-r(32))+F(2-u,6)+F(v,4)+F(1-v,3)+F(2)**(u+v-5)
    check('V2, j=4, full grants {},{}'.format(u,v),base+gain)
# X
base=4*F(3,32)+q*F(3,8)
check('X, both grants plain',base+q*F(3,8))
check('X, some full',base+4*F(3,32)+min(4*F(3,32),q*r(8)))
# Three nonempty
check('Two distinct or paired growth',4*r(4)+q*r(4))
check('Pair, both permissions plain',4*r(8)+q*(r(4)+F(3,8)))
check('Pair, a full permission',4*r(4)+q*r(4))
check('Spoke, third length one',4*r(4)+q*F(3,8))
check('Spoke, third length two',4*F(3,16)+q*r(4)+2*r(6))
print("PASS")
