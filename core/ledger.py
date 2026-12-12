"""Independent ledger. Structural eligibility is proved in the papers.
All operations use rational numbers or integers. The finite cut-offs below
are justified by the affine tails indicated at each test.
"""
from fractions import Fraction as F
from math import comb
from itertools import product
if not __debug__: raise SystemExit('Run with assertions enabled')
W=F(4,3)
def pos(z):return max(z,0)
# Section 14. Substitute a slack variable for the unmatched-slot bound.
# Here 2*B0 = 2*p0+2*m+D+z-a with a nonnegative. The residual is linear.
def gap(a,p0,m,D,z,B1,M):
    B0=F(2*p0+2*m+D+z-a,2)
    value=(B1-2*B0)/120+F(D+z+M,10)+F(m+p0,16)
    demand=(B0+B1+4*(M+m)+2*D)/120
    return 240*(value-demand)
coeff=[gap(*(int(i==j) for j in range(7))) for i in range(7)]
assert min(coeff)>=0 and coeff==[3,9,1,17,21,0,16]
print('Section 14. Coefficients after eliminating B0:',*coeff)
# Every charge per unit R is maximized on a vertex of the simplex.
# F at most 2R+8S. Slacks are 1/60,1/768,1/100.
corners=[]
for S,Q,T in ((0,0,0),(60,0,0),(0,768,0),(0,0,100)):
    fans=2+8*S
    members=S+fans+Q+T
    total=1+W*S+F(2,3)*fans+F(3,4)*Q+4*T
    corners.append((members,total))
assert max(a for a,b in corners)==770
assert max(b for a,b in corners)==F(1735,3)
# Lower price per P3 and X, with P2 dominating P3. Raw surplus first.
def orient(rows,shared):
    m=len(rows)-1
    return sum(comb(shared,j)*rows[m-shared+j] for j in range(shared+1))/2**shared
P=[F(0),F(1,6),F(1)]
X=[F(0),F(1,2)]
assert [orient(P,m) for m in range(3)]==[1,F(7,12),F(1,3)]
assert min(orient(P,m)-F(2-m,6) for m in range(3))==F(1,3)
assert min(orient(X,m)-F(1-m,6) for m in range(2))==F(1,4)
# Y costs are affine from j=3 on. Test the kink and slopes separately.
for j in range(5):
    gain=F(1,2**j) if j<3 else F(j-2,3)
    assert 12*gain>=1+j and 3*F(2-j,3)<=2*gain
assert 12*F(1,3)>1 and -1<2*F(1,3)
assert sum(F(comb(4,h),64*(1+h)) for h in range(5))==F(31,320)
# Set L'=1, then P/3+X/4<=1. Sum the three constraints at each corner.
def singles(p,x):
    y=12*(1+p/2)+x
    z=12*(1+F(2,3)*(1+p/2)-p/3-x/4)
    return p+x+y+z
assert max(singles(F(p),F(x)) for p,x in ((0,0),(3,0),(0,4)))==53
s0=800+600*53
assert s0==32600 and F(3,10)+F(11,5)*(s0+F(4,6))<=72000
assert F(3,22*72000)==F(1,528000)
print('Original s/R',s0,'and rounded n/R 72000 recovered')
# Two strengthened Y rules. j>=4 needs no positive-part contribution.
# k>=2,l>=4 give vanishing positive part and only increase the credit.
for h,charge in [(9,F(1,3)),(8,F(3,8))]:
    equal=[]
    for j,k,l in product(range(5),range(3),range(5)):
        credit=pos(1-F(j+2*k+l,4))+F(pos(j-2),3)+charge*k+F(l,4)
        assert credit>=F(1+j,h)
        if credit==F(1+j,h):equal.append((j,k,l))
    assert F(1,3)>F(1,h)
    assert min(orient(P,i)-max(charge,F(1,6)+F(1,h))*(2-i) for i in range(3))>=F(1,h)
    assert min(F(1,2)+F(1,12)-charge,F(1,2),F(7+1,24))>=F(1,h)
    assert F(1,2)-F(1,4)>=F(2,h)
    print('retained surplus 1/'+str(h),'Y equality at',equal)
# The compensation is available only for the X1 additional designation.
assert F(1,2)-F(1,6)<F(3,8)
assert F(1,2)+F(1,3)-F(1,4)>=F(3,8)
assert F(1,4)-(F(1,8)-F(1,3)+F(1,4))>=F(1,8)
# Priority transfers. After j=3 the dropped exponential suffices.
for j in range(1,4):
    p=F(1,2**j)
    assert W*(1-p)*F(3,8)-F(5*j,24)<=F(1,24)
    assert W*(F(9,20)-p/2)-F(5*j,24)<=F(7,120)
assert W*F(9,20)-F(15,24)<0
assert F(7,120)-F(1,24)==F(1,60) and 8*F(1,60)<=56*F(1,15)
# Exceptional average rows, using Q's aggregate zero-z intercept.
pairs=[(F(1,3),W),(F(1,8),F(1,4)),(F(1,48),F(1,48)),
       (F(1,96),-F(1,18)),(F(1,64),-F(1,64)),(F(1,48),0),
       (F(1,6),F(2,3)),(F(1,8),F(2,3)),(F(1,48),0),
       (F(1,24),F(1,6)),(F(1,24),0),(F(1,24),0),
       (F(1,16),F(13,48)),(F(1,20),F(1,6)),(F(1,6),F(2,3)),(F(1,12),F(4,9))]
assert max((1+8*v)/u for u,v in pairs)==56
assert F(5,6)>F(3,4)
for i,mx in [(0,F(1,6)),(1,F(1,8))]:
    phi=(1-F(1,2**(i+1)))/(i+1)
    assert max(min(F(m,24),2*phi-F(5*m,24)) for m in range(7))==mx
    assert 2*phi-F(5*6,24)<0
# General coefficient conversion from s<=a R0, without using fractions
# of a booking cost when d=0. d,r both have nonpositive coefficients.
for a,delta in [(789,F(5,63657)),(198,F(5,15983)),(96,F(1,1551)),(69,F(5,5577)),(64,F(15,15521))]:
    assert 6*a-4>=0 and 2*a>=0
    N=F(3+22*a,10)
    assert delta==F(3,22)/N
    out=F(27,11)-delta
    print('s/R0 <=',a,'n/R <=',N,'coefficient',out,'improvement',delta)
assert out==F(3462,1411)
print('PASS')
