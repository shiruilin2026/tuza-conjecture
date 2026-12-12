"""Exact checks on the uniform-gap arithmetic. No structural inference.

Run under Python 3 with assertions enabled. Uses only the standard library.
The checks cover the three comparisons in the uniform separation
section, and include the larger recurrence proposed in the earlier draft.
"""
from fractions import Fraction as Q
from itertools import combinations, product
if not __debug__:
    raise SystemExit("Do not disable assertions")
F,P=Q(4),Q(4,3)
def verify(label,value,minimum):
    assert value>=minimum, (label,value,minimum)
    print(label,value,">=",minimum)
def probability(names, event):
    assert len(set(names))==len(names)
    return Q(sum(int(event(**dict(zip(names,b)))) for b in product((0,1),repeat=len(names))),2**len(names))
def contact(x,y,z):
    # Single xy, red xz, partner yz
    return x==z!=y

# Cost of a pair with shared red or shared spoke.
a=probability("xyuv",lambda x,y,u,v: contact(x,u,y) or contact(x,v,y))
b=probability("xyuv",lambda x,y,u,v: contact(x,u,y) and not contact(x,v,y))
c=probability("xyuv",lambda x,y,u,v: contact(u,x,y) or contact(v,x,y))
d=probability("xyuv",lambda x,y,u,v: contact(u,x,y) or contact(v,y,x))
assert a==c==d==Q(3,8) and b==Q(1,8)
# Cost of two lists with identical tips carrying shared reds.
def minpay(a,x,y,u,v):
    return min((a!=x)+(a!=y),(a==u)+(a==v))
m=probability("axyuv",minpay)
assert m==Q(5,8)
# Price is weighted savings from two one-unit correction allowances.
def price(x,y):
    return F*(1-x)+P*(1-y)
half=Q(1,2)
q=Q(1,4)
target=P
for kind,j,expected in (
        ("P2",0,target),("P2",1,Q(3,2)),("P2",2,Q(5,2)),
        ("P3",0,target),("P3",1,Q(3,2)),("P3",2,Q(7,3)),
        ("X0",0,target),("X0",1,Q(11,6)),
        ("X1",0,target),("X1",1,Q(11,6))):
    if kind.startswith("P"):
        full=half+[a,a-b,0][j]
        plain=a if j==0 else m if kind=="P2" else (a+a-b if j==1 else a+a)
        cost=price(full,plain)
    elif kind=="X0":
        cost=price(a+a-j*b,half+q)
    else:
        cost=price(a+a-j*b,a+q)-Q(1,6)
    assert cost==expected
    print(kind,j,"full permissions gives",cost)
    # After paying r charges, the remaining j-r permissions are uncharged.
    # The optional stronger bound pays another 4/6 at a two-full P and
    # 2/6 at a one-full X, as used by the alternative arithmetic.
    for r in range(j+1):
        rem=cost-target-Q(r,6)
        bonus=(Q(4,6) if j==2 else Q(2,6) if j==1 and kind.startswith('X') else 0)
        assert rem >= Q(j-r,6)+bonus
        if j==(2 if kind.startswith("P") else 1):
            assert rem>=Q(1,3)
for full,plain in [(True,False),(False,True),(True,True)]:
    excess=price(half+a-full*b,half+q*(not plain))-target
    assert excess=={(True,False):0,(False,True):-Q(1,6),(True,True):Q(1,3)}[full,plain]
print("all D' charges passed")
assert price(1,0)==price(half+a,a)==price(half+q,half+q)==price(a+a,a+a)==target
# At j>=3, h-(1+j)/12=(j-3)/4>=0 and (2-j)/3<=0.
for j in range(5):
    h=Q(1,2**j) if j<=2 else Q(j-2,3)
    verify("Y surplus j="+str(j),h,Q(1+j,12))
    verify("Y restoration j="+str(j),Q(2,3)*h,Q(2-j,3))
    assert j<=2 or h-Q(1+j,12)==Q(j-3,4)
assert P*b/2==Q(1,12)
assert P*(2*q-a)/2==Q(1,12)
# Average over independent fair crossing tests at average degree four.
# The extension to all degrees follows by convexity of (1-x/2)^i.
i=4
v=Q(1,2)*(1-Q(1,2**(i+1)))/(i+1)
verify("K_b unpaired plain gain",v,Q(1,16))
verify("K_b unpaired weighted gain",P*v,Q(1,12))

# First-pass incidence comparison
# B0 and B1 are the unmatched and matched counts, respectively.
# 2B0<=2p0+2m+D+z, so substitute B0<=p0+m+(D+z)/2 after
# reserving (B0+B1)/120. M/10 is already net.
for b0,b1,m,p0,z,D in ((0,1,0,0,0,0),(1,0,1,0,0,0),
                       (1,0,0,1,0,0),(1,0,0,0,2,0),(1,0,0,0,0,2)):
    slack=-Q(b0+7*b1,60)+Q(z+D,10)+Q(b1,8)+Q(m+p0,16)
    assert slack>=Q(b0+b1,120)
# B+U incl. removed <=9B+4M+2G0+G1
assert max(9*120,4*10,2*1000,60)<=2000
# Dispensable recipients l!=2. To check irrational values square
# the positive required lower bound for 2^(-l/2).
for l in (1,3,4,5):
    low=(2-Q(l,3)-Q(1,3)+Q(1,100))/2
    assert low<=0 or Q(1,2**l)>low**2
assert 2-Q(6,3)<Q(1,3)-Q(1,100)
# Original recurrence before switching to simultaneous comparisons.
e=100000
for factor in (12,6,32,12,60):
    e+=factor*(1+4*e)
verify("staged s coefficient",10**18,e)
# Simultaneous comparisons with fair coins for each shared designation.
set_aside = [(100,target),(802,Q(2,3)),(3000,Q(3,4)),(1000,4)]
assert sum(size for size,loss in set_aside)==4902
assert price(1,1)-target == -set_aside[0][1]
assert price(half+a,half+a)-target == -set_aside[1][1]
assert price(half+Q(7,16),half+q)-target == -set_aside[2][1]
assert price(Q(3,2),Q(3,2))-target == -set_aside[3][1]
L=1+sum(size*loss for size,loss in set_aside)
assert L==6919
verify("allowed weighted loss plus R",7000,L)
for kind,table in (("P2",[0,Q(1,6),Q(7,6)]),("P3",[0,Q(1,6),1]),("X",[0,Q(1,2)])):
    degree=len(table)-1
    for i in range(degree+1):
        unshared=degree-i
        expected=sum(table[unshared+sum(row)] for row in product((0,1),repeat=i))/Q(2**i)-Q(unshared,6)
        verify(kind+" surplus, shared count "+str(i),expected,Q(1,4 if kind=="X" else 3))
# First inequality P_count/3+X_count/4<=1 in units of L'.
for pc,xc in [(3,0),(0,4),(0,0)]:
    assert pc+xc<=4 and pc<=3
    assert 12*(1+Q(pc,2))+xc<=34
    assert 20*(1+Q(pc,2))<=50
assert 4+34+50==88
s=5000+88*7000
n=Q(3,10)+Q(11,5)*(s+Q(4,6))
assert s==621000 and n<1500000
verify("n/R upper bound",1500000,n)
assert Q(3,2)/1500000==Q(1,10**6)
print("gap on t/n",Q(1,11*10**6))
print("PASS")
