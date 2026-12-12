"""Final Section 14. All checks are conditional on the incidence and exchange lemmas.
The calculations below use the actual simultaneous rules and no floating point.
Unbounded affine tails are checked by comparing slopes.
"""
from fractions import Fraction as F
from math import comb
from itertools import product
if not __debug__: raise SystemExit("Enable assertions")
w=F(4,3)
# U and B. Variables B0,B1,z,D0,M,m,p0 in that order.
def summation(values):
    B0,B1,z,D0,M,m,p0=values
    J=F(B1,120)-F(B0,60)+F(z+D0+M,10)+F(m+p0,16)
    lower=F(B0+B1+4*M+4*m+2*D0,120)
    return 240*(J-lower)-(3*(2*p0+2*m+D0+z-2*B0)+21*z+17*D0+16*M+m+9*p0)
# A linear identity holds on the whole space if it holds on a basis.
for i in range(7):
    assert summation([int(j==i) for j in range(7)])==0
assert min(F(1,120),w/(80*7),F(1,768),F(1,27),F(1,60))==F(1,768)
assert min(F(1,x) for x in [20,16,96,48,24,64,24,100])>=F(1,100)
# E costs. The class sizes S,Q,T have respective first-pass slacks 1/60,1/768,1/100;
# F_mixed <= 2R+8S is proved by a separate comparison.
mixed=w-(4+w)/8
priority=w-4*F(1,16)-w/4
other=w+(4+w)/2
assert (mixed,priority,other)==(F(2,3),F(3,4),4)
E=2+max(9*60,768,100)
allowance=1+2*mixed+max((w+8*mixed)*60,priority*768,other*100)
assert E==770<=800 and allowance==F(1735,3)<=600
print("E/R <=",E,"total allowance per R <=",allowance)
# Comparison 1. Independently orient shared designations.
prices={'P2':[4*F(1,8)+w*F(5,8),4*F(1,4)+w*F(3,8),4*F(1,2)+w*F(3,8)],
        'P3':[4*F(1,8)+w*F(5,8),4*F(1,4)+w*F(3,8),4*F(1,2)+w*F(1,4)],
        'X':[w,w+4*F(1,8)]}
for typ,row in prices.items():
    n=len(row)-1
    for shared in range(n+1):
        unshared=n-shared
        # A D transfer of 1/6 is possible only on an unshared designation.
        expected=sum((row[sum(bits)+unshared]-w-F(unshared,6))/2**shared
                     for bits in product([0,1],repeat=shared))
        floor=([F(1,3),F(1,4)] if typ=='X' else [F(2,3),F(5,12),F(1,3)])[shared]
        assert expected>=floor
        print(typ,shared,'shared, post-transfer mean surplus',expected)
# Comparison 2. With no permissions at the P classes the deficit is at most 1/2.
assert min(4*F(1,8)+w*F(x,8) for x in [2,3])==w-F(1,2)
for j in range(4):
    h=F(1,2**j) if j<=2 else F(j-2,3)
    assert h>=F(j+1,12) and F(2-j,3)<=2*h/3
assert F(1,3)>F(1,12) and -F(1,3)<F(2,9) # j>=3
# Comparison 3. K_b priorities, paired charges, and Z half-selection.
assert sum(F(comb(4,i),4*16*(i+1)) for i in range(5))==F(31,320)>F(1,16)
assert w*F(1,16)==w*(F(1,2)-F(3,8))/2==w*F(1,8)/2==F(1,12)
# Coefficients in L',P,X. Third recovers the first comparison's surplus.
third=(12*(1+F(2,3)),12*(F(2,3)/2-F(1,3)),-12*F(1,4))
assert third==(20,0,-3)
total=tuple(sum(a) for a in zip((0,1,1),(12,6,1),third))
assert total==(32,7,-1)
# P<=3 L', X>=0.
m=total[0]+3*total[1]
assert m==53
s=800+600*m
n=F(3,10)+F(11,5)*(s+F(4,6))
assert s==32600 and n<=72000
gain=F(3,22*72000)
c=F(27,11)-gain
assert gain==F(1,528000)
assert 11*c==27-F(1,48000)
assert F(13,5)-c==F(8,55)+gain and F(8,3)-c==F(7,33)+gain
assert 13-5*c==F(8,11)+5*gain
print("s/R <=",s,"n/R <=",n,"<= 72000")
print("final coefficient",c,"gain over 27/11",gain,"13-5c",13-5*c)
print("PASS")

