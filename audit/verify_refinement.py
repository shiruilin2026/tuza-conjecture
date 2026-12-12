"""Arithmetic and event checks for the uniform separation and its refinement.

Run with a standard Python >= 3.10 interpreter, without -O. No external data.
The hypotheses on lists, permissions and exchanges require mathematical proof.
"""
from fractions import Fraction as F
from itertools import product
from math import comb

if not __debug__:
    raise SystemExit("Enable Python assertions.")
w = F(4,3)
half = F(1,2)

def lists(j):
    return (1-half**j)/2

def weighted_margin(plain, heads, tails=None, transfer=0):
    # Arguments are savings, measured from one correction per single per cut.
    return w*plain+2*(heads+(heads if tails is None else tails))+transfer-w

# Q summation as a nonnegative combination on the cone.
# Use independent coordinates for 2p0+2m+D+z - 2B0 and for each count other than B0.
def qmargin(b1,p0,m,D,z,M,u):
    b0 = p0+m+(D+z-u)/F(2)
    raw = F(b1,8)-F(7*b1+b0,60)+F(z+D+M,10)+F(m+p0,16)
    count = b0+b1+4*M+4*m+2*D
    return raw-count/120

unit = [[int(i==j) for j in range(7)] for i in range(7)]
coefs = [qmargin(*x) for x in unit]
assert min(coefs) >= 0
print("Q residual coefficients", *coefs)

def grouped_margin(j, mode):
    # Worst case for given number of internal adjacencies is all nonexceptional.
    cost = lists(j)
    if mode=="removed":
        return weighted_margin(half-cost/j,F(1,4)-cost/j)
    slots=2*(j*j//4) if mode!="matching" else j//2
    saved=w*(F(j,4)-cost)
    if mode=="joint": saved+=4*(F(j,8)-cost)
    if mode=="pair": saved+=F(4,32)
    return (saved-F(slots,10))/j

old, fresh = [],[]
for j in range(2,10):
    if j in (2,4):
        a = min(grouped_margin(j,mode) for mode in ('pair','matching'))
    elif j==3:
        a = grouped_margin(j,'none')
    elif j<=7:
        a = grouped_margin(j,'joint')
    else:
        a = grouped_margin(j,'removed')
    if j<=4:
        b = min(grouped_margin(j,mode) for mode in ('pair','matching'))
    elif j<=8:
        b = grouped_margin(j,'joint')
    else:
        b = grouped_margin(j,'removed')
    print(f"Q class {j}   old {a}   revised {b}")
    old.append(a); fresh.append(b)
assert min(old)==F(1,768)
assert min(fresh)==F(1,120)
assert weighted_margin(half-F(1,18), F(1,4)-F(1,18))==F(1,27) # j>=9
assert (half - F(9,20))*F(1,4)*w==F(1,60) # G_1
assert weighted_margin(half,F(1,8),0)==-F(5,12) # B
assert weighted_margin(F(1,4),F(1,8))==-half  # U1
assert weighted_margin(F(1,4),1-lists(3)-lists(2),half-lists(3))==-half # U2
assert weighted_margin(F(1,4),F(1,4))==0 # Mixed fan under full protection at V.

# T. Fix the reserve endpoint to 0 and the opposite endpoint to 1.
# Formula checks a subset of omission outcomes, as in the proof.
def skip(attach, shared):
    assert not shared or attach==1
    hit=total=0
    for bits in product((0,1), repeat=5 if shared else 6):
        a,b,c,u,v=bits[:5]
        other=a if shared else bits[-1]
        total+=3 # three opposite pairs on unbalanced splits
        if 1+a+b+c<3: continue  # more than one of a,b,c agrees with 0
        if u!=attach or v+other+2*attach==2: hit+=3
        else: hit+=1
    return F(hit,total)
cases=[skip(a,s) for a,s in ((0,False),(1,False),(1,True))]
assert min(cases)==F(17,48)
print("conditional block events",*cases)
margins=[]
def check(name,required,rows):
    got=min(rows)
    assert got>=required,(name,got,required)
    print("T",name,got)
    margins.append(got)

h,q,e,b,r = [F(1,2**i) for i in range(1,6)]
C=weighted_margin
check('other fans', F(1,20), [
    C(h-lists(4)/2,h-lists(4)/2), C(F(1,3),F(1,3)),
    C(e+h,e+q), C(h,F(5,16)), C(e,e,transfer=2),
    C(e,h,transfer=-F(1,3)), C(h,e,transfer=2*(1-F(15,16)**2))])
check('PL,C',b,[C(3*q,e),C(1,h-lists(4),0)])
check('one nonempty',F(1,96),[
    C(1,q,0), C(3*q,3*b,0),C(h,h,0),C(h,q),C(h,5*e,0),C(5*e,q+r,0),
    C(h,q,q*min(cases))])
check('1,1,0',F(1,48),[
    C(h,q,e),C(5*e,e,0,q+w*e),C(1,e,0),C(5*e,q,F(1,64)),
    C(h,3*e,0),C(h,q,0,q),C(5*e,q+r,0),C(h,q,0,F(1,3)),
    C(3*q,3*b,0),C(h,11*r,0),C(h,3*e,0),C(h,e,0,F(11,24))])
check('m,1,0',F(1,24),[
    C(3*e,q),C(q,5*e,0),C(q,3*e),
    F(13,16)+q+w*3*e-w,F(7,8)+q+2*e-w,
    F(7,8)+w*3*e-w,F(7,8)+3*e+F(1,6)-w]+[
    F(13,16)-w+2*(2**u*r-r)+F(2-u,6)+v*q+F(1-v,3)+2**(u+v)*r
    for u,v in product((1,2),(0,1))])
check('three lists or two pairs',F(1,64),[
    C(3*e,q),C(3*e,e,transfer=h),C(q,3*b,transfer=F(1,3)),
    C(q+r,q),F(1,64)])
check('D outside groups',F(1,24),[F(1,3)+q-h,F(1,24)])
# In recipient cases divide by the NEW group size, not just the recipients.
check('E present recipient with requester', F(1,100),[g/2 for g in (
    C(5*e,3*b,transfer=-F(1,6)), C(3*e,q+b,transfer=-F(1,6)),
    C(3*e,q+r,q,-F(1,6)), C(3*e,q+e,q,-F(1,6)))])
assert (3*b-F(1,6))/2>=F(1,100)
assert min(F(1,6),F(1,8))/3>=F(1,100)
for l in [1,3,4,5,6]:
    bound=2-F(l+1,3)+F(l+1,100)
    assert bound<=0 or bound**2<=F(4,2**l)
assert bound<0 and F(1,3)>F(1,100) # from l=6 onward
assert min(margins)>=F(1,100)
# V large degree and simultaneous budget for S,F,Q,T.
assert 2*(1-F(15,16)**101-F(5,16)-F(1,100)-F(15,16)**100/16)>F(27,20)
assert F(27,20)-w==F(1,60)
m=(60,8,120,100); deficits=(w,0,h,F(2,3))
assert max(m)==120 and max(x*y for x,y in zip(m,deficits))==80
print("E count and deficit",max(m),max(x*y for x,y in zip(m,deficits)))
print("s/R0 assuming a 1/9 combined surplus",9+max(x*(1+9*y) for x,y in zip(m,deficits)))

# Independent reconstruction of the earlier three-comparison arithmetic.
assert 2+max(60*9,768,100)==770
assert 1+2*F(2,3)+max((w+8*F(2,3))*60,F(3,4)*768,4*100)==F(1735,3)
for group in ('P2','P3','X'):
    size=1 if group=='X' else 2
    for shared in range(size+1):
        result=F(0)
        for won in range(shared+1):
            full=size-shared+won
            if group=='X':
                gain=half*full
            elif full==0:
                gain=C(F(5,8),e)
            elif full==1:
                gain=C(3*e,q)
            else:
                gain=C(3*e if group=='P2' else q,h)
            result+=F(comb(shared,won),2**shared)*(gain-F(size-shared,6))
        assert result >= (q if group=='X' else F(1,3))
for j in range(4):
    hj=half**j if j<3 else F(j-2,3)
    assert hj>=F(j+1,12) and F(2-j,3)<=F(2,3)*hj
assert F(1,3)>F(1,12) and -F(1,3)<F(2,9)
assert sum(F(comb(4,i),64*(1+i)) for i in range(5))==F(31,320)>b
# 12 times (second + third), then 21 times first.
# Coordinates Y+D, Z+U, P, X. Right side in L.
second=(1,0,-6,-1,12)
third=(0,1,0,3,20)
first=(0,0,F(1,3),q,1)
combination=[a+b+21*c for a,b,c in zip(second,third,first)]
assert combination==[1,1,1,F(29,4),53]
s=800+600*combination[-1]
n=F(3,10)+F(11,5)*(s+F(4,6))
assert n==F(2151653,30)<72000
assert F(3,22*72000)==F(1,528000)
print("previous s and n multipliers",s,n)
print("PASS")
