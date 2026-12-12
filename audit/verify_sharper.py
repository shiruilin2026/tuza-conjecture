"""Exact finite calculations in the second comparison.
All inequalities assume the incidence and exchange statements of the paper.
Run python3 -B verify_sharper.py. No data files or third-party modules required.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

if not __debug__:
    raise SystemExit("Assertions required.")
p=F(8,125)
w=F(4,3)
q=1-p
a=F(4,9)
b=F(1,3)
c=F(1,9)
assert (1-b)/6==c
assert F(1,3)-a/2==c
assert (1-a)/2>=2*c
assert (1-a)+a/6-F(1,3)>=c  # one unshared facing V, one unshared elsewhere
assert (1-a)>=c
assert (1-a)*F(7,12)+a/12>=c
assert 2*p>=F(1,8)
assert F(7,6)+2*(1-q*q)>=w+F(1,20)
for j in range(2,9):
    shared=(1-F(1,2**j))/2
    profit=F(j,4)-shared
    if j<=4:
        e0=profit-F(3,40)*(j//2)
        e1=profit+F(3,32)-F(3,40)*min(j*j//4*2,7)
        e=min(e0,e1)
        if j==4: e=min(e,profit+F(6,32)-F(24,40))
    else:
        e=profit+3*(F(j,8)-shared)-F(3,20)*(j*j//4)
    assert w*e/j>=F(1,48)
    print("Grouped",j,w*e/j)
assert F(1,3)-F(8,27)>=F(1,48)
assert 4*F(1,2)*F(1,8)*F(1,8)==F(1,32)
# Priority margin. B0 = p0+(m+h-h1+z-u)/2 with u>=0.
def residual(B1,z,u,M,p0,m,h,h1,l):
    B0=p0+F(m+h-h1+z-u,2)
    D=max(h-m,0)
    rem=F(B1,120)-B0/60+F(z+D+M,10)+F(m+p0,16)+F(l,32)+F(B1-z,30)-F(h1,60)
    Q=B0+B1+l+2*M+2*max(m,h)-h
    return rem-Q/48
axes=[tuple(int(i==j) for j in range(9)) for i in range(9)]
vals=[residual(*v) for v in axes]+[residual(0,0,0,0,0,1,1,0,0)]
print("Q residual coefficients",*vals)
assert min(vals)>=0
assert vals[5:7]==[F(1,480),F(29,480)] and vals[-1]==F(1,240)
# Cost ratio for Q and T, and remaining exceptions.
R=189
assert (1+9*((1-b)/2-b/48))*48==R
for margin,deficit in [(F(1,100),0),(F(1,96),0),(F(1,48),F(7,24)),
                       (F(1,32),F(1,2)),(F(1,24),F(2,3)),(F(1,8),a/2),
                       (F(1,3),w)]:
    assert 1+9*deficit<=R*margin
assert w/2+2*F(3,16)==w-F(7,24)
assert (1+9*F(7,24))*48==174
assert (1+9*F(1,2))*32==176
assert (1+9*F(2,3))*24==168

# Regular singles. Only the known integer minima of the original argument
# are used to identify constraints on each type. Recompute the full values.
@lru_cache(None)
def v(k):return 1-q**(k+1)
@lru_cache(None)
def phi(i):return (1-F(1,2**(i+1)))/(1+i)
charges=[F(2,3),F(3,8),F(1,8),0]
def cost(i):return charges[min(i,3)]
def rows(typ,i,j):
    k=i+j
    x,y=phi(i),phi(j)
    if typ=='two':
        paid=3*p
        full=tails=2*(x+y+(x*y if min(i,j)>=2 else 0))
        extra=0
    elif typ=='receiver':
        paid=5*p+v(k-1)/k+p*q**k
        full=tails=4*(x+y)
        extra=cost(i)+cost(j)
    else:
        paid=(4 if typ=='base' else 5)*p+v(k)/(k+1)
        if typ=='mark':
            full=F(7,2)*(x+y)
            tails=3*(x+y)
            extra=cost(i)+cost(j)
        else:
            full=tails=2*x+4*y
            extra=cost(j)
    det=2*(v(k)-paid)
    return det+full-extra-w,w-det-a*tails

# All k>=160: after dropping nonnegative stochastic net contributions.
K=160
z=2*(1-q**(K+1)-5*p-F(1,K)-p*q**K)
assert z>w and 1+9*(w-z)<=R*(z-w)
print("Tail deterministic lower bound x1000, floored:",z*1000//1)
for typ in ('one','two','base','mark','receiver'):
    small=None; extreme=None
    for k in range(typ=='receiver',K):
        for i in range(k+1):
            j=k-i
            if typ=='one' and j>3:continue
            u,d=rows(typ,i,j)
            assert u>0
            assert 1+9*d<=R*u,(typ,i,j,u,d)
            x=(u,i,j); y=((1+9*d)/u,i,j)
            small=x if small is None else min(small,x)
            extreme=y if extreme is None else max(extreme,y)
    print(typ, "floor min x1000", small[0]*1000//1,"at",*small[1:],
          "ceil max ratio",-((-extreme[0])//1),"at",*extreme[1:])

assert 1/c+R==198
n=F(3,10)+F(11,5)*198
assert n==F(4359,10)
gain=F(3,22)/n
assert gain>=F(1,3200)
print("s/R0 <=",1/c+R,"n/R <=",n,"gain >=",gain)
print("PASS")
