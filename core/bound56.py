"""Two regular cut plans, using graph-independent lower bounds.
All arithmetic is rational. This script verifies the estimates conditional
on the stated structural hypotheses, not the exchanges producing them.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import comb
if not __debug__: raise SystemExit('Enable assertions')
p=F(13,200)
q=1-p
w=F(4,3)
limit=160
target=56
@lru_cache(None)
def f(i):
    if not i:return F(1)
    return (1+i*(i-1)*f(i-1))/(i*i+1)
@lru_cache(None)
def psi(i):return sum(comb(i,k)*f(k) for k in range(i+1))/2**(i+1)
@lru_cache(None)
def phi(i):return (1-F(1,2**(i+1)))/(i+1)
@lru_cache(None)
def v(k):return 1-q**(k+1)
def c(i): return (F(2,3),F(1,3),F(1,8),0)[min(i,3)]
def cp(i):return (F(1,6),F(1,8),0)[min(i,2)]
@lru_cache(None)
def terms(t,i,j):
    k=i+j
    x,y=phi(i),phi(j)
    X,Y=psi(i),psi(j)
    if t=='two':
        cost=3*p
        heads=2*(X+Y)+max(F(0),1-k*f(8)/2)/16
        tails=2*(x+y)+phi(k)
        charges=short=0
    elif t=='receiver':
        cost=5*p+v(k-1)/k+p*q**k
        heads=4*(X+Y)
        tails=4*(x+y)
        charges=c(i)+c(j)
        short=cp(i)+cp(j)
    elif t=='mark':
        cost=5*p+v(k)/(k+1)
        heads=4*(X+Y)
        tails=3*(x+y)
        charges=c(i)+c(j)
        short=cp(i)+cp(j)
    else:
        cost=(4 if t=='base' else 5)*p+v(k)/(k+1)
        heads=2*X+4*Y
        tails=2*x+4*y
        charges=c(j)
        short=cp(j)
    return 2*(v(k)-cost), (heads+tails)/2-charges, tails/2-short

def rows():
    for t in ('one','two','base','mark','receiver'):
        for k in range(int(t=='receiver'),limit):
            for i in range(k+1):
                j=k-i
                if t=='one' and j>2:continue
                z,a,b=terms(t,i,j)
                yield t,i,j,z+a-w,w-z-b

if __name__=='__main__':
    assert 2*psi(2)==F(3,5) and psi(2)>=phi(2)
    assert F(1,2)*(F(1,2)+F(3,4))<F(2,3) and F(3,4)<F(5,6)
    for n in range(7):
        assert min(F(n,6),2-F(n,3))<=c(0)
        if n!=3: assert min(F(n,6),F(3,2)-F(n,3))<=c(1)
        assert min(F(n,24),4*psi(2)-F(n,3))<=c(2)
        for i in (0,1):
            assert min(F(n,24),2*phi(i)-F(5*n,24))<=cp(i)
    assert max(F(1,6)+F(2,24),F(3,6)-F(3,2)+4*(F(1,4)+F(1,32)))<=c(1)
    for i in range(4):
        assert F(7,2)*phi(i)-c(i)>=F(1,i+1)
        assert F(3,2)*phi(i)-cp(i)>=F(1,2*(i+1))
    assert (limit+1)**2*q<limit**2 and limit**2*q**limit<1
    eta=F(2,3)-10*p
    assert eta==F(1,60) and 1+8*(-eta+F(6,limit**2))<target*eta
    print('rho',p,'eta',eta,'tail checked')
    mins={};maxes={}
    for t,i,j,u,d in rows():
        assert u>0 and 1+8*d<=target*u,(t,i,j,float(u),float(d))
        mins[t]=min(mins.get(t,(100,0,0)),(u,i,j))
        maxes[t]=max(maxes.get(t,(-100,0,0)),((1+8*d)/u,i,j))
    for t,r in mins.items():
        M=maxes[t]
        print(t,'minimum x1000 rounded down and indices', r[0]*1000//1, *r[1:],
            'maximum ratio rounded up and indices',-((-M[0])//1),*M[1:])
    print('PASS')
