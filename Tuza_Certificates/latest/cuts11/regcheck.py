"""Exact table for the regular priority estimate."""
from fractions import Fraction as F
from functools import lru_cache
q=F(4,3)
p=F(1,16)
@lru_cache(None)
def ph(i):return (1-F(1,2)**(i+1))/(i+1)
@lru_cache(None)
def v(k):return 1-(1-p)**(k+1)
def reg(i,j,t):
    k=i+j
    if t=='type1':
        return 2*ph(i)+4*ph(j)+2*(v(k)*F(k,k+1)-5*p)
    if t=='type2':
        return 2*(ph(i)+ph(j)+ph(i)*ph(j))+2*(v(k)-3*p)
    if t=='base':
        return 2*ph(i)+4*ph(j)+2*(v(k)*F(k,k+1)-4*p)
    if t=='marked':
        return F(10,3)*(ph(i)+ph(j))+2*(v(k)*F(k,k+1)-5*p)
    if t=='receiver':
        return 4*(ph(i)+ph(j))+2*(v(k)-5*p-v(k-1)/k-p*(1-p)**k)
for t in ('type1','type2','base','marked','receiver'):
    print(t, end=' ')
    for start in range(0,100,20):
        m=min(reg(i,k-i,t) for k in range(start,start+20) if t!='receiver' or k>0 for i in range(k+1) if t!='type1' or k-i<=3)
        print(1000*m//1,end=' ')
        assert m>q
    print()
assert 2*(v(100)-5*p-F(1,100)-p*(1-p)**100)>q
