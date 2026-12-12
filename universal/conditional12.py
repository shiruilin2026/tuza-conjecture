"""Exact arithmetic and Bernoulli checks for the conditional comparison.
The geometry of simultaneous omissions is proved in the accompanying section.
"""
from fractions import Fraction as F
from math import comb
from itertools import product
if not __debug__: raise SystemExit('Run with assertions enabled')
def price(k):return (1-F(2)**(-k))/2
def save(k):return (F(k,4)-price(k))*192
assert save(2)==24
assert save(3)>=52 and save(4)-save(3)>=42
assert save(4)/4==F(51,2) and 192*(F(1,4)-F(1,10))>=28
assert F(1,2)*(1-F(2)**(-2))==F(3,8)
# Long-demand priority integral, with an independent binomial evaluation.
for k in range(1,5):
    a=sum(F(comb(k-1,i),i+1) for i in range(k))*F(2)**(1-k)
    b=F(2,k)*(1-F(2)**(-k))
    assert a==b
    for h,p in product((0,1),repeat=2):
        c=48*F(2)**(-h-p)+8*F(2)**(-h)
        assert c in (56,32,28,16)
        assert c*a/4>=(2 if k<=3 else F(1,2))
    print('group size',k,'priority',a,'additional units at least',4*a)
# Matched lower bounds. The incoming transfer alone suffices for j >=3.
for j in range(4):
    assert 28*F(2)**(-j)+10*j>=24
    assert 32*F(2)**(-j)+10*j>=26
# Y baseline gains, m >=2 is settled by 32m alone if j=0.
for j in range(8):
    vals=[]
    for m in range(3):
        p=F(3,4) if j+m<=1 else F(1)
        cor=112*p*F(2)**(-j-m)+10*j+32*m
        assert j or cor>=64
        vals.append((cor-52,cor-64))
    print('j =',j,'surpluses (fan,large-option) at m=0,1,2:',','.join('('+str(x)+','+str(y)+')' for x,y in vals))
assert F(224,8)*F(1,2)==14 and F(224,4)*F(1,2)==28
# Cover-row coefficients in 1/48 units, variables t,n,s,d,D,b,F,P.
# Deterministic t <= n+2s+5d+D-b, F t<=3n-3d-3s/2-D/2+F, P analogously.
rows=[(2,[1,-1,-2,-5,-1,1,0,0]),(4,[1,-3,F(3,2),3,F(1,2),0,-1,0]),(F(2,3),[1,-3,F(3,2),3,0,0,0,-1])]
coef=[48*sum(w*r[i] for w,r in rows) for i in range(8)]
assert coef==[320,-768,144,192,0,96,-192,-32]
print('Price coefficients',coef)
