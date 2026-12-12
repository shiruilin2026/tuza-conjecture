"""Exact test of the additional demand charges for V-to-regular grants.
Uses the hypotheses of cuts_fourthirds.md. Run with plain Python 3.
"""
from fractions import Fraction as F
from functools import lru_cache
q=F(4,3)
p=F(1,16)
def phi(i):return (1-F(1,2**(i+1)))/(i+1)
@lru_cache(None)
def v(k):return 1-(1-p)**(k+1)
def charge(i):return [F(2,3),F(3,8),F(1,8),F(0)][min(i,3)]
def score(i,j,t):
    k=i+j
    if t=='type1':
        return 2*phi(i)+4*phi(j)+2*(v(k)*F(k,k+1)-5*p)-charge(j)
    if t=='type2':
        return 2*(phi(i)+phi(j)+(min(i,j)>=2)*phi(i)*phi(j))+2*(v(k)-3*p)
    if t=='base':
        return 2*phi(i)+4*phi(j)+2*(v(k)*F(k,k+1)-4*p)-charge(j)
    if t=='marked':
        return F(10,3)*(phi(i)+phi(j))+2*(v(k)*F(k,k+1)-5*p)-charge(i)-charge(j)
    if t=='receiver':
        return 4*(phi(i)+phi(j))+2*(v(k)-5*p-v(k-1)/k-p*(1-p)**k)-charge(i)-charge(j)
if __name__=='__main__':
    for i in range(3):
        for n in range(12):
            for bad in range(n+1):
                loss=min(F(n,6),4*phi(i)-F(n,3))
                if i==1:
                    loss=min(loss,F(n-bad,24)+min(F(bad,6),1-F(bad,3)))
                if i==2:
                    loss=min(loss,F(n,24))
                assert loss<=charge(i)
    for t in ('type1','type2','base','marked','receiver'):
        m=min((score(i,k-i,t),i,k-i) for k in range(int(t=='receiver'),100)
              for i in range(k+1) if t!='type1' or k-i<=3)
        print(t,m,'slack',m[0]-q)
        assert m[0]>q
    assert 2*(v(100)-5*p-F(1,100)-p*(1-p)**100)>q
    assert all(2*phi(i)>charge(i) for i in range(20))
    print('PASS')
