"""Reconstruct the regular-member and exceptional-class numbers of the simultaneous proof."""
from fractions import Fraction as q
from math import ceil, floor
rho=q(8,125)
def cum(k):return 1-(1-rho)**(k+1)
def phi(i):return (1-q(1,2**(i+1)))/(i+1)
def c(i):return [q(2,3),q(3,8),q(1,8),0][min(i,3)]
checks=[(68,109),(26,167),(44,113),(72,72),(113,33)]
for row in range(5):
    values=[]
    for k in range(160):
        for i in range(k+1):
            j=k-i
            if row==0 and j>3 or row==4 and k==0: continue
            x,y=map(phi,(i,j))
            if row in (0,2):
                A=2*x+4*y
                C=(5 if row==0 else 4)*rho+cum(k)/(k+1)
                charges=c(j)
            elif row==1:
                A=2*(x+y+(x*y if min(i,j)>=2 else 0))
                C=3*rho
                charges=0
            elif row==3:
                A=q(7,2)*(x+y)
                C=5*rho+cum(k)/(k+1)
                charges=c(i)+c(j)
            else:
                A=4*(x+y)
                C=5*rho+cum(k-1)/k+rho*(1-rho)**k
                charges=c(i)+c(j)
            Z=2*(cum(k)-C)
            u=Z+A-charges-q(4,3)
            v=q(4,3)-Z-q(4,9)*(3*(x+y) if row==3 else A)
            assert u>0 and 1+9*v<=189*u
            values.append((u,(1+9*v)/u,i,j))
    a=min(values);b=max(values,key=lambda t:t[1])
    print(row+1,floor(1000*a[0]),a[2:],ceil(b[1]),b[2:])
    assert (floor(1000*a[0]),ceil(b[1]))==checks[row]
tail=2*(cum(160)-5*rho-q(1,160)-rho*(1-rho)**160)
assert tail>q(1347,1000)
print('tail >',q(1347,1000))
for j in range(2,9):
    C=(1-q(1,2**j))/2;g=q(j,4)-C
    if j>=5:
        low=g+3*(q(j,8)-C)-q(3,20)*(j*j//4)
    else:
        low=min(g-q(3,40)*(j//2),g+q(3,32)-q(3,20)*(j*j//4))
        if j==4:low=min(g-q(3,40)*(j//2),g+q(3,32)-q(3*7,40),g+q(6,32)-q(3*8,40))
    assert low>=q(j,64)
    print('class',j,'margin',low)
for m,h in [(1,0),(1,1),(0,1)]:
    D=max(h-m,0)
    print('ray',m,h,q(D,10)+q(m,16)-q(2*max(m,h)-h,48)-q(m+h,2)*(q(1,60)+q(1,48)))
assert q(3,22)/(q(3,10)+q(11,5)*198)==q(5,15983)
