"""Recompute regular selection tables and the D-request extension exactly."""
from fractions import Fraction as Q

def phi(i):
    return (1-Q(1,2)**(i+1))/(i+1)

def chance(i):
    return 1-(1-rho)**(i+1)

def deficit(i):
    return [Q(2,3),Q(3,8),Q(1,8)][i] if i<3 else Q(0)

def value(i,j,case,modified):
    k=i+j
    if case==1 and j>3 or case==5 and k==0:
        return Q(1000)
    a,b,g={1:(2,4,0),2:(2,2,2),3:(2,4,0),4:(Q(10,3),Q(10,3),0),5:(4,4,0)}[case]
    c=5 if case==3 else 6
    charge=(c-1)*rho+chance(k)/(k+1)
    if case==2:
        charge=3*rho
        if modified and min(i,j)<2: g=0
    if case==5:
        charge=5*rho+chance(k-1)/k+rho*(1-rho)**k
    net=a*phi(i)+b*phi(j)+g*phi(i)*phi(j)+2*(chance(k)-charge)
    if modified:
        if case in [1,3,4,5]: net-=deficit(j)
        if case in [4,5]: net-=deficit(i)
    return net

def check():
    tail=2*(chance(100)-5*rho-Q(1,100)-rho*(1-rho)**100)
    assert tail>Q(4,3)
    for i in range(3):
        assert 2*phi(i)>=deficit(i)
        # n>=12 gives nonpositive deficit by 4*phi(i)-n/3
        for n in range(13):
            d=min(Q(n,6),4*phi(i)-Q(n,3))
            if i==2: d=min(d,Q(n,24))
            if i==1 and n==3: d=min(d,max(Q(n-1,6)+Q(1,24),4*Q(1,4)-Q(n,3)))
            assert d<=deficit(i)
    print('tail',float(tail))
    rows=[[1404,1837,2177,2275,2302],[1351,1489,1678,1713,1701],[1373,1443,1590,1607,1592],
          [1362,1394,1505,1503,1483],[1469,1479,1558,1535,1509]]
    joined=[1404,1351,1373,1359,1469]
    for m in [False,True]:
        for case in range(1,6):
            mins=[min((value(i,k-i,case,m),i,k-i) for k in range(b,b+20) for i in range(k+1)) for b in range(0,100,20)]
            vals=[int(1000*t[0]) for t in mins]
            if m: assert min(vals)==joined[case-1]
            else: assert vals==rows[case-1]
            bound,i,j=min(mins)
            assert bound>=Q(4,3)
            print(m,case,vals,'min @',i,j,float(bound))
rho=Q(1,16)
if __name__=='__main__': check()
