"""Additional exact checks for tighter counting of the discarded classes.
Use together with check_gap.py for the underlying local prices and policies.
The case split and structural exchanges are proved in the paper.
"""
from fractions import Fraction as Q
if not __debug__:
    raise SystemExit("Please enable assertions")

# Q classes. Equal-red grouping margins are in weighted units per vertex.
rates=[]
for j in range(2,9):
    c=(1-Q(1,2**j))/2
    g=Q(j,4)-c
    if j>=8:
        rate=Q(1,3)-Q(16,3)*c/j
    else:
        extras=0
        if j in (2,4):
            assert (g-Q(3*j,80))*Q(4,3)/j >= Q(1,768)
            extras=Q(3,32)
        elif j>=5:
            extras=3*(Q(j,8)-c)
        rate=(g+extras-Q(3,20)*(j*j//4))*Q(4,3)/j
    if j in (2,4):
        rate=min(rate,(g-Q(3*j,80))*Q(4,3)/j)
    print("G0 rate j =",j,rate)
    rates.append(rate)
assert min(rates)==Q(1,768)
assert Q(1,3)-Q(8,27)==Q(1,27)>Q(1,768)
assert Q(4,3)*Q(1,4)*Q(1,20)==Q(1,60)>Q(1,768)

# The coefficientwise certificate after substituting the upper bound on 2B0
# is 240*(slack - (B0+B1+4M+4m+2D)/120)
# = 3*(2p0+2m+D+z-2B0) + 21z + 17D + 16M + m + 9p0.
for k in range(7):
    b0,b1,z,d,t,m,p=[int(k==j) for j in range(7)]
    slack=-Q(b0+7*b1,60)+Q(z+d+t,10)+Q(b1,8)+Q(m+p,16)
    assert 240*(slack-Q(b0+b1+4*t+4*m+2*d,120))==3*(2*p+2*m+d+z-2*b0)+21*z+17*d+16*t+m+9*p
# Writing t=M, 2t+2m+D-(U-l) is (U-h-l-2a)+h-D >= 0
# since U-l=M+a+m+D and h>=D.
for k in range(6):
    t,m,d,h,a,l=[int(k==j) for j in range(6)]
    u=l+t+a+m+d
    assert 2*t+2*m+d-(u-l)==(u-h-l-2*a)+h-d
print("Q incidence certificate checked")

# Strong tail comparison and previously verified finite minima.
rho=Q(1,16)
tail=2*(1-(1-rho)**101-5*rho-Q(1,100)-rho*(1-rho)**100)
assert tail>Q(27,20) and Q(min(1404,1351,1373,1359,1469),1000)>Q(27,20)
assert Q(27,20)-Q(4,3)==Q(1,60)

f,p=Q(4),Q(4,3)
# Nonpriority margins. Use 4*full + 4/3*plain - 4/3 plus extra
# weighted values for explicitly improved events.
def margin(full,plain,extra=0):
    return f*full+p*plain-p+extra
def group(name,*values):
    v=min(values)
    assert v>=Q(1,100), (name,v)
    print(name,"lowest margin",v)
group("fans",margin(Q(1,2)-Q(15,64),Q(1,2)-Q(15,64)),margin(Q(1,3),Q(1,3)),
      margin(Q(1,8)+Q(1,4),Q(5,8)),margin(Q(5,16),Q(1,2)),2-p,
      Q(7,6)+2*(1-Q(15,16)**2)-p,Q(13,6)-2*Q(1,6)-p)
group("priority P,L and short C",Q(1,6),Q(1,16))
group("m00",margin(Q(1,8),1),margin(Q(3,32),Q(3,4)),margin(Q(1,4),Q(1,2)),
       Q(1,16), Q(1,2)*(Q(17,48)-Q(1,3)))
group("110",margin(Q(3,16),Q(1,2)),margin(Q(1,16),Q(5,8),Q(1,4)+Q(1,6)),
      margin(Q(1,8)+Q(1,128),Q(5,8)),Q(1,16),Q(1,12),Q(1,6),Q(1,48),Q(1,24))
group("m10",margin(Q(1,4),Q(3,8)),margin(Q(5,16),Q(1,4)),margin(Q(3,8),Q(1,4)),
      Q(7,8)+Q(1,4)+Q(2,8)-p,Q(13,16)+Q(9,16)-p,
      Q(13,16)+Q(1,4)+p*Q(3,8)-p,Q(7,8)+Q(3,8)+Q(1,6)-p,Q(7,8)+p*Q(3,8)-p)
group("three lists and pairs",margin(Q(1,4),Q(3,8)),Q(1,3)-Q(1,4),
      margin(Q(1,8),Q(3,8),Q(1,2)), p*Q(1,32),Q(1,64))
group("short partners",Q(1,3)+Q(1,4)-Q(1,2),Q(1,12)/2)
group("dispensable E present",margin(Q(3,16),Q(5,8))-Q(1,6),4*Q(1,16),2*Q(1,32),2*Q(1,8))
group("dispensable E absent",Q(3,16)-Q(1,6),Q(11,6)-Q(5,3),Q(1,8),Q(1,4))
for l in (1,3,4,5):
    low=(2-Q(l,3)-Q(1,3)+Q(1,100))/2
    assert low<=0 or Q(1,2**l)>low**2
assert 2-Q(6,3)<Q(1,3)-Q(1,100)
print("dispensable l!=2 strict minimum 1/100 verified")

# E<=2R+9S+Qn+T, L'<=7R/3+20S/3+3Qn/4+4T
e=2+max(9*60,768,100)
allowance=Q(7,3)+max(Q(20,3)*60,Q(3,4)*768,4*100)
assert e==770 and allowance<=579
s=e+88*579
n=Q(3,10)+Q(11,5)*(s+Q(4,6))
assert s==51722 and n<=115000
assert Q(3,2)/115000>Q(1,10**5)
print("E/R <=",e,"allowance plus R <=",allowance,"s/R <=",s,"n/R <=",n)
print("gap on t/n",Q(1,11*10**5))
print("PASS")
