"""Independent arithmetic checks for cuts11/stability.md. 
These check local prices given the geometric rules, not their validity in graphs.
"""
from fractions import Fraction as Q
from itertools import product
if not __debug__: raise SystemExit('Assertions must be enabled')
L=Q(4,3)
N=Q(1,1000)
def r(*a):return tuple(Q(1,x) for x in a)
h,q,e,f,t=r(2,4,8,16,32)
out={}
def charge(label,plain,full,tail=None,extra=0,count=1):
    actual=4*(full if tail is None else (full+tail)/2)+L*plain+extra
    excess=(actual-L*count)/count
    assert excess>=N,(label,excess)
    out[label]=min(excess,out.get(label,excess))
def margin(label,z):
    assert z>=N,(label,z)
    out[label]=min(z,out.get(label,z))
def ch(j):return h*(1-h**j)
# Strong, fans, simple priority classes
margin('strong',Q(27,20)-L)
assert Q(27,20)-L>=Q(1,100)
charge('fan repeat',h-Q(15,64),h-Q(15,64))
charge('fan repeat',h-Q(1,6),h-Q(1,6))
charge('fan special',e+h,e+q)
charge('fan reconfig',h,5*f)
charge('fan latent',e,e,extra=2)
charge('fan no regular',e,h,extra=-Q(2,6))
charge('fan two regular',h,e,extra=2*(1-Q(15,16)**2))
charge('PL',3*q,e)
charge('C3/4',1,1-ch(4)-h,0)
assert 2*(1+4*100)==802
# Priority incidences 
for j in range(2,10):
    if j>=8:
        cost=ch(j)/j if j==8 else h/j
        margin('priority grouped j='+str(j),4*(q-cost)+L*(h-cost)-L)
        if j==8:assert out['priority grouped j=8']==Q(1,768)
    else:
        c=ch(j)
        gain=j*q-c
        cap=Q(3,20)*(j*j//4)
        if j==3:z=gain-cap
        elif j in (2,4):z=min(gain-3*Q(j,80),gain+3*t-cap)
        else:z=gain+3*(j*e-c)-cap
        assert z>=Q(1,80)
        margin('priority grouped j='+str(j),L*z/j)
assert e-Q(7,60)==Q(1,120)
assert f-Q(1,60)>=Q(1,120)
assert Q(1,10)-t>0
assert L*q*Q(1,20)==Q(1,60)
assert max(9*120,4*10,2*1000,60)<=3000
# m,0,0
charge('000',1,q,0)
charge('100',3*q,3*f,0)
charge('m00 no ext',h,h,0)
charge('m00 two exterior',h,q)
charge('m00 marked class',h,5*e,0)
charge('m00 m=2 h empty',5*e,q+t,0)
charge('m00 m>=3 h empty',h,q,q*Q(17,48))
# Primary tail test for two inputless blocks, conditioning on exterior inactive and g crossing.
# The three other K vertices have bits x,y,z. One K' vertex may be the K vertex x.
# Inspect all allowable overlaps and both choices for a distinct endpoint.
def tailtest(attach,overlap):
    # K hits endpoint 0. K' hits endpoint 'attach'.
    # Inspect a specific event from the proof to lower bound permission.
    if overlap:assert attach==1
    val=0
    for x,y,z,d,e1,e2 in product(range(2),repeat=6):
        if x+y+z<2:continue
        if d!=attach:val+=1
        elif (x if overlap else e1)+e2==2*(1-attach):val+=1
        else:val+=Q(1,3)
    return val/64
assert min(tailtest(0,0),tailtest(1,0),tailtest(1,1))>=Q(17,48)
# 1,1,0
charge('110 exterior different',h,q,e)
charge('110 ext equal large',5*e,e,0,extra=q+L*e)
charge('110 ext equal large',1,e,0)
charge('110 ext equal <=2',5*e,q,Q(1,64))
charge('110 i+j<=1',h,3*e,0)
charge('110 i=j=1 different',h,q,0,extra=q)
charge('110 i=j=1 equal',5*e,q+t,0)
charge('110 i>=2 j=0',h,q,0,extra=Q(1,3))
charge('110 i=2 j=1 plain',3*q,3*f,0)
charge('110 i=2 j=1 full',h,11*t,0)
charge('110 i=j=2 full',h,3*e,0)
charge('110 i=j=2 else',h,e,0,extra=Q(11,24))
# m,1,0
charge('m10 H distinct',3*e,q)
charge('m10 H marked',q,5*e,0)
charge('m10 H unshared',q,3*e)
margin('m10 P2 plain',Q(13,16)+q+L*3*e-L)
margin('m10 P2 j<=3',Q(7,8)+q+e+e-L)
for u,v in product((1,2),(0,1)):
    gain=2*(h**(5-u)-t)+Q(2-u,6)+Q(v,4)+Q(1-v,3)+h**(5-u-v)
    margin('m10 P2 j=4',Q(13,16)+gain-L)
margin('m10 P3 both plain',Q(7,8)+L*3*e-L)
margin('m10 P3 other',Q(7,8)+3*e+Q(1,6)-L)
# Three nonempty lists; 2,2,0
charge('111 paired growth',3*e,q)
charge('111 no growth, spoke',3*e,q)
charge('111 both single',3*e,e,extra=h)
charge('211 spoke',q,3*f,extra=Q(1,3))
charge('220 any common',q+t,q)
margin('P2/P3 threshold',Q(1,64))
# D special recipients
margin('D mark',Q(1,3)+q-h)
margin('D short mate',Q(1,24))
charge('E no extra',5*e,3*f,extra=-Q(1,6))
charge('E with bc',3*e,q+f,extra=-Q(1,6))
charge('E with ac',3*e,q+t,q,extra=-Q(1,6))
charge('E with ab ce marked',3*e,q+e,q,extra=-Q(1,6))
margin('E absent two classes basic',3*f-Q(1,6))
# 1/3 - (2(1-2^(-l/2))-l/3) >= 1/100 for l!=2, by squaring rational bounds.
for l in range(1,7):
    if l==2:continue
    rhs=2+Q(1,100)-Q(l+1,3)
    assert rhs<=0 or rhs*rhs<=4*h**l
margin('E absent l!=2',Q(1,100))
charge('E absent l=2 cheap',q,3*e,extra=-Q(1,3))
margin('E absent l=2 free',e)
margin('E absent l=2 exceptional',q)
assert sum([100,802,3000,1000])<=10**5
print(len(out),'first-pass price cases; minimum margin',min((x,y) for y,x in out.items()))
for nm,v in out.items():print(nm,v)
# Second pass, set aside E. For P2 and P3 count competing permissions.
for p2 in [True,False]:
    for nf in range(3):
        if p2:
            price=[4*e+L*5*e,4*q+L*3*e,4*h+L*3*e][nf]
        else:
            price=[4*e+L*5*e,4*q+L*3*e,4*h+L*q][nf]
        for shared in range(nf+1):
            for req in range(nf-shared+1):
                assert price-L-Q(req,6)>=Q(shared,6)
                if nf==2 and shared==0:assert price-L-Q(req,6)>=Q(2,3)
assert (4*e-Q(1,6))/2==Q(1,6)
assert Q(1,3)-Q(2,9)==Q(1,9)
assert h**3/4==Q(1,32)
assert L*e/2==Q(1,12)
assert L*e/2>=Q(1,60) and L*f/5==Q(1,60)
a=10**5
for n in [12,6,32,12,60]:
    a+=n*(1+4*a)
    print('stage coefficient',a)
assert a<10**18 and Q(3,10)+Q(11,5)*a+Q(11,4)<3*10**18
print('All checks passed.')
# Alternative simultaneous comparisons of v11/appendix.tex
from math import comb
assert min(z for k,z in out.items() if k.startswith('110'))>=Q(1,48)
assert min(z for k,z in out.items() if k.startswith('m00'))>=Q(1,96)
assert min(z for k,z in out.items() if k.startswith('E '))>=Q(1,100)
assert sum([100,802,3000,1000])==4902<=5000
for j in range(7):
    # Parameter j is the number of opposite D1 short contacts incident at f in Y.
    hj=h**j if j<=2 else Q(j-2,3)
    assert hj>=Q(1+j,12)
    assert Q(2-j,3)<=Q(2,3)*hj
# For j>=3 the first affine margin increases by 1/4 at each step and the second by 5/9.
assert Q(1,3)-Q(1,12)>0
assert Q(2,9)+Q(1,3)>0
assert L*e/2==Q(1,12)
# The priority integral at degree 4 is equally computed as a binomial average.
beta=sum(Q(comb(4,t),16*(1+t)) for t in range(5))/4
assert beta==(1-h**5)/10>f and L*beta>=Q(1,12)
# Third comparison may lose 2/3 times the h_j sum, plus P/2.
assert (1+Q(2,3))*12==20
assert 12+6*12==84 and 20*(1+12*h)==140
assert 12+84+140==236
a=5000+236*(1+4*5000)
assert a==4725236 and a<5*10**6
assert Q(3,10)+Q(11,5)*(5*10**6+Q(4,6))<=12*10**6
assert Q(3,22)/(12*10**6)==Q(1,88_000_000)>Q(1,10**8)
print('Merged calculations PASS. s/R ceiling from retained and set-aside estimates is',a)
# Governing fair-coin version of v11/appendix.tex with the final 6919R and 7000R constants.
assert 1+100*L+802*Q(2,3)+3000*Q(3,4)+1000*4==6919
assert L-4*f-L*q==Q(3,4)
for i in range(3):
    for basic in [[L,Q(3,2),Q(5,2)],[L,Q(3,2),Q(7,3)]]:
        # i independent fair flips, the remaining designations give full permissions
        # but could each incur one short request charge.
        v=sum((basic[2-i+sum(x)]-L-Q(2-i,6))/2**i for x in product([0,1],repeat=i))
        assert v>=[Q(2,3),Q(5,12),Q(1,3)][i]
assert min(h-Q(1,6),h*h)>=q
assert L/4==Q(1,3)
assert 12*(1+3*h)+4==34 and 20*(1+3*h)==50
assert 4+34+50==88
assert 5000+88*7000==621000
assert Q(3,10)+Q(11,5)*(621000+Q(4,6))<=1500000
assert Q(3,2)/1500000==Q(1,10**6)
print('Final fair-coin and 6919R calculation PASS. Final coefficient',Q(27*10**6-1,11*10**6))
# Retain the 6d term throughout the count bounds.
assert Q(3,10)+Q(11,5)*621000==Q(13662003,10)
assert 6*Q(3,10)+Q(11,5)*4==Q(106,10)
# If E excludes the strong members, priority B/U, and special one-regular-partner fans,
# all remaining E vertices have at least 1/96 first-comparison excess on average.
# For l!=2 sharpen the previous rounded 1/100 estimate by exact squaring.
for l in range(1,7):
    if l==2:continue
    rhs=2+Q(1,32)-Q(l+1,3)
    assert rhs<=0 or rhs*rhs<=4*h**l
def relevant(name):return not (name.startswith('priority grouped') or name=='strong')
T={name:(Q(1,32) if name=='E absent l!=2' else v) for name,v in out.items() if relevant(name)}
assert all(v>=Q(1,96) for v in T.values())
print('First-pass T cases',len(T),'smallest after transfers',min((v,n) for n,v in T.items()))
# Further possible pooled allowance.
assert L-(4*f+L*h)<=h             # B gets 1/16 full and 1/2 plain
assert L-(4*e+L*q)==h             # U gets 1/8 full and 1/4 plain
loss=max(60*(L+8*Q(2,3)),h*9*120,h*4*10,h*1000,h*60,4*100)
assert loss==540
assert 1+2*Q(2,3)+loss<=543
assert Q(3,10)+Q(11,5)*(5000+88*543+Q(4,6))<150000
print('Optional 543R allowance arithmetic PASS')
