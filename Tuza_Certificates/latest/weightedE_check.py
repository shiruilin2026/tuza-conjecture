"""Independent local rational audit of v11 Appendix A. No graph assumptions tested."""
from fractions import Fraction as F
from itertools import product
from math import comb

weight=F(4,3)
def classbounds():
    for j in range(2,10):
        c=(1-F(1,2)**j)/2
        if j>=8:
            slack=4*(F(1,4)-c/j)+weight*(F(1,2)-c/j)-weight
        else:
            g=F(j,4)-c; cost=F(3,20)*(j*j//4)
            if j in [2,4]:
                slack=min(g-F(3,40)*F(j,2),g+F(3,32)-cost)
            elif j==3:
                slack=g-cost
            else:
                slack=g+3*(F(j,8)-c)-cost
            slack*=weight/j
        print('equal-red j',j,'surplus per member',slack)
        assert slack>=F(1,1000)
    assert F(5,3)-F(8,27)-weight==F(1,27)
    assert F(1,8)-F(7,60)==F(1,120)
    assert F(1,40)==F(1,60)+F(1,120)
    assert F(1,16)>=F(1,40) and F(1,10)>=F(1,80)
    assert F(1,20)*weight/4==F(1,60)
    assert max(120*9,10*4,1000*2,60)<=3000
    assert F(7,6)+2*(1-F(15,16)**2)-weight>F(1,20)
    assert F(1,2)*(F(1,2)+F(1,2)*(F(1,3)+F(2,3)/8))==F(17,48)
    assert 2*F(1,4)*(F(17,48)-F(1,3))==F(1,96)
    # Dispensable l>=5 decreases, l=5 reaches a strict inequality.
    for count in range(1,6):
        if count==2: continue
        # 2(1-2^-l/2)-l/3 <=1/3-1/100 iff 2*2^-l/2 >= 2-(l+1)/3+1/100.
        rhs=2-F(count+1,3)+F(1,100)
        assert rhs<=0 or 4*F(1,2)**count>=rhs*rhs
    margins=[2*F(3,8)+weight/2-weight,
             2*F(1,4)+weight/2+F(1,4)-weight,
             2*F(1,4)+weight/2+F(1,3)-weight,
             min(2*F(3,16)+weight*F(3,4),2*F(11,32)+weight/2)-weight,
             min(2*F(3,8)+weight/2,2*F(1,8)+weight/2+F(11,24))-weight]
    assert margins==[F(1,12),F(1,12),F(1,6),F(1,48),F(1,24)]
    assert 100+802+3000+1000<=5000

def prices():
    # Each individual designation can be S (shared, wins full authorization),
    # L (shared, opposite wins), A (unchallenged) or D (charged D request).
    for typ,n in [('P2',2),('P3',2),('X',1)]:
        table={'P2':[F(4,3),F(3,2),F(5,2)],'P3':[F(4,3),F(3,2),F(7,3)],'X':[F(4,3),F(11,6)]}[typ]
        for config in product('SLAD',repeat=n):
            full=n-config.count('L')
            slack=table[full]-weight-F(config.count('D'),6)
            assert slack>=F(config.count('S'),6)
            if 'S' not in config and 'L' not in config: assert slack>=F(1,3)
        for shared in range(n+1):
            avg=sum(comb(shared,wins)*(table[n-shared+wins]-weight-F(n-shared,6)) for wins in range(shared+1))/2**shared
            assert avg>=F(1,4) if typ=='X' else avg>=F(1,3)
            print('coin extension',typ,shared,avg)
    for j in range(11):
        h=F(1,2)**j if j<=2 else F(j-2,3)
        assert h>=F(j+1,12)
        assert F(2-j,3)<=h*F(2,3)
    assert F(1,10)*(1-F(1,2)**5)==F(31,320)>F(1,16)
    assert weight*(F(1,2)-F(3,8))/2==F(1,12)
    assert (F(1,6)/2)==F(1,12)
    assert 12+6*12==84
    assert 12*(1+F(2,3))*(1+F(12,2))==140
    a=(12+84+140)
    s=5000+a*(1+4*5000)
    n=F(3,10)+F(11,5)*(s+F(4,6))
    print('coefficient without coin extension',s,n,F(3,22)/n)
    assert s<=5*10**6 and n<=12*10**6
    assert F(3,22*12*10**6)==F(1,88_000_000)>F(1,10**8)

if __name__=='__main__':
    classbounds()
    prices()

def current():
    # Final 09:12 version of the appendix.
    strong=F(4,3)
    mixed=weight-(4+weight)/8
    prio=weight-4*F(1,16)-weight/4
    assert (mixed,prio)==(F(2,3),F(3,4))
    loss=1+100*strong+802*mixed+3000*prio+1000*4
    assert loss==6919 and loss<7000
    # First comparison checked by prices, including independent orientations.
    # Crude P<=3L', X<=4L', P+X<=4L'.
    assert 12+6*3+4==34
    assert 12*(1+F(2,3))*(1+F(3,2))==50
    st=5000+(4+34+50)*7000
    n=F(3,10)+F(11,5)*(st+F(4,6))
    assert st==621000 and n<1500000
    assert F(3,2*1500000)==F(1,1000000)
    print('final allowance/s/n',loss,st,n)

if __name__=='__main__':
    current()

def optional_tightening():
    # Optional strengthened third comparison. General local formula:
    # Y+D' <= 12L'+6P+X,  Z+U' <= 20L'-3X.
    # Then sum all retained counts <= 32L'+7P-X <= 53L'.
    assert 12+20+7*3==53
    assert 9*120==1080
    # First-pass unretained average margins for T in units of sigma.
    margins=[F(1,96), F(1,48), F(11,8)-weight, F(13,16)+F(9,16)-weight,
             F(7,8)+F(3,8)+F(1,6)-weight, F(1,24), F(1,100),
             F(1,64),F(1,16),F(1,20), F(1,32), F(1,12)]
    assert min(margins)>=F(1,200)
    assert F(7,3)+max((F(4,3)+F(2,3)*8)*60,F(3,4)*1080,4*200)<1000
    st=5000+53*1000
    n=F(3,10)+F(11,5)*(st+F(4,6))
    assert st==58000 and n<150000
    assert F(3,2*150000)==F(1,100000)
    print('optional strengthened s/n',st,n)

if __name__=='__main__':
    optional_tightening()
