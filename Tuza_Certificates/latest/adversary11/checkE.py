"""Exact arithmetic supplementary test for the stability continuation.

The structural exclusions, independence of specified distinct vertex bits,
and permissions are hypotheses here, not consequences of this computation.
No numerical floating-point quantity is used.
"""
from fractions import Fraction as F
from itertools import product

def probability(n,pred):
    return F(sum(bool(pred(*v)) for v in product((0,1),repeat=n)),1<<n)

def price(full,plain):
    return 4*full+F(4,3)*plain

def gt(x,y=F(4,3),d=F(1,1000)):
    assert x-y>=d, (x,y,d)

# E' absent. Compare 1/3 with 2(1-2^(-l/2))-l/3 exactly by squaring.
for l in range(1,10):
    rhs = 2-F(l+1,3)
    if l==2:
        assert F(4,2**l)==rhs**2
    else:
        assert rhs+F(1,100)<=0 or F(4,2**l)>(rhs+F(1,100))**2
# For l>=6, 2-(l+1)/3<0.
# l=2 with unconstrained c,d and crossing ab, the variables k,t are
# respectively a tip and its additional test bit. Allow both bit choices
# relative to a. The second request need not be independent.
for ktest,ttest in product((0,1),repeat=2):
    saving=probability(6,lambda a,b,c,d,k,t:
       a!=b and k==a^ktest and t==a^ttest and a==c==d)
    assert saving==F(1,32)
exception=probability(5,lambda a,b,c,d,k: a==b==d and a!=c==k)
assert exception==F(1,16)
gt(F(3,16),F(1,6))
gt(price(F(3,8),F(1,4)),F(5,3))
# E' present, further basic contact at ac, both variants for Y.
for y_is_red_at_c in (True,False):
    saving=probability(6,lambda a,b,c,d,e,k:
       a==b!=c==e and d!=(c if y_is_red_at_c else a) and k!=b)
    assert saving==F(1,32)
gt(price(F(3,16), F(5,8)),F(3,2))           # only W and E'
gt(price(1-F(1,4)-F(7,16),F(3,8)),F(3,2))   # third at bc
gt(price(F(1,4)+saving/2,F(3,8)),F(3,2))      # third at ac
gt(price(F(1,4)+F(1,16),F(3,8)),F(3,2))      # third at ab, mark
assert price(F(1,4),F(3,8))==F(3,2)           # X1
# Tail probability q=r=1. g endpoints fixed 0,1. K meets g at 0. The
# other block may meet it at 0 (no extra shared vertex), or 1 (at most
# one extra shared vertex). Average over K and K' bits, conditioned on
# g crossing and its exterior contact being inactive.
for endpoint,shared in [(0,False),(1,False),(1,True)]:
    tot=F(0)
    for x,y,z,t,u,v in product((0,1),repeat=6):
        if x+y+z<2: continue
        if shared: u=x
        if t!=endpoint or t+endpoint+u+v==2: tot+=1
        else: tot+=F(1,3)
    assert tot/64>=F(17,48)
assert 2*F(1,4)*(F(17,48)-F(1,3))==F(1,96)
# Equal-red group margins per vertex.
margins=[]
for j in range(2,10):
    c=(1-F(1,2**j))/2
    if j<8:
        g=F(j,4)-c
        extra=0
        if j in (2,4): extra=F(3,32)
        if j>=5: extra=3*(F(j,8)-c)
        gap=g+extra-F(3,20)*(j*j//4)
        if j in (2,4): gap=min(gap,g-F(3*j,80))
        assert gap>=F(1,80)
        margin=F(4,3)*gap/j
    else:
        margin=price(F(1,4)-c/j,F(1,2)-c/j)-F(4,3)
    margins.append(str(margin))
    assert margin>=F(1,1000)
print('Equal-red margins for 2 through 9:',margins)
# Priority incidence slack. Subtract 1/120 per B0 and replace B0 by
# p0+m+(D0+z0)/2 in the negative coefficient -1/40.
assert F(1,16)-F(1,40)>0 and F(1,10)-F(1,80)>0
assert F(1,8)-F(7,60)==F(1,120)
assert F(4,3)*F(1,4)*F(1,20)==F(1,60)
assert max(9*120,4*10,2*1000,60)<=3000
# Appendix version of 12 December 2026, after three comparisons replaced
# the sequential argument. Check all three permission counts and the
# pessimistic number of D1 transfers, with independent fair grant coins.
for name, row in [('P2',[F(4,3),F(3,2),F(5,2)]),
                  ('P3',[F(4,3),F(3,2),F(7,3)])]:
    means=[]
    for shared in range(3):
        unshared=2-shared
        gains=[]
        for bits in product((0,1),repeat=shared):
            full=unshared+sum(bits)
            gains.append(row[full]-F(4,3)-F(unshared,6))
        means.append(sum(gains)/len(gains))
    assert min(means)>=F(1,3)
    print(name,'minimum surpluses by number shared',*[str(x) for x in means])
assert min(F(1,2)-F(1,6),F(1,2)*F(1,2))==F(1,4)
# First-pass ledger.
assert 100+802+3000+1000==4902
assert 1+100*F(4,3)+802*F(2,3)+3000*F(3,4)+1000*4==6919
# The second and third comparisons. All j>=3 are linear.
for j in range(8):
    h=F(1,2**j) if j<=2 else F(j-2,3)
    assert h>=F(1+j,12)
    assert F(2-j,3)<=F(2,3)*h
assert F(1,3)>F(1,12)
assert 12*(1+F(3,2))+4==34
# Average degree four and one basic spoke partner.
avg=(1-F(1,32))/10
assert F(4,3)*avg>F(1,12)
assert F(4,3)*F(1,8)/2==F(1,12)
assert 12*(1+F(2,3))*(1+F(3,2))==50
assert 4+34+50==88
assert 5000+88*7000==621000
assert F(3,10)+F(11,5)*(621000+F(4,6))<=1500000
assert F(3,2*1500000)==F(1,10**6)
# Optional sharper first-pass comparison. B0<=p0+m+(z0+D0)/2.
assert F(1,16)-F(4,120)-F(1,40)>0
assert F(1,10)-F(2,120)-F(1,80)>0
assert F(1,10)-F(4,120)>0
assert max(9*60,768,100)+2==770
assert max(F(20,3)*60,F(3,4)*768,4*100)+F(7,3)<=579
assert 770+88*579==51722
assert F(3,10)+F(11,5)*(51722+F(4,6))<=115000
assert F(3,2*115000)>F(1,10**5)
print('All numerical tests passed.')
# Explicit lower margins for the sharper allowance in improve.tex.
def margin(full,plain,extra=0):
    return price(F(full),F(plain))+extra-F(4,3)
RHO=F(1,16)
regular_long=2*(1-(1-RHO)**101-5*RHO-F(1,100)-RHO*(1-RHO)**100)
assert min(F(1351,1000),regular_long)>=F(27,20)
assert F(27,20)-F(4,3)==F(1,60)
rows={}
rows['other_fans']=[
    margin(F(1,3),F(1,3)),margin(F(1,4)+F(1,64),F(1,4)+F(1,64)),
    margin(F(3,8),F(5,8)),margin(F(5,16),F(1,2)),2-F(4,3),
    F(7,6)+2*(1-F(15,16)**2)-F(4,3),F(13,6)-F(2,6)-F(4,3)]
rows['P_L_small_C']=[F(1,6),F(1,16)]
rows['at_most_one']=[
    margin(F(1,8),1),margin(F(3,32),F(3,4)),margin(F(1,4),F(1,2)),
    margin(F(1,8),F(5,8),F(1,16)),2*F(1,4)*(F(17,48)-F(1,3))]
rows['110']=[
    margin(F(3,16),F(1,2)), # different, h option
    margin(F(1,16),F(5,8),F(1,4)+F(1,6)),
    margin(F(1,16),F(5,8),F(1,2)),
    margin((F(1,4)+F(1,64))/2,F(5,8)),
    margin(F(1,8),F(5,8),F(1,16)),
    margin(F(3,16),F(1,2)),margin(F(1,8),F(1,2),F(1,4)),
    margin(F(1,8),F(1,2),F(1,3)),margin(F(11,64),F(1,2)),
    margin(F(3,32),F(3,4)),margin(F(1,16),F(1,2),F(11,24))]
rows['m10']=[
    margin(F(1,4),F(3,8)),margin(F(5,16),F(1,4)),margin(F(3,8),F(1,4)),
    F(7,8)+F(1,4)+F(2,8)-F(4,3), F(13,16)+F(1,4)+F(1,2)-F(4,3),
    F(13,16)+F(9,16)-F(4,3), F(7,8)+F(1,2)-F(4,3),
    F(7,8)+F(3,8)+F(1,6)-F(4,3)]
for u,v in product((1,2),(0,1)):
    actual=2*(F(2)**(u-5)-F(1,32))+F(2-u,6)+F(v,4)+F(1-v,3)+F(2)**(u+v-5)
    assert actual>=F(9,16)
rows['three_or_220']=[
    margin(F(1,4),F(3,8)),margin(F(1,8),F(3,8),F(1,2)),
    margin(F(3,16),F(1,4),F(1,3)), F(1,64),price(F(1,32),F(1,32))]
rows['short']=[F(1,3)+F(1,4)-F(1,2),F(1,4),(F(13,12)-1)/2]
rows['recipients']=[
    margin(F(3,16),F(5,8))-F(1,6), margin(F(5,16),F(3,8))-F(1,6),
    margin(F(1,4)+F(1,64),F(3,8))-F(1,6),F(1,48),F(1,100),F(1,8)]
for (label,values),denom in zip(rows.items(), [20,16,96,48,24,64,24,100]):
    assert min(values)>=F(1,denom)>=F(1,100)
    print(label, 'lower checked margin',min(values))
assert F(4,3)/(80*7)>F(1,768)
assert F(1,27)>=F(1,768)
print('Sharper ledger passed.')
