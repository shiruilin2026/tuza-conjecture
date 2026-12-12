"""Exact rational checks for heads_direct.tex. No structural fact or
permission is inferred from the numerical checks. Standard library only.
Run python3 -B heads_direct.py.
"""
from fractions import Fraction as Q
from itertools import product
if not __debug__: raise SystemExit("Run with assertions enabled")
w=Q(4,3)

# K_b short-label grouping. For j>=3 the upper charge is already 1/2.
for j in (1,2,3):
    assert (1-Q(1,2)**j)/2<=Q(j+1,8)
assert Q(4,8)>=Q(1,9)
assert 4*Q(1,2)**4>=Q(1,9)
assert Q(1,9)<=min(Q(1,3),Q(1,4))
assert Q(1,3)-Q(1,9)>=Q(1,9)
# Priority graph Q, removing designated demands before computing the
# independent set. After j=2 drop the exponential entirely.
for j in (1,2,3):
    assert w*(1-Q(1,2)**j)*Q(3,8)-Q(2*j,9)<=Q(1,36)
    assert w*(Q(9,20)-Q(1,2)**(j+1))-Q(2*j,9)<=Q(2,45)
assert w*Q(9,20)-Q(2*3,9)<0
assert w*Q(3,8)-Q(2*3,9)<0
# Marked contacts at the single nonempty list.
assert Q(1,2)*(Q(1,2)+Q(1,2)*(Q(1,3)+Q(2,3)*Q(1,4)))==Q(3,8)
assert Q(1,2)*(Q(3,8)-Q(1,3))==Q(1,48)
# Recipient groups. For l=1,4,5 verify the radical inequality by
# squaring both sides. Use the integer lower bound for l=3.
for l in (1,4,5):
    required_power=Q(l+1,48)-Q(l+1,3)+2
    assert required_power>=0 and Q(2)**(2-l)>=required_power**2
assert (Q(4,3)-2+2*Q(3,8))/4==Q(1,48)
assert Q(7,3)-2>=Q(7,48)
assert min(Q(1,8)/3,Q(1,16)/2)>=Q(1,64)
assert Q(3,48*4)==Q(1,64)
for l in (1,2):
    assert (Q(l,48)+Q(1,16))/(l+1)>=Q(1,64)
    assert Q(l,48*(l+1))>=Q(1,96)
    full=4*Q(1,8)*(1-Q(l,4))
    d1_charge=Q(1,9)-Q(1,3)+4*Q(1,8)*Q(1,2)
    assert d1_charge==Q(1,36)
    assert min(full/2,full-d1_charge)>=Q(1,8)
    assert (Q(l,48)+Q(1,8))/(l+1)>=Q(1,18)
# Lengths 1,1,0 and two changed permission calculations.
assert min(2*Q(3,8)+w/2, 2*Q(1,8)+w, w+Q(1,24)+2*Q(1,16))>=w+Q(1,12)
assert Q(1,48)+min(2*Q(1,16),w/4)>=Q(1,12)
# Lengths m,1,0. First comparison at pattern 2.
for gain in (Q(1,6)+Q(1,8),2*Q(1,2)*Q(3,4)*Q(1,2)):
    assert Q(7,8)+Q(1,4)+gain>=w+Q(1,12)
assert Q(13,16)+Q(1,4)+Q(1,2)>=w+Q(1,12)
gains=[]
for u,v in product((1,2),(0,1)):
    gain=2*(Q(2)**(u-5)-Q(1,32))+Q(2-u,6)+Q(v,4)+Q(1-v,3)+Q(2)**(u+v-5)
    gains.append(gain)
    assert Q(13,16)+gain>=w+Q(1,12)
assert gains==[Q(5,8),Q(29,48),Q(31,48),Q(11,16)]
# Second comparison, direct permissions at the short lists.
assert min(4*Q(1,2)*Q(1,16),w*Q(1,2)*Q(1,4))==Q(1,8)
assert Q(13,16)+Q(1,8)>=Q(8,9)
assert min(w*Q(1,8),4*Q(1,2)*Q(1,8))==Q(1,6)
for first,second in product(('plain','full','tails'),repeat=2):
    credit={'plain':w*Q(1,8),'full':4*Q(1,16),'tails':4*Q(1,2)*Q(1,16)}
    gain=credit[first]+credit[second]+(Q(1,8) if first==second=='tails' else 0)
    assert gain>=Q(7,24)
assert w-Q(7,8)-Q(7,24)==Q(1,6)
assert min(Q(11,12),Q(5,6)+Q(1,4),4*Q(3,16)+w*Q(1,4),4*Q(1,8)+w*Q(3,8))>=Q(8,9)
assert w-4*Q(1,8)-w/2==Q(1,6)
assert (4+w)*(Q(1,2)-Q(15,32))/2==Q(1,12)
assert 4*Q(1,2)*(Q(3,8)-Q(1,4))==Q(1,4)
rows=[
    ('other strong',Q(1,3),w),
    ('F',Q(1,8),Q(1,4)),
    ('Q',Q(1,48),Q(2,45)-Q(1,48)),
    ('special groups with extra B',Q(1,96),-Q(1,18)),
    ('other recipients',Q(1,64),-Q(1,64)),
    ('one basic list',Q(1,48),0),
    ('P, L',Q(1,6),Q(2,3)),
    ('unretained C',Q(1,8),Q(2,3)),
    ('1,1,0 no designation',Q(1,48),0),
    ('pattern 3',Q(1,24),Q(1,6)),
    ('mutual D',Q(1,24),0),
    ('unchanged pairs with a common tip',Q(1,24),0),
    ('unretained P2/P3',Q(1,16),Q(7,16)-Q(1,6)),
    ('two regular partners',Q(1,20),Q(1,6)),
    ('other remaining fans',Q(1,6),Q(2,3)),
    ('remaining weak and repeated fans',Q(1,12),Q(4,9)),
]
for name,u,v in rows:
    print(name,'u =',u,'v =',v,'ratio =',(1+9*v)/u)
    assert 1+9*v<=60*u
print('All exceptional row bounds passed.')
