"""Independent exact checks of the 4/3 nonweak and selected weak prices."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path
import re
P=Q(1,16)
L=Q(4,3)
@lru_cache(None)
def first(k,p):
    """Chance a designated vertex is first among itself and random active neighbors."""
    return sum(comb(k,j)*p**j*(1-p)**(k-j)/(j+1) for j in range(k+1))
@lru_cache(None)
def phi(i):return first(i,Q(1,2))/2

def value(k,i,t):
    j=k-i
    f=phi(i)
    g=phi(j)
    prob=1-(1-P)**(k+1)
    if t==0:
        assert j<=3
        full=2*f+4*g
        expense=P*(5+first(k,P))
    elif t==1:
        full=2*f+2*g+2*f*g
        expense=3*P
    elif t==2:
        full=2*f+4*g
        expense=P*(4+first(k,P))
    elif t==3:
        full=Q(10,3)*(f+g)
        expense=P*(5+first(k,P))
    else:
        full=4*f+4*g
        expense=P*(5+first(k-1,P)+(1-P)**k)
    return full+2*(prob-expense)
src=Path(__file__).parent/'v11'/'selection.tex'
table=src.read_text().split(r'\begin{array}{lc|rrrrr}')[-1]
assert r'\hline' in table
rows=[row for row in table.splitlines() if "Case" not in row and row.startswith(r'\text{')]
assert len(rows)==5
for t,name in enumerate(['type 1','type 2','base','marked','receiver']):
    mins=[]
    for low in range(0,100,20):
        m=min((value(k,i,t),i,k-i) for k in range(low,low+20)
              for i in range(k+1) if not (t==0 and k-i>3) and not (t==4 and k==0))
        mins.append(m)
    digits=list(map(int,re.findall('&([1-9][0-9]{3})',rows[t])))
    assert digits==[m[0]*1000//1 for m in mins]
    bottom,i,j=min(mins)
    assert bottom>L
    print(name,digits,'worst',i,j,str(bottom))
tail=2*(1-(1-P)**101-5*P-Q(1,100)-P*(1-P)**100)
assert tail>L
print('large degree lower bound',tail*10000//1,'/10000')
assert 4*Q(1,4)+L/2>L # closed
assert (4+L)*Q(1,4)==L # repeated red fans
assert 4*Q(5,16)+L/2>L # reconfiguration
assert 4*Q(1,8)+L*Q(5,8)==L # two books
assert 4*Q(1,8)+L*Q(1,8)+L/2==L # special
assert 4*Q(1,4)+L*Q(1,4)==L # one regular
assert 4*Q(1,8)+L/2+2*(1-(1-P)**2)>L # both regular
print('fan amounts pass')
# For the weak 2,2,0 identical pair with additions only on xz, the two
# basic witnesses on yz may independently receive either permission.
# z fixed zero, x and y bits determine demand crossing.
for grants in product('FP',repeat=2):
    tot=0
    for a,b,c,d in product((0,1),repeat=4):
        plain=a*int(c+d>0) if grants==('P','P') else min(a+b,c+d)
        full=a+b*int(any(lit and grant!='F' for lit,grant in zip((c,d),grants)))
        tot+=4*(1-full)+L*(1-plain)
    print('identical',''.join(grants),tot/16)
    assert tot/16>=L
# Quantify the reported j=4 shared-added-tips correction in V by
# enumerating crossing and activation bits. Distinct demands share z.
# Basic f tips are distinct. One may coincide with the basic g tip.
for coincide in (None,0,1):
    for grants in product('FP',repeat=3):
        revenue=0
        for x,y,a,b,c,d,e in product((0,1),repeat=7):
            g=c if coincide is None else (a,b)[coincide]
            fp=[lit and h!='P' for lit,h in zip((a,b),grants)]
            gp=g and grants[2]!='P'
            ff=[lit and h!='F' for lit,h in zip((a,b),grants)]
            gf=g and grants[2]!='F'
            plain=x*any(fp)+y*gp
            tail=x+y*(gf or d or e)
            head=x*(any(ff) or d or e)+y*(gf or d or e)
            if x*y and d+e==1 and not(gf or any(ff)):head-=1
            revenue+=L*(1-plain)+2*(2-tail-head)
        assert revenue/128>=L
print('j=4 two common additions pass for all 24 grant/tip options')
assert 18/(6+L)==Q(27,11)
print('nonweak checks PASS')
# Extra exact checks for the weighted costs on weak priority sets.
for i in range(4):
    assert Q(3,10)-Q(i,40)+Q(1,5*2**i)>=Q(9,20)-Q(3*i,40)
assert Q(3,10)-Q(3,40)==Q(9,20)-Q(9,40)
for j in range(1,8):
    cls=Q(2**j-1,2**(j+1))
    g=Q(j,4)-cls
    cap=Q(3,20)*(j*j//4)
    if j in (1,3):assert g>=cap
    elif j in (2,4):
        assert g>=Q(3,40)*(j//2)
        assert g+Q(3,32)>=cap
    else:
        assert g+3*(Q(j,8)-cls)>=cap
assert Q(5,3)-Q(8,3*8)==L
assert L*(Q(9,20)-Q(3,40))==Q(1,2)
assert L*(Q(5,16)-Q(9,20)+Q(6,40))==Q(1,60)
assert L*(Q(5,16)-Q(9,20)+Q(9,40))==Q(7,60)
assert Q(7,60)<=Q(1,8)
assert Q(1,60)<=Q(1,16) and Q(1,120)<=Q(1,10)
print('weak priority arithmetic PASS')
# Last table in the two-source exchange for a mixed edge.
def tri(t):return frozenset(''.join(sorted((x,y))) for i,x in enumerate(t) for y in t[i+1:])
def book(v):return tri(v[:3])|tri(v[:2]+v[-1])
def groups(rows):
    used=set()
    for g in rows.split():
        E=book(g) if len(g)==4 else tri(g)
        assert not (used&E)
        used.update(E)
    return used
for P0,groups0 in [('zatb','ruw rzt atv abz evbr'),('tazb','ruw rzt abe erv tvab')]:
    prev=groups('ruv rwz veab '+P0)
    result=groups(groups0)
    assert result-prev=={'uw','rt','er','tv'}
prev=groups('sdax seby abxy')
result=groups('dax eby say sbx')
assert result<=prev and not result&{'ds','es'}
print('priority-conflict tables PASS')
# Local request deficits (short partner).
discount=[Q(2,3),Q(3,8),Q(1,8)]+[Q()]*101
for typ,required in enumerate([1404,1351,1373,1359,1469]):
    def revised(k,i):
        j=k-i
        z=value(k,i,typ)
        if typ==1 and min(i,j)<2:z-=2*phi(i)*phi(j)
        if typ!=1:z-=discount[j]
        if typ>=3:z-=discount[i]
        return z
    m=min((revised(k,i),i,k-i) for k in range(100) for i in range(k+1)
          if not (typ==0 and k-i>3) and not (typ==4 and k==0))
    print('adjusted regular price',typ,m[1],m[2],m[0]*1000//1)
    assert 1000*m[0]//1==required
for i in range(3):assert discount[i]<=2*phi(i)
for n in range(1,7):
    for i in range(3):
        d=min(Q(n,6),4*phi(i)-Q(n,3))
        if i==1 and n==3:d=min(d,Q(2,6)+Q(1,24))
        if i==2:d=min(d,Q(n,24))
        assert d<=discount[i]
for l in range(1,5):
    assert Q(4,2**l)>=(2-Q(l+1,3))**2
print('short partner prices PASS')
# Extra priority sets and one exterior option with few marks.
assert 4*Q(1,8)+L*(Q(1,2)+Q(1,4))>=L
assert 4*(Q(1,8)+Q(1,2)*Q(1,12))+L*Q(1,2)==L
# Precisely one unused demand crossing with exterior option inactive.
# Orient its bits as 0,1. A reserve block has three other free bits,
# and the additional mark at a different block has a fair activation bit.
q=Q()
for color in product((0,1),repeat=3):
    for extra in [0,1]:
        if color.count(0)<=1:q+=Q(1,64)*(Q(1,3) if extra else 1)
assert q==Q(1,12)
for w in [6,7,9]:
    # Linear comparison on a, s, D, d, b, deltaF and deltaP.
    R=(1,3,1,w,-1,0,0)
    F=(3,Q(5,2),-Q(1,2),0,0,-1,0)
    A=(3,Q(5,2),0,0,0,0,-1)
    coeff=tuple(2*x+4*y+L*z for x,y,z in zip(R,F,A))
    assert coeff==(18,18+L,0,2*w,-2,-4,-L)
    assert 18/(6+L)==Q(27,11)
    assert (18-2*w)/(6+L)==Q(27-3*w,11)
    print('weighted comparison w=',w,'PASS')
assert Q(13,5)-Q(27,11)==Q(8,55)
assert Q(8,3)-Q(27,11)==Q(7,33)
