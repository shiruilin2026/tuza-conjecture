"""Independent exact checks on the adjustments in v11 short-partner transfers.
Each check is finite arithmetic, not a proof of the structural restrictions."""
from itertools import product
from math import comb
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit('Assertions needed')

phi=lambda k: sum((Q(-1,2)**h)*comb(k,h)/(h+1) for h in range(k+1))/2
ph=[phi(i) for i in range(100)]
assert all(x==(1-Q(1,2**(i+1)))/(i+1) for i,x in enumerate(ph))
q=Q(4,3)
p=Q(1,16)
charge=[Q(2,3),Q(3,8),Q(1,8)]+[Q(0)]*97
assert all(c<=2*r for c,r in zip(charge,ph))
for i in range(3):
    for n in range(1,10): # for n>=10, 2-n/3<0
        possible=[Q(n,6),4*ph[i]-Q(n,3)]
        if i==2: possible.append(Q(n,24))
        for bad in range(n+1):
            bounds=possible[:]
            if i==1:
                if bad<n: bounds.append(Q(bad,6)+Q(n-bad,24))
                else: bounds.append(1-Q(n,3))
            assert min(bounds)<=charge[i]
print('regular grants checked')
out=[]
for kind in ['one','two','base','mark','receiver']:
    vals=[]
    for i,j in product(range(100),repeat=2):
        k=i+j
        if k>=100 or kind=='one' and j>3 or kind=='receiver' and not k: continue
        v=1-(1-p)**(k+1)
        C=5*p+v/(k+1)
        x,y=ph[i],ph[j]
        if kind=='two':
            C=3*p
            A=2*(x+y)+(2*x*y if min(i,j)>=2 else 0)
        elif kind=='receiver':
            C=5*p+(1-(1-p)**k)/k+p*(1-p)**k
            A=4*(x+y)-charge[i]-charge[j]
        elif kind=='mark':
            A=Q(10,3)*(x+y)-charge[i]-charge[j]
        else:
            if kind=='base': C-=p
            A=2*x+4*y-charge[j]
        vals.append((A+2*(v-C),i,j))
    best,i,j=min(vals)
    print(kind,'minimum at',i,j,'slack',best-q)
    assert best>=q
    out.append(int(1000*best))
assert out==[1404,1351,1373,1359,1469]
assert 2*(1-(1-p)**101-5*p-Q(1,100)-p*(1-p)**100)>q
print('regular charge rows checked:',out)

# No-request bound on the dispensable-demand deficit
# 2 - (l+1)/3 <= 2 * 2**(-l/2), trivial if l>=5.
for n in range(5):
    assert (2-Q(n+1,3))**2<=Q(4,2**n)

# Reference budget for D, normalized against one correction per single.
ref=4*Q(1,8)+q/4
assert ref==Q(5,6)
assert ref+4*Q(1,8)==q
assert ref+q/4+4*Q(1,8)/2>q # grant plain, marked J
assert q-ref-q/4==Q(1,6)
assert ref+q/4+4*Q(1,8)/2>q # one regular partner at a fan
assert 4*Q(1,2)+q/8-q>=Q(2,6) # both partners outside V
assert 1-2*ph[2]>=Q(1,3)
assert Q(1,4)+Q(3,4)*Q(1,4)>=Q(1,3)
# E present at dispensable partner: ordinary and two extra bases
assert 4*Q(1,4)+q*Q(3,8)>=q+Q(1,6)
assert 4*Q(3,16)+q*Q(5,8)>=q+Q(1,6)
# No E: surplus except one final pattern
assert 4*Q(1,4)+q*Q(1,2)>=q+Q(1,3)
assert 4*Q(3,8)+q*Q(1,4)>=q+Q(1,3)
assert 4*Q(1,4)+q*Q(1,4)==q
print('D and dispensable partner budgets checked')

# Enumerate conditional activations of the two short additions.
# A shared activation requires r opposite to u=w.
# h forces a third vertex of its own single; g uses a new vertex.
for mode1,mode2 in product(('h','g:red','g:base'),repeat=2):
    def act(mode,r,u,w,v,d):
        return {'h': w==u!=v,'g:red':r==d!=u,'g:base':u==d!=r}[mode]
    joint=0
    for r,u,w,v,z,d,e in product(range(2),repeat=7):
        joint+=u==w!=r and not (act(mode1,r,u,w,v,d) and act(mode2,r,w,u,z,e))
    assert Q(joint,128)==Q(3,16)
assert 4*Q(3,16)+q/4>1
print('joint D-D purchase checked')

# The reciprocal pair on a crossing demand a,b.
for a,b,i,j in product(range(2),repeat=4):
    if a==b: continue
    A=i==b; B=j==a
    J_a=j==a!=i; J_b=i==b!=j
    assert ((A and not J_a) or (B and not J_b)) == (A!=B)

# The last configuration in the transfer argument.
for a,b,c,d,e in product(range(2),repeat=5):
    Y=a==d!=c
    X=a==d!=b
    Z=c==e!=b
    Qe=c==e!=a
    if a!=b and d==a:
        if c==a: assert X and not Y
        elif c==e==b: assert (X or Y) and (Z or Qe) and not Z
for r_is_a,jtype in product((False,True),('fresh','H=e','J=e','J=d')):
    if jtype in ('H=e','J=d') and not r_is_a: continue
    if jtype=='J=e' and r_is_a: continue
    requests=saved=0
    for a,b,c,d,e,k,t in product(range(2),repeat=7):
        r,s=(a,b) if r_is_a else (b,a)
        A=k==s!=r
        J={'fresh':r==t!=k,'H=e':s==k!=e,'J=e':e==k!=r,'J=d':r==d!=k}[jtype]
        requests+=A and not J
        if jtype!='J=d':
            saved+=A and not J and d==a and (c==a or c==e==b)
        else:
            win=a==b==d and c==k!=a
            if win: assert not A and J and a==d!=c
            saved+=win
    assert requests==16
    assert 4*Q(saved,128)>=Q(1,6)
    print('r=a',r_is_a,jtype,'weighted gain',4*Q(saved,128))
print('PASS')
