"""Final linear comparison, scalar obstruction, and near-equality calculations.
All rows are symbolic, using Python's exact rational field. A vector of
feasible numbers is not claimed to come from any particular graph.
"""
from fractions import Fraction as Q
from itertools import product
if not __debug__:
    raise SystemExit("Use assertions")
q=Q(4,3)
F=(3,Q(5,2),-Q(1,2),0,0,-1,0,-Q(1,2))
P=(3,Q(5,2),0,0,0,0,-1,0)
for m in [9,7,6]:
 # Coordinates a,s,D,d,b,df,dp,r. df excludes extra release r/2.
 R=(1,3,1,m,-1,0,0,0)
 row=tuple(2*x+4*y+q*z for x,y,z in zip(R,F,P))
 assert row==(18,18+q,0,2*m,-2,-4,-q,-2)
 assert 6+q==Q(22,3)
 assert Q(54,22)==Q(27,11)==Q(5,2)-Q(1,22)
 assert Q(3*(18-2*m),2)==27-3*m
 print("residual factor",m,"upper bound for 11t: 27n -",(27-3*m),"d - 3r - 3E/2")
assert Q(13,5)-Q(27,11)==Q(8,55)
assert Q(8,3)-Q(27,11)==Q(7,33)
assert 13-5*Q(27,11)==Q(8,11)
assert 5*Q(9,11)==Q(45,11)
# Universal target 12/5 with the w=6 comparison.
assert (54-22*Q(12,5))/3==Q(2,5)
assert Q(54-22*2,3)==Q(10,3)
# Near equality losses.
rho=Q(1,16)
tail=2*(1-(1-rho)**101-5*rho-Q(1,100)-rho*(1-rho)**100)
assert min(tail,Q(1351,1000))>=q+Q(1,60)
assert Q(7,6)+2*(1-(1-rho)**2)>=q+Q(1,20)
assert 2-q==Q(2,3) and Q(5,3)-q==Q(1,3)
def dot(x,y):return sum(a*b for a,b in zip(x,y))
for s in range(5,9):
 n=11; a=11-s
 D=16-2*s
 b=d=r=0
 df=Q(s,2)-2
 dp=6-Q(s,2)
 assert 0<=D<=a and min(df,dp)>=0
 v=(a,s,D,d,b,df,dp,r)
 assert 2*b+4*df+q*dp==q*s
 assert dot(R,v)==dot(F,v)==dot(P,v)==27
 print("scalar relaxation at n=11, a s D d b df dp r:",*v)
# Minimum uniform local price if only the plain weight varies.
for lam,target in [(Q(4,3),Q(27,11)),(Q(2,3),Q(12,5)),(Q(0),Q(7,3))]:
 assert (14+3*lam)/(6+lam)==target
 print("lambda",lam,"price",2-lam/2,"numerical bound",target)
# Four possibilities in the 2,1,0 common-additions calculation.
for u,v in product([1,2],[0,1]):
 gain=2*(Q(2)**(u-5)-Q(1,32))+Q(2-u,6)+Q(v,4)+Q(1-v,3)+Q(2)**(u+v-5)
 assert gain>=Q(9,16)>Q(25,48)
# Uniform matched-pair protection with one reserve and one separate extra mark.
for shared in (None,1):
 # Specified bits at the two terminals of g are opposite. Reserve vertex is 0.
 # Special case with exactly one shared nontip vertex. If present the extra
 # bit is at index 0 of K; its demand endpoint must then be 1.
 count=prob=Q(0)
 for x,y,z,a,b in product([0,1],repeat=5):
    if (x,y,z).count(0)>1: continue
    count+=1
    if shared is None: paid=Q(1) if a==b==1 else Q(1,3)
    else: paid=Q(1) if x==a==0 else Q(1,3)
    prob+=paid
 assert prob/count>=Q(5,12)
 assert Q(1,4)*Q(1,2)*(Q(1,2)+prob/count/2)>=Q(17,192)
print("linear comparison and optional local refinement passed")
