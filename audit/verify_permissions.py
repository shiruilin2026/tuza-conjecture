"""Enumerate the bit events at the exceptional boundaries, using exact weights.
These tests assume the geometric exclusions proved in the manuscript.
Run with python3 -B verify_permissions.py.
"""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

def bits(n):
    return product((0, 1), repeat=n)

def chance(seq):
    seq=list(seq)
    return F(sum(seq),len(seq))

# A paired activation tests one matching red and one third bit.
A = lambda a,b,c: a==b!=c
assert chance(A(a,u,x) and not A(a,u,y) for a,x,y,u in bits(4))==F(1,8)
assert chance(A(a,u,x) and A(a,u,y) for a,x,y,u in bits(4))==F(1,8)
print("Paired sole and joint activations",F(1,8))

# In a length-three list with specified crossing bits the tests on the tips
# can each demand either bit. Check every orientation and both basic tips.
for parity in bits(3):
    events=[]
    for a,b,c,d,e in bits(5):
        active=tuple(a!=b and t==(a^p) for t,p in zip((c,d,e),parity))
        events.append(active)
    for needed in [(1,0,0),(0,1,0),(1,1,0)]:
        assert chance(t==needed for t in events)==F(1,16)
print("Sole and joint savings on a length-three list",F(1,16))

# One or two distinct exterior additions on the first g list, with a sole J
# at the receiving g. The added red au is paid by the issuing A contact.
for count in (1,2):
    for parity in bits(count+1):
        outcomes=[]
        for a,u,c,z,d,*outs in bits(5+count):
            if not (a==u!=c==z):
                outcomes.append(False)
                continue
            # Conditioning on the common four bits leaves each tested bit fresh.
            outcomes.append(d!=(a^parity[0]) and
                            all(t!=(a^p) for t,p in zip(outs,parity[1:])))
        assert 2*chance(outcomes) >= F(1,32)
print("Additional red merger on heads",F(1,32))

# A block with fixed incident bit x buys a given active mark with certainty
# on a 2:2 split, and with probability one third otherwise. The reserve
# block K uses a=0. K' may use b=1 and share a remaining vertex with K.
def reserve(attachment, overlap):
    weights=[]
    for y,z,t,u,v,w0 in bits(6):
        w=y if overlap else w0
        # If one vertex in K belongs to K', it cannot support a reserve.
        k_match=sum(s==0 for s in (y,z,t))
        active=sum(s==0 for s in ((z,t) if overlap else (y,z,t)))
        if active==0 or k_match==1:
            first=F(1)
        elif active==1:
            first=F(1,3)
        else:
            first=F(0)
        second=F(1) if u!=attachment or u+attachment+v+w==2 else F(1,3)
        weights.append(first*second)
    return chance(weights)
block_cases=[reserve(0,False),reserve(1,False),reserve(1,True)]
assert min(block_cases)>=F(3,8)
print("One-list omissions under the three block intersections",*block_cases)

# In a mixed group condition on a=c=d != b. The requesters use distinct
# tip bits, and one additional test at a vertex outside a,b,c,d. Allow the
# tests to share bits with each other and even with the other requester's tip.
for n in (1,2):
    mn=F(1)
    for extra in product(range(2*n),repeat=n):
        if any(extra[j]==j for j in range(n)):continue
        for parity in bits(2*n):
            no_request=chance(not any(s[j]==parity[j] and s[extra[j]]==parity[n+j]
                                        for j in range(n)) for s in bits(2*n))
            mn=min(mn,no_request)
    assert mn>=1-F(n,4)
    print("Least conditional probability of no original request",n,mn)
# A new opposite short requester has one extra fresh test before
# conditioning on any original request. It can lose at most 1/4 weighted.
for required in (0,1):
    assert 4*chance(a==d==c!=b and t==required for a,b,c,d,t in bits(5))==F(1,4)

# Force active requests before the independent-set decision. Reproduce
# the vertex expectation by enumerating crossings, including degree zero.
for i in range(10):
    for j in range(1,4):
        weight=chance((F(3,5)-F(sum(s[:i]),10)+F(2,5)*int(not any(s[:i])))
                      *int(not any(s[i:])) for s in bits(i+j))/2
        original=F(3,10)-F(i,40)+F(1,5*2**i)
        assert weight==original/2**j
        spent=F(9,20) if i==0 else original
        assert F(4,3)*(spent-weight)-F(2*j,9)<=F(2,45)
print("Q request charge cap",F(2,45))

# Cover cost for the page matching, and retained request costs for
# two types of long designation plus the original short requesters.
for j in range(1,11):
    assert chance(any(t) for t in bits(j))/2<=F(j+1,8)
for j,k,l in product(range(9),repeat=3):
    payments=max(0,1-F(j+2*k+l,4))+F(max(0,j-2),3)+F(k,3)+F(l,4)
    assert payments>=F(j+1,9)
assert F(1,3)>F(1,9)
print("Retained long-edge inequalities passed")

# Common use of the two comparisons.
assert F(4,3) - F(7,8) - (F(1,8)+F(1,6)) == F(1,6)
assert (1+9*F(1,6))*24 == 60
size=F(9+60)
factor=F(3,10)+F(11,5)*size
assert factor==F(1521,10)
ratio=F(27,11)-F(3,22)/factor
assert ratio==F(1244,507)
print("s/R0",size,"n/R",factor,"t/n",ratio)
print("PASS")
