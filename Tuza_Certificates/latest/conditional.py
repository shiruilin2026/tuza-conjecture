"""Notebook calculation for K and O only. No universal inference."""
from fractions import Fraction as Q
from itertools import product
if not __debug__:raise SystemExit("Enable assertions")
for j in range(1,13):
    no=sum(not any(bits) for bits in product(range(2), repeat=j))
    c=(1-Q(no,2**j))/2
    assert c<=(j+1)*Q(1,8)
# For j>=3, (j+1)/8>=1/2, so the test extends to every j.
assert Q(3+1,8)==Q(1,2)
# An upper bound of (N+M)/8 for singleton charges uses coefficient
# 1/8 for each member and each matched member. Long charges use N/2-M/8.
assert Q(1,8)+Q(1,2)==Q(5,8) and Q(1,8)-Q(1,2)**3==0
assert Q(1,4)/2==2*Q(1,8)/2==Q(1,8)
lam=Q(4,7)
assert (4+lam)*Q(3,8)==2-lam/2
assert (14+3*lam)/(6+lam)==Q(55,23)<Q(12,5)
print("Restricted K,O calculation only. Price 3/8 per cut and coefficient 55/23.")

