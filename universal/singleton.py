"""Exact prices for the alternative singleton-group hypothesis."""
from fractions import Fraction as F
if not __debug__: raise SystemExit("Run with assertions enabled.")
for m in range(3):
    prices=[]
    for j in range(8):
        q=F(3,4) if m+j<=1 else F(1)
        eta=(F(1,2)**(j//2)+F(1,2)**((j+1)//2))/2
        price=q*F(1,2)**m*(96*eta+16*F(1,2)**j)+10*j+32*m
        prices.append(str(price))
        assert price>=64
    print('m =',m,'prices by j =', ' '.join(prices))
assert 2*32>=64 and 7*10>=64
assert 56+192*F(1,8)==80
assert 56+2*192*F(1,8)*F(1,2)==80
print('PASS')
