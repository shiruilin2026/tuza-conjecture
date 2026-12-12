"""Exact independent checks for the two regular estimates (69 and 60).
Run python3 -B sixty.py. Requires only the Python standard library.
"""
from fractions import Fraction as F

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

LIMIT = 160
K = 8
p = F(13, 200)
q = 1 - p
delta = F(2, 3) - 10 * p
assert delta == F(1, 60)
assert LIMIT**2 * q**LIMIT < 1 and (LIMIT + 1)**2 * q < LIMIT**2
assert 1 + 9 * (-delta + F(6, LIMIT**2)) < 60 * delta

# Compute the binomial averages by iterating fair-coin averaging.
shearer = [F(1)]
for i in range(1, LIMIT):
    shearer.append((1 + i * (i - 1) * shearer[-1]) / (1 + i*i))
    assert shearer[i] >= F(1, i + 1)
    assert shearer[i] <= shearer[i - 1]
    if i >= 2:
        assert shearer[i] + shearer[i - 2] >= 2 * shearer[i - 1]

def half_averages(values):
    output = []
    while values:
        output.append(values[0] / 2)
        values = [(x + y) / 2 for x, y in zip(values, values[1:])]
    return output

psi = half_averages(shearer)
phi = half_averages([F(1, i + 1) for i in range(LIMIT)])
assert all(x == F(2**(i+1)-1, (i+1)*2**(i+1)) for i, x in enumerate(phi))
assert 5 * shearer[K] > 1
for d in range(LIMIT):
    for b in range(d + 1):
        assert max(F(0), 1 - F(b, K)) * shearer[d - b] >= shearer[d] - F(b, K)*shearer[K]

# Conditional charges of short requests, including a pair deleted on heads.
assert (F(1,2) + F(1,4*K) + F(3,4)) / 2 == F(41,64) < F(2,3)
assert F(3,4) < F(8,9)
assert 2*psi[2] == F(3,5) and 2*psi[1] == F(3,4)
def c(i): return (F(2,3), F(1,3), F(1,8), 0)[min(3,i)]
def cp(i): return (F(1,9), F(1,12), 0)[min(2,i)]
for i in range(3):
    assert F(7,2)*phi[i]-c(i) >= F(1,i+1)
    assert F(3,2)*phi[i]-cp(i) >= F(1,2*(i+1))
    for m in range(7):
        if (i,m) == (1,3):
            assert F(1,6)+F(2,24) <= c(i)
            assert 4*(F(1,4)+F(1,32))-1 <= c(i)
        else:
            assert min(F(m, 24 if i==2 else 6), 4*psi[i]-F(m,3)) <= c(i)
        assert min(F(m,36), 2*phi[i]-F(2*m,9)) <= cp(i) or i>=2
    # The all-request upper bounds decrease further beyond m=6.
    assert 4*psi[i]-2 <= 0 and 2*phi[i]-F(12,9) <= 0

def evaluate(heading):
    best = {}
    for k in range(LIMIT):
        v_k = 1 - q**(k + 1)
        C = 5*p + v_k / (k + 1)
        costs = {"one": C, "two": 3*p, "base": C-p, "marked": C}
        if k:
            costs["receiver"] = 5*p + (1 - q**k)/k + p*q**k
        extra = max(F(0),1-k*shearer[K]/2)/(2*K) if heading == 60 else 0
        for i in range(k + 1):
            j = k-i
            x,y = phi[i],phi[j]
            X,Y = psi[i],psi[j]
            # A_h, A_t, c_*, c'_*
            entries = {
                "two": (2*(X+Y)+extra, 2*(x+y)+phi[k], 0, 0),
                "base": (2*X+4*Y, 2*x+4*y, c(j), cp(j)),
                "marked": (4*(X+Y), 3*(x+y), c(i)+c(j), cp(i)+cp(j)),
            }
            if j <= 2:
                entries["one"] = entries["base"]
            if k:
                entries["receiver"] = (4*(X+Y),4*(x+y),c(i)+c(j),cp(i)+cp(j))
            for case,(H,T,a,b) in entries.items():
                z = 2*(v_k-costs[case])
                u = z + (H+T)/2 - a - F(4,3)
                v = F(4,3) - z - T/2 + b
                assert isinstance(u,F) and isinstance(v,F)
                assert u>0 and 1+9*v<=heading*u, (case,i,j)
                mn,mx,gap = best.get(case, ((999,0,0),(-999,0,0),(999,0,0)))
                best[case] = (min(mn,(u,i,j)),max(mx,((1+9*v)/u,i,j)),min(gap,(heading*u-1-9*v,i,j)))
    print("regular comparison",heading)
    for case in ("one","two","base","marked","receiver"):
        m,M,gap=best[case]
        print(case, "floor(1000 min u)", 1000*m[0]//1, "at", *m[1:],
              "ceil(max ratio)", -((-M[0])//1), "at", *M[1:],
              "floor(1000 min gap)", 1000*gap[0]//1, "at", *gap[1:])

if __name__ == "__main__":
    print("rho",p,"eta",delta,"K",K,"f(K)",shearer[K])
    print("independent averaging, convexity, requests and tail passed")
    evaluate(69)
    evaluate(60)
    print("PASS")
