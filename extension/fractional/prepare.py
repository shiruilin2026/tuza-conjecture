# Generate the exceptional order-17 triangle cases, verify the
# triangle-free order-17 lemma, and form the two order-25 unions.
from itertools import combinations as comb

def read(name):
    for row in open(name):
        yield list(map(int,row.split()[1:]))
def put(g,i,j):
    assert i!=j and not (g[i]>>j&1)
    g[i]|=1<<j
    g[j]|=1<<i
def stable(g,ss):
    s=sum(1<<i for i in ss)
    return not any(s&g[i] for i in ss)
def bad(g):
    return not any(stable(g,s) for s in comb(range(len(g)),5))
def base():
    for r in read('sub11.txt'):
        for x in (-1,14,*range(11)):yield r,x
    for g in read('r10.txt'):
        for ne in comb([i for i in range(10) if g[i].bit_count()<3],4):
            if stable(g,ne):
                h=g+[0]
                for i in ne:put(h,i,10)
                if bad(h):yield h,10
def target(g,x):
    for y in range(14,17):
        if g[y].bit_count()>3+(y==x):return
    if x>=0:
        for i in list(range(11))+[11,12,13,14,15,16]:
            if g[i].bit_count()!=3+(i==x):return
    yield g
def attach(g,x,i):
    if i==11:
        yield from target(g,x)
        return
    k=3+(i==x)-g[i].bit_count()
    if k<0:return
    for r in range(0 if x<0 else k,k+1):
        for nbr in comb([y for y in range(14,17) if g[y].bit_count()<3+(y==x)],r):
            h=g.copy()
            for y in nbr:put(h,i,y)
            yield from attach(h,x,i+1)
with open('t17.txt','w') as out:
    count=[0]*4;rows=[0]*4
    for r,x in base():
        i=0 if x<0 else 1 if x==14 else 2 if r[x].bit_count()==4 else 3
        rows[i]+=1
        for m in range(8):
            g=r+[0]*6
            for j in range(3):
                put(g,11+j,11+(j+1)%3)
                put(g,11+j,14+j)
                if m>>j&1:put(g,14+j,14+(j+1)%3)
            for h in attach(g,x,0):
                print(17,*h,file=out);count[i]+=1
    print('bases',rows,'t17',count)

cases=0
for g in read("r16.txt"):
    for v in comb([i for i in range(16) if g[i].bit_count()<3],4):
        if not stable(g,v):continue
        cases+=1
        assert any(stable(g,q) for q in comb(sorted(set(range(16))-set(v)),6))
print("independent four-neighbor attachments at order 17",cases)
assert cases>0
with open("h25.txt","w") as out:
    for x in read("sub11.txt"):
        for y in read("sub14.txt"):
            print(25,*x,*[z<<11 for z in y],file=out)

# Order 31 reduction. A connected component of order 19 and deficiency
# three would have independent degree-two vertices in the needed case.
connected=0
for g in read("h19.txt"):
    if 57-sum(row.bit_count() for row in g)!=3:continue
    seen=1
    while True:
        old=seen
        for i in range(19):
            if seen>>i&1:seen |= g[i]
        if seen==old:break
    if seen!=(1<<19)-1:continue
    connected+=1
    assert not stable(g,[i for i,row in enumerate(g) if row.bit_count()==2])
assert connected==1
print("connected order 19 with deficiency three and independence at most seven",connected)
