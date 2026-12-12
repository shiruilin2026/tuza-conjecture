"""Read the new reduction witnesses independently of the original verifier.
Only the degree-ten decoder is shared with general.py.
"""
from itertools import combinations
from collections import Counter
from pathlib import Path
import gzip

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
home = Path(__file__).resolve().parent

def pairs(s):
    assert len(s) % 2 == 0
    out = {frozenset(s[i:i + 2]) for i in range(0, len(s), 2)}
    assert 2 * len(out) == len(s) and all(len(e) == 2 for e in out)
    return out

def tri(a, b, c):
    return {frozenset(e) for e in ((a,b), (a,c), (b,c))}

def check(s, graph, packing, cover, diamond):
    E = pairs(graph)
    centers = set(s)
    assert centers <= set(graph)
    C = pairs(cover)
    assert C <= E
    packed = set()
    assert len(packing) % 3 == 0 and packing
    for i in range(0, len(packing), 3):
        T = tri(*packing[i:i+3])
        assert T <= E and not T & packed
        packed.update(T)
    assert all(t & centers or t in C for t in packed)
    H = {u: {v for v in set(graph)-{u} if frozenset([u,v]) in E} for u in centers}
    for u in centers:
        for a,b in combinations(H[u],2):
            if frozenset([a,b]) in E:
                assert tri(a,b,u) & C
    twice = 2 * (len(packing) // 3)
    if diamond == "-":
        assert len(C) < twice
        return "strict"
    assert len(C) == twice and len(set(diamond)) == 4
    assert not set(diamond) & centers
    a,b,c,d = diamond
    assert tri(a,b,c) | tri(a,b,d) <= E - packed
    cd = frozenset([c,d])
    assert cd not in E - packed
    assert s != 'vw' or cd in packed or any(cd <= N for N in H.values())
    return "diamond"

def run():
    from general import candidates
    total = Counter()
    for kind in ("eight", "nine", "full", "ten"):
        with gzip.open(home/(kind+".gz"),'rt',encoding='ascii') as data:
            count = Counter()
            if kind == "ten":
                for (s,g),line in zip(candidates(),data,strict=True):
                    count[check(s,g,*line.split())] += 1
            else:
                for line in data:
                    fields = line.split()
                    if kind != "full":
                        fields.insert(0,"vw")
                    count[check(*fields)] += 1
            print(kind, sorted(count.items()))
            total.update(count)
    print("Direct certificates verified", sum(total.values()), sorted(total.items()))
    assert sum(total.values()) == 5197+354+1378+38242

if __name__ == "__main__":
    run()
