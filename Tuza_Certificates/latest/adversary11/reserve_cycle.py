"""Finite check of the abstract list problem with a reserve strong single.

B = basic option, R = marked reserve in one of two inputless blocks,
O = other marked reserve, M = one full base contact, F = fixed fan tip.
For each demand the symbols name distinct options, including repeated Bs
or Rs. Disallowed adjacent pairs can be any matching: equality of tips
is a matching, and a common block between two marks can matter only
through a shared terminal. In the latter case the two involved options
cannot have a different tip conflict at that terminal. We separately
forbid adjacent O-O and all M-O selections. An input cannot be requested
in a block of an R, and at most one M is ever used. This deliberately
overstates the restrictions, including the matching possibilities.

This is a finite robustness test of the list model. Its application to
a packing needs the reductions in the text, including the exceptional
six-witness accounting if a base input equals a witness spoke.
"""
from itertools import product, permutations
from functools import reduce
from operator import and_
from collections import Counter

PAIR = {'F': ('F', 'BBB'), 'N': ('BB', 'BB'),
        'O': ('BO', 'BB'), 'M': ('BM', 'BB'), 'R': ('RR', 'BBB')}
SHAPES = [(typ, flip, ordered if not flip else ordered[::-1])
          for typ, ordered in PAIR.items() for flip in (0, 1)]

def matchings(a, b):
    if a == b == 'F':
        yield ()
    elif len(a) <= len(b):
        for perm in permutations(range(len(b)), len(a)):
            yield tuple(enumerate(perm))
    else:
        for matching in matchings(b, a):
            yield tuple((y, x) for x, y in matching)

def check(rows, cycle=True):
    n = len(rows)
    edges = [(i, (i+1) % n) for i in range(n - int(not cycle))]
    support = [Counter() for e in edges]
    weight = 1
    for seq in product(*(range(len(row)) for row in rows)):
        word = ''.join(row[k] for row,k in zip(rows,seq))
        if word.count('M') > 1 or ('M' in word and 'O' in word):
            continue
        if any(word[i] == word[j] == 'O' for i,j in edges):
            continue
        for (i,j), table in zip(edges,support):
            table[seq[i],seq[j]] |= weight
        weight <<= 1
    tests = []
    for (i,j),table in zip(edges,support):
        tests.append([(weight-1)^sum(table[e] for e in match)
                      for match in matchings(rows[i],rows[j])])
    count, minimum = 0, weight
    for allowed in product(*tests):
        assignments = reduce(and_, allowed)
        if not assignments:
            raise AssertionError((rows,cycle,allowed))
        count += 1
        minimum = min(minimum, assignments.bit_count())
    return count,minimum

if __name__=='__main__':
    for cycle in (True,False):
        tally = Counter()
        min_assignments = 10**6
        for t,flip,side in SHAPES:
            for u,flop,other in SHAPES:
                if cycle:
                    rows = ('BBB','RR')+side+other
                elif t == 'R' or u == 'R':
                    rows = side+other
                else:
                    continue
                count,minimum=check(rows,cycle)
                tally.update(shapes=1, maximal_obstructions=count)
                min_assignments=min(min_assignments,minimum)
        print('cycle' if cycle else 'path',dict(tally),
              'minimum feasible assignments', min_assignments)
