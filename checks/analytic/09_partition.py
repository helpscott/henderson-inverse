"""Symbolic coefficient test of (Q8), and an independent probabilistic evaluation."""
from collections import Counter
from itertools import product
from functools import lru_cache
from fractions import Fraction as F
from math import factorial, prod
import sys
if sys.flags.optimize:raise RuntimeError("Assertions required")

@lru_cache(None)
def partitions(mask):
    if not mask:return ((),)
    a=mask & -mask
    out=[]
    for blocks in partitions(mask^a):
        out.append((a,)+blocks)
        for j,b in enumerate(blocks):
            out.append(blocks[:j]+(a|b,)+blocks[j+1:])
    return tuple(out)
assert [len(partitions(2**k-1)) for k in range(7)]==[1,1,2,5,15,52,203]
def mob(k):return (-1)**(k-1)*factorial(k-1)
def moment_terms(mask,groups):
    # Each near group emits at most one composite mark inside this moment.
    for split in partitions(mask):
        if all(sum(bool(b&g) for b in split)<=1 for g in groups):
            yield split

def is_linked(term,groups):
    # test all nontrivial bisections of the near groups
    for bits in range(1,2**(len(groups)-1)):
        side=sum(g for j,g in enumerate(groups) if (bits >> j)&1)
        if all((b&side)==0 or (b&side)==b for b in term):return False
    return True

def validate(n):
    full=(1<<n)-1
    # Non-product distribution shared by all marks. Negative values allowed.
    weights=[2,3,5,11,13,17,19,23,29,31,37]
    rows=[tuple((7+2*i+13*j+2*i*j*i+j*j)%11-4 for i in range(n))
                        for j in range(len(weights))]
    @lru_cache(None)
    def raw(mask):
        return F(sum(w*prod(x for j,x in enumerate(row) if mask>>j&1)
                         for row,w in zip(rows,weights)),sum(weights))
    actual=sum(mob(len(t))*prod(raw(b) for b in t) for t in partitions(full))
    rawcount=killed=remain=0
    for groups in partitions(full):
        # Symbolic log of the moment polynomial via its finite log series.
        T={m:list(moment_terms(m,groups)) for m in range(1,full+1)}
        expanded=Counter()
        for outer in partitions(full):
            m=mob(len(outer))
            for parts in product(*(T[b] for b in outer)):
                term=tuple(sorted(b for p in parts for b in p))
                expanded[term]+=m
                rawcount+=1
        cross=0
        for term,coef in expanded.items():
            if not is_linked(term,groups):
                assert coef==0,(groups,term,coef)
                killed+=1
            elif coef:
                remain+=1
                # Rebuild each composite cumulant from exact moments of the
                # original, ungrouped distribution.
                cross+=coef*prod(sum(mob(len(split))*prod(raw(b) for b in split)
                                            for split in T[mask]) for mask in term)
        assert cross==actual,(n,groups,cross,actual)
    print("labels",n,"clusterings",len(partitions(full)),
          "raw terms",rawcount,"disconnected zero",killed,"surviving",remain)
    return len(partitions(full)),killed
result=[validate(k) for k in range(1,7)]
print("Total groupings and disconnected terms:",tuple(map(sum,zip(*result))))
print("All symbolic and finite-distribution checks passed.")
