"""Exact finite conditioning check for the separate D-rate note, using 7 cells.
States: empty, occupied at 1/4, occupied at 3/4. Hard minimum distance = 1.
All fields are rational activity multipliers. This does not test a limit.
"""
from fractions import Fraction as Q
from itertools import product
from collections import defaultdict
from functools import cache
from math import prod
assert __debug__
N=7
states=[v for v in product(range(3),repeat=N)
        if all((a,b)!=(2,1) for a,b in zip(v,v[1:]))]
def pts(v):
    return tuple(4*i+(2*s-1) for i,s in enumerate(v) if s not in (None,0))
def outside(v,D):
    return tuple(s if j not in D else None for j,s in enumerate(v))
@cache
def soft(x,y):
    # A positive rational soft weight applied also inside the core when
    # evaluating a background field. Core exclusion is imposed separately.
    return Q(128+min(0,abs(x-y)-26),128)
@cache
def act(x,e):
    return Q(24+((7*x)%11),32)*prod(soft(x,y) for y in pts(e))
@cache
def internal(v):
    p=pts(v)
    return prod(soft(x,y) for j,x in enumerate(p) for y in p[:j])
def fixed_weight(v,e,D):
    return prod(act(x,e) for x in pts(tuple(s if i in D else None for i,s in enumerate(v))))
def avg(rows,wt,fun):
    return sum((wt[v]*fun(v) for v in rows),Q(0))/sum((wt[v] for v in rows),Q(0))
def test(I):
    H=lambda v:int(all(v[i]==0 for i in I))
    mult=lambda e:prod(act(4*i+1,e) for i in I)
    sets=[frozenset()]
    for m in range(N):
        sets.append(frozenset(x for x in range(N) if min(abs(x-i) for i in I)<=m))
        if len(sets[-1])==N:break
    true={v:fixed_weight(v,(None,)*N,frozenset(range(N)))*internal(v) for v in states}
    nonzero=badzero=tests=0
    for n,(U,V) in enumerate(zip(sets,sets[1:]),-1):
        blocks=defaultdict(list)
        for v in states: blocks[outside(v,V)].append(v)
        wrong=0
        for e,rows in blocks.items():
            weight={v:fixed_weight(v,e,V) for v in rows}
            ratio=set()
            sub=defaultdict(list)
            for v in rows:
                inner=tuple(s if j in V else None for j,s in enumerate(v))
                ratio.add(Q(true[v])/(weight[v]*internal(inner)))
                sub[outside(v,U)].append(v)
            assert len(ratio)==1  # only internal soft interactions remain
            outer=mult(e)*avg(rows,weight,H)
            G={}
            wrong_G={}
            for small_e,band in sub.items():
                ref={v:fixed_weight(v,e,U) for v in band}
                # Independent calculation of the small-domain kernel at the SAME field
                inner=mult(e)*avg(band,ref,H)
                wrong_ref={v:fixed_weight(v,small_e,U) for v in band}
                other=mult(small_e)*avg(band,wrong_ref,H)
                for v in band:
                    G[v]=inner-outer
                    wrong_G[v]=other-outer
            assert all(isinstance(x,Q) for x in (*G.values(),*wrong_G.values()))
            assert avg(rows,weight,G.get)==0
            tests+=1
            if avg(rows,true,G.get)!=0: nonzero+=1
            if avg(rows,weight,wrong_G.get)!=0:
                badzero+=1
                wrong+=1
        print('cells',I,'n',n,'outer sectors',len(blocks),
              'detected separate-field mistakes',wrong)
    assert nonzero>0 and badzero>0
    print('Correct frozen tower cancellation',tests,'of',tests,
          '| nonzero after applying true kernel',nonzero,
          '| nonzero with separately frozen fields',badzero)
for I in [(1,5),(2,3)]: test(I)
# Exact constants in the continuous triangle kernels.
def sq_integral(a,b,lo,hi):
    return a*a*(hi-lo)+a*b*(hi**2-lo**2)+b*b*(hi**3-lo**3)/3
def lin_integral(a,b,lo,hi):
    return a*(hi-lo)+b*(hi**2-lo**2)/2
A,B=Q(1,2),-Q(3,4)
C,D=-Q(1,2),Q(1,4)
assert 2*(sq_integral(A,B,0,1)+sq_integral(C,D,1,2))==Q(1,6)
assert lin_integral(A,B,0,1)+lin_integral(C,D,1,2)==0
assert 4*lin_integral(A,B,0,Q(2,3))==Q(2,3)
print('Feasible states',len(states),'| integral f_1^2=1/6 | integral |f_1|=2/3.')
