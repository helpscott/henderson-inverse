"""Standalone finite checks of the padded translation and partition identities.
Run with Python 3, no third-party imports. Nothing here tests Gibbs existence.
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import prod, cos, pi
from random import Random


def vec_cube(n,d):
    return list(product(range(n),repeat=d))


def norm(x):
    return max(map(abs,x))


def do_wrap():
    total=0
    pairhits=0
    for d,choices in [(1,range(2,17)),(2,range(2,6))]:
        for L in choices:
            for g in [1,2,3]:
                s=L+g
                points=vec_cube(L,d)
                shifts=vec_cube(s,d)
                # Group all original ordered pairs with the same displacement.
                displacements=list(product(range(-L+1,L),repeat=d))
                for h in displacements:
                    if not norm(h):
                        continue
                    x=[max(0,-v) for v in h]
                    cnt=prod(L-abs(v) for v in h)
                    assert cnt==sum(all(0<=p+v<L for p,v in zip(a,h)) for a in points)
                    got=Counter()
                    for t in shifts:
                        diff=tuple((p+v+r)%s-(p+r)%s for p,v,r in zip(x,h,t))
                        got[diff]+=1
                        total+=1
                        if diff!=h:
                            assert norm(diff)>g and norm(diff)<s
                            # Lost pair bounding factor, before multiplying by wrap probability.
                            assert cnt<=norm(diff)*L**(d-1)
                            pairhits+=cnt
                    assert got[h]==prod(s-abs(v) for v in h)
                    assert F(len(shifts)-got[h],len(shifts)) <= F(d*norm(h),s)
    print("cyclic shift checks:",total,"wrapped ordered pairs with multiplicity:",pairhits)


def cross_counts():
    cases=0
    for L in range(2,13):
        for g in [1,2,3]:
            b=L+g
            s=L+2*g
            # First average over the padded box, then put a second gap.
            for d in [1,2]:
                local=[]
                for v in range(4*s+1):
                    both=sum((x+v)%s<b for x in range(b))
                    same=sum(0<=x+v<b for x in range(b))
                    assert same==max(0,b-v)
                    local.append((both,same))
                for disp in product(range(len(local)), repeat=d):
                    c=prod(local[v][0] for v in disp)-prod(local[v][1] for v in disp)
                    r=norm(disp)
                    if r<=L:
                        assert c*s<=d*r*s**d
                    else:
                        assert s**d-c<=2*(s**d-b**d)+g*s**(d-1)
                    # Independent direct count using the product formula for edge sets.
                    if r<=g:
                        assert not c
                    cases+=1
    print("independent cross-block estimates:",cases)


def dyadic_sums():
    n=0
    for d in range(1,6):
        for R in [1,3,17,37,10001,2**100+17,2**180-1]:
            b=sum((min(F(2**j,R)**d,F(R,2**j)) for j in range(228)),F(0))
            a=sum((F(R,2**j) for j in range(228) if 2**(j+1)>=R),F(0))
            assert b<=4 and a<=4
            n+=1
    print("finite sums at dyadic scales:",n)


def pairs_and_partitions():
    # Label covariance. Mixture of constant and random 1D partitions.
    labels=[F(1,4),F(3,2),F(7,4)]
    probabilities=[F(2,9),F(1,3),F(4,9)]
    mean=sum(x*p for x,p in zip(labels,probabilities))
    second=sum(x*x*p for x,p in zip(labels,probabilities))
    var=second-mean**2
    g=0
    for size in range(1,27):
        for x in range(-21,24):
            ys=[int(t//size==(t+x)//size) for t in range(size)]
            chi=F(sum(ys),size)
            assert chi==max(F(0),1-F(abs(x),size))
            labels_prod=chi*second+(1-chi)*sum(u*v*p*q for u,p in zip(labels,probabilities)
                                              for v,q in zip(labels,probabilities))
            assert labels_prod==mean**2+var*chi
            assert 1-max(F(0),1-F(2*abs(x),size))<=2*(1-chi)
            g+=1
    # Positive definiteness by a cos/sin dot product does not force the partition inequality.
    assert 1-cos(2*pi/9)>2*(1-cos(pi/9))
    print("label and triangular-partition identities:",g, "cosine obstruction: passed")


def displacement_masks():
    rng=Random(1187)
    tests=0
    for d in [1,2,3,5]:
        for _ in range(250):
            s=rng.randrange(4,60)
            # Integer rational seminorm and a possibly degenerate direction.
            weights=[rng.randrange(-5,6) for t in range(d)]
            if not any(weights):
                weights[0]=1
            def p(x):
                return F(abs(sum(u*v for u,v in zip(weights,x))), sum(map(abs,weights)))
            y=[rng.randrange(-16,17) for _ in range(d)]
            z=[v*s for v in y]
            h=[v+rng.randrange(-s+1,s) for v in z]
            t=p([F(rng.randrange(-s,s+1),s) for i in range(d)])
            n=rng.randrange(s,40*s)
            R=rng.randrange(1,30*s)
            def f(r):
                return F(1,17)+max(0,F(1)-F(r,R))
            assert f(p(h)+2*s)<=f(s+p(z))<=f(p(h))
            assert f(n*t)-f(n*t+2*s)<=f(s*t)-f(s*t+2*s)
            tests+=1
    print("semidistance and convexity inequalities:",tests)


if __name__=='__main__':
    do_wrap()
    cross_counts()
    dyadic_sums()
    pairs_and_partitions()
    displacement_masks()
    print('PASS. Finite checks only.')
