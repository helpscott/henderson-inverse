"""Exact, finite combinatorial checks.
No external data. No finite calculation certifies an infinite-volume theorem.
Run with Python 3.10 or later. Only the standard library is used.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from random import Random

def enumeration(seed, n=5):
    rng=Random(seed)
    ix=range(n)
    configs=[frozenset(s) for k in range(n+1) for s in combinations(ix,k)]
    z=[F(rng.randint(1,10),rng.randint(3,8)) for x in ix]
    B=[[F(0) for _ in ix] for _ in ix]
    f=[[F(0) for _ in ix] for _ in ix]
    for i,j in combinations(ix,2):
        B[i][j]=B[j][i]=F(rng.randint(1,9),6) if (i,j)!=(0,1) else F(0)
        f[i][j]=f[j][i]=F(rng.randint(-6,6),5)
    e=B
    b=[[x-1 for x in row] for row in e]
    def mul(seq):
        p=F(1)
        for v in seq:p*=v
        return p
    def raw(S):
        return mul(z[x] for x in S)*mul(e[x][y] for x,y in combinations(S,2))
    total=sum(map(raw,configs))
    prob={s:raw(s)/total for s in configs}
    def mean(Fn):return sum(prob[s]*Fn(s) for s in configs if prob[s])
    a={s:[z[x]*mul(e[x][y] for y in s) for x in ix] for s in configs}
    @lru_cache(None)
    def P(indices):return mean(lambda s:mul(a[s][i] for i in indices))
    def mom(*idx):return P(tuple(sorted(idx)))
    def Y(s):
        A=a[s]
        return (2*sum(f[x][y] for x,y in combinations(s,2))
          -2*sum(f[x][y]*A[y] for x in s for y in ix)
          +sum(f[x][y]*e[x][y]*A[x]*A[y] for x,y in product(ix,repeat=2)))
    y={s:Y(s) for s in configs}
    def U(s):return len(s)**3+sum((i+1)**2 for i in s)+int({1,2,3}<=s)*7
    def diff(s,x,j):return U(s|{x,j})-U(s|{x})-U(s|{j})+U(s)
    def pair(s):
        return sum(f[x][j]*e[x][j]*a[s][x]*a[s][j]*diff(s,x,j)
                   for x,j in product(ix,repeat=2))
    assert mean(lambda s:y[s])==0
    assert mean(lambda s:y[s]*U(s))==mean(pair)
    # Compare the coefficient of every possible test function value in (8).
    # This checks the identity for a basis of all functions on this finite set.
    coeff={s:F(0) for s in configs}
    for s in configs:
        if not prob[s]:continue
        for i,j in product(ix,repeat=2):
            c=prob[s]*f[i][j]*e[i][j]*a[s][i]*a[s][j]
            if c:
                coeff[s|{i,j}]+=c
                coeff[s|{i}]-=c
                coeff[s|{j}]-=c
                coeff[s]+=c
    assert all(coeff[s]==prob[s]*y[s] for s in configs)
    A2=sum(f[x][j]**2*e[x][j]*mom(x,j) for x,j in product(ix,repeat=2))
    def score(s):return F(3,4)*len(s)-sum(f[i][j] for i,j in combinations(s,2))
    assert mean(lambda s:y[s]*score(s))==-A2
    A3=sum(f[x][j]*f[x][u]*e[x][j]*e[x][u]*b[j][u]*mom(x,j,u)
           for x,j,u in product(ix,repeat=3))
    def Q(x,j,u,v):
        a,b1,c,d=b[x][u],b[x][v],b[j][u],b[j][v]
        q=a*d+b1*c-a*b1*c*d
        assert q==(a+b1+a*b1)*(c+d+c*d)-(1+a)*(1+c)*b1*d-(1+b1)*(1+d)*a*c
        return q
    A4=sum(f[x][j]*f[u][v]*e[x][j]*e[u][v]*Q(x,j,u,v)*mom(x,j,u,v)
           for x,j,u,v in product(ix,repeat=4))
    yy=mean(lambda s:y[s]**2)
    assert yy==2*A2-4*A3+A4
    def Y1(s):return len(s)-sum(a[s])
    assert mean(Y1)==0
    assert mean(lambda s:Y1(s)*len(s))==mean(len)
    assert mean(lambda s:Y1(s)**2)==mean(len)-sum(b[x][j]*mom(x,j) for x,j in product(ix,repeat=2))
    return len(configs),float(yy)
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run with assertions enabled.")
    print("Equation (8) is checked against all 32 configuration indicators per system.")
    print('Exact identities (8), (9), score covariance, and one-point identity on 5 sites')
    for seed in range(8):
        n,v=enumeration(335+seed)
        print('  seed=%d, %d configurations, E[Y^2]=%.9f: PASS'%(335+seed,n,v))
