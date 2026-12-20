"""Finite checks for Y. Standard library only. Not a proof of any limit.
Only small entropy and KL examples use floating logs (tolerance 5e-11).
The frequency comparisons, squares and odds use exact rational arithmetic.
"""
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import product
from math import fsum, log
from random import Random
stats=Counter()
def conv(a,b):
    c=defaultdict(F)
    for h,p in a.items():
        for k,q in b.items(): c[h+k]+=p*q
    return c
def average(spec,t):
    # Gaussian characteristic factor at squared frequency h*h is t**(h*h).
    return sum((p*t**(h*h) for h,p in spec.items()),F(0))
weights={0:F(1,3),1:F(1,10), -1:F(1,10),2:F(1,7),-2:F(1,7)}
for a,b,d in product([F(-1),F(-1,3),F(0),F(1,2),F(1)],repeat=3):
    ratio={0:d,1:a,-1:a,2:b,-2:b}
    cross={i:p*ratio[i] for i,p in weights.items()}
    total=F(0)
    u,v={0:F(1)},{0:F(1)}
    for l in range(1,8):
        u,v=conv(u,weights),conv(v,cross)
        assert all(abs(v[i])<=p for i,p in u.items())
        assert v[0]<=u[0]
        total+=F(u[0]-v[0],2**l)
        for t in [F(0),F(1,4),F(1,2),F(3,4),F(1)]:
            x,y=average(u,t),average(v,t)
            assert x-y>=0
            assert abs(y-v[0])<=x-u[0]
            assert 0<=(x-y)-(u[0]-v[0])<=2*(x-u[0])
            if a==1 and b==-1 and d==1:
                if l==2: assert u[0]==v[0]
                if l==3: assert u[0]>v[0]
            stats['Y6 Gaussian-weighted convolution bounds']+=1
    # Real normalized phases: two possible characters for the generator 1.
    assert (total==0)==(d==1 and abs(a)==1 and b==1)
    stats['Y13 equality including 1+1-2']+=1

for D in range(2,18):
    for mass in range(1,D):
        for j in range(-12,13):
            u=F(j,12)
            zm=F(mass,D)
            fun=lambda s:s/(2-s)
            e=fun(zm)-fun(zm*u)
            assert F(mass)*(1-u)<=2*D*e
            assert 2*D*fun(zm)/(1+fun(zm))==mass
            stats['Y15 Y45 zero-frequency bound']+=1

rng=Random(194753)
tol=5e-11
def check(x):
    assert abs(x)<tol,x
def H(probs):
    return -fsum(float(p)*log(float(p)) for p in probs if p)
def kl(p,q):
    return fsum(float(x)*log(float(x/y)) for x,y in zip(p,q))
def normalized(n):
    raw=[rng.randrange(1,65) for _ in range(n)]
    return [F(x,sum(raw)) for x in raw]
for n in (2,5,9,12):
    for i in range(160):
        p,q=normalized(n),normalized(n)
        z=[(x+y)/2 for x,y in zip(p,q)]
        k=kl(p,q)+kl(q,p)
        val=[log(float(x/y)) for x,y in zip(p,q)]
        center=fsum(float(e)*v for e,v in zip(z,val))
        bound=fsum(float(e)*(v-center)**2 for e,v in zip(z,val))
        assert k<=bound+tol
        check((kl(p,z)+kl(q,z))/2-(H(z)-(H(p)+H(q))/2))
        stats['Y59 Y69 entropy and log-ratio']+=1
for n in range(1,6):
    states=list(product([0,1],repeat=n+2))
    for _ in range(25):
        p=normalized(len(states))
        memo={}
        def ent(ids):
            k=tuple(sorted(ids))
            if k not in memo:
                counts=defaultdict(F)
                for word,r in zip(states,p):
                    counts[tuple(word[l] for l in k)]+=r
                memo[k]=H(counts.values())
            return memo[k]
        def info(a,b,c):
            return ent(a|c)+ent(b|c)-ent(a|b|c)-ent(c)
        X=set(range(n)); C={n}; Y={n+1}
        total1=total2=total3=0
        for j in X:
            A={j}
            future={l for l in X if l>j}
            past={l for l in X if l<j}
            left=info(A,Y,C|(X-A))
            t1=info(A,Y,C|past)
            t2=info(A,future,C|past|Y)
            t3=info(A,future,C|past)
            check(left-t1-t2+t3)
            assert left<=t1+t2+tol and left>=-tol
            total1+=left;total2+=t1;total3+=t2
            stats['Y57 one-box conditional information']+=1
        check(total2-info(X,Y,C))
        assert total1<=info(X|C,Y,set())+total3+tol
        stats['Y57 chain sum']+=1
        # Product of individual marginal laws in this finite model.
        pp=[]
        for j in X|C|Y:
            pp.append(sum((r for w,r in zip(states,p) if w[j]),F(0)))
        q=[]
        for w in states:
            prob=F(1)
            for bit,v in zip(w,pp):
                prob*=v if bit else (1-v)
            q.append(prob)
        check(kl(p,q)-(sum(H([v,1-v]) for v in pp)-H(p)))
        stats['Y68 total correlation']+=1
for Z,x,y,r in product(range(1,13),range(1,15),range(1,15),range(13)):
    # Two internal locations. A shared one-body factor and external fields
    # are included in the rational single-particle weights x,y.
    q0=F(1,Z)
    qx,qy=F(x,Z),F(y,Z)
    qxy=F(x*y*r,7*Z)
    assert q0*qxy/(qx*qy)==F(r,7)
    stats['Y71 odds and forbidden displacements']+=1
for k in sorted(stats): print(k,stats[k])
print('All finite checks passed:',sum(stats.values()))
