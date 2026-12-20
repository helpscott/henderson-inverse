"""Finite exact checks for X. Standard library. No limit is certified by this code."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter
from functools import lru_cache
stats = Counter()
def K(r,h):
    return max(F(0),F(r-abs(h),r*r))

@lru_cache(None)
def moment_step(n, r, h):
    # Triangular window on a randomly translated periodic pattern, period n.
    return sum(K(r,h+i*n) for i in range(-2,3))

n = 9
for word in product(range(2), repeat=n):
    if any(word[i]*word[(i+1)%n] for i in range(n)):
        continue
    pos = [i for i,v in enumerate(word) if v]
    rho = F(len(pos),n)
    Ms = {}
    for r in range(1,14):
        counts = [sum(word[(i+j)%n] for j in range(r)) for i in range(n)]
        m = F(sum(z*z for z in counts),n*r*r)
        Ms[r] = m
        diag = sum((moment_step(n,r,y-x) for x in pos for y in pos),F(0))/n
        off = sum((moment_step(n,r,y-x)-(K(r,0) if x==y else 0)
                   for x in pos for y in pos),F(0))/n
        assert m == diag == rho/r + off
        t, q = F(3,11), F(7,19)
        assert t*rho + q*m == (t+q/r)*rho - F(1,2)*(-2*q*off)
        stats["X2 X8 periodic window and diagonal"] += 1
    assert Ms[1]==rho and all(Ms[2*r]<=Ms[r] for r in range(1,7))
    stats["X63 dyadic inequalities"] += 6

for u,v,w in product(range(-2,3),repeat=3):
    k = lambda y: u+v*y+w*y*y
    fun = lambda R: u*R**2+v*R**3/3+w*R**4/6
    for R in [F(1),F(23,12),F(3)]:
        for a in [F(1,2),F(3,17)]:
            diff=(fun(R+2*a)-2*fun(R+a)+fun(R))/(2*a*a)
            exact = k(R) + v*a + w*(2*R*a+F(7,6)*a*a)
            assert diff==exact
            stats["X40 forward differences"] += 1

for d1,d2 in combinations([F(i,8) for i in range(1,8)],2):
    for p in [F(i,6) for i in range(1,6)]:
        rho=p*d1+(1-p)*d2
        c=p*d1**2+(1-p)*d2**2
        for t in [F(3,4),F(1,5),F(1,2)]:
            cn=t*c+(1-t)*rho**2
            assert rho**2 < cn < c < rho
            for g in range(-5,6):
                trial1 = p*(g*d1**2)+(1-p)*(g*d2**2) - g*cn
                trial2 = g*rho**2-g*cn
                assert max(trial1,trial2)==max(g*(c-cn),g*(rho**2-cn))
                assert (max(trial1,trial2)>0)==bool(g)
                stats["X17 two distinct tests"]+=1

# This finite grid rescaled by 1/2 has unit exclusion. Evaluate weights
# by all pairs and by both one-sided cuts, including exterior-to-exterior terms.
def subsets(z):
    for k in range(len(z)+1):
        for y in combinations(z,k):
            if all(b-a>=2 for a,b in zip(y,y[1:])):
                yield y
@lru_cache(None)
def v(r):
    assert r>=2
    return F((-1)**r,(r+1)**2)+K(17,r)*F(9,7)
@lru_cache(None)
def energy(y):
    return sum((v(b-a) for a,b in combinations(y,2)),F(0))
def integral(y,z):
    return sum((v(abs(b-a)) for a in y for b in z),F(0))
a,b,g = 0,11,2
exteriors=list(subsets(list(range(-3,0))+list(range(11,14))))
for h in [1,2,3]:
    middles=list(subsets(list(range(a+g,b-g-h))))
    assert {tuple(t+h for t in y) for y in middles}==set(subsets(list(range(a+g+h,b-g))))
    for z in exteriors:
        left=tuple(x for x in z if x<a)
        right=tuple(x for x in z if x>=b)
        for y in middles:
            yp=tuple(t+h for t in y)
            delta = energy(left+yp+right)-energy(left+y+right)
            hp=sum((v(t-x+h)-v(t-x) for x in left for t in y+right),F(0))
            hm=sum((v(t-x-h)-v(t-x) for x in left+y for t in right),F(0))
            tail=sum((v(t-x+h)+v(t-x-h)-2*v(t-x) for x in left for t in right),F(0))
            assert delta==hp+hm-tail
            assert delta==integral(z,yp)-integral(z,y)
            assert all(a+g+h<=t<b-g for t in yp)
            stats["X45-X47 cut identity and shift"]+=1
@lru_cache(None)
def full(z,y):
    return energy(tuple(sorted(z+y)))
@lru_cache(None)
def cross(z,y):
    return integral(z,y)
middles=list(subsets(list(range(a+g,b-g))))
for z1,z2 in product(exteriors[::3],repeat=2):
    for y1,y2 in product(middles,repeat=2):
        delta=full(z1,y2)+full(z2,y1)-full(z1,y1)-full(z2,y2)
        assert delta==cross(z1,y2)+cross(z2,y1)-cross(z1,y1)-cross(z2,y2)
        stats["X58-X60 replica swap"]+=1

rho=F(1,4)
for w in product([0,1],repeat=9):
    prev=rho
    for i in range(1,len(w)+1):
        y=rho**2+(rho-rho**2)*F(1,2**(sum(w[:i])+2))*(1+F(1,2**i))
        assert rho**2<y<prev
        prev=y
        stats["X67 strict decrease"]+=1
    rem=sum((F(bit,4**(i+2)) for i,bit in enumerate(w)),F(0))
    for i,bit in enumerate(w):
        unit=F(1,4**(i+2))
        assert (rem>unit/2)==bool(bit)
        rem-=bit*unit
        assert 0<=rem<=unit/3
        stats["X65 digit separation"]+=1
for k in sorted(stats):
    print(k,stats[k])
print("All finite identities and inequalities passed:",sum(stats.values()))
