"""Finite recheck of I. The primitive for (25) uses rational arithmetic.
Other sections include numerical tests, as identified in the source."""
from fractions import Fraction as Q
from itertools import product
from math import cos, pi, log, exp, sqrt, fsum, isqrt
from collections import Counter
from random import Random
assert __debug__, "Do not disable assertions."
rng = Random(343270)
def primitive(x,R):
    return (R*R-max(R-x,Q(0))**2)/(2*R)
def tent(R,T):
    pts = [Q(i,4)*R for i in range(2,7)]
    y = [primitive(p,T) for p in pts]
    assert all(type(b) is Q for b in y)
    return -sum(c*(v-u) for c,u,v in zip([1,-1,-1,1],y,y[1:]))/R
for j in [4,5,7]:
    for a,b in product(range(1,39),repeat=2):
        assert tent(j**(a+1),j**(b+1)) == (Q(-1,16) if a==b else 0)
print("25: 4332 exact spline integrals, ratios 4,5,7; larger ratios test the identity only.")
# Normalize a by eps. The KKT residual in a is divided by eps, in b by eps^2.
count=0
for L in range(1,13):
    for x in product([0,1], repeat=L):
        total = Q()
        for j,bj in enumerate(x):
            nxt=next((i for i in range(j+1,L) if x[i]),None) if bj else None
            b=int(bj and nxt is None)
            a=[2*int(i==nxt) for i in range(j+1,L)]
            z=b+sum(a)
            assert b+min(3,z)-2*bj==0
            for i,h in enumerate(a,j+1):
                s=h+min(3,z)-6*int(x[i]*bj and not any(x[j+1:i]))
                assert (h and s==-2) or (not h and abs(s)<=2)
            total += b+Q(sum(a),2**(2*(j+1)+16))
        assert (1<=total<2 if any(x) else total==0)
        count+=1
print("28-29: exact subgradients including zero components on", count, "bit strings")
# Non-centred 2D discrete independent displacements. Convexity checked on the full energy.
shifts=[(-1,2),(0,0),(2,1)]
max_loss=0.
for i in range(70):
    xs=[(rng.randrange(8),rng.randrange(8)) for _ in range(4)]
    q={(a,b):rng.randrange(-9,9)/13 for a,b in product(range(13),repeat=2)}
    def X(t):
        pts=[(a+c,b+d) for (a,b),(c,d) in zip(xs,t)]
        return -sum(q[abs(a-c),abs(b-d)] for k,(a,b) in enumerate(pts) for c,d in pts[k+1:])
    vals=[X(t) for t in product(shifts,repeat=4)]
    loss=fsum(map(exp,vals))/81-exp(fsum(vals)/81)
    assert loss > -1e-12
    max_loss=max(max_loss,loss)
print("9: 70 two-dimensional independent jitter cases, max Jensen gap %.9g"%max_loss)
# Periodic seams. Count each ordered displacement, normalized by initial population.
tot=0
for L,g in [(4,2),(5,1),(6,3)]:
    S=L+g
    block=list(product(range(L),repeat=2))
    for shift in product(range(S),repeat=2):
        def move(x):return tuple((a+b)%S for a,b in zip(x,shift))
        wrapped=Counter()
        for x in block:
            for y in block:
                h=tuple(a-b for a,b in zip(x,y))
                t=tuple(a-b for a,b in zip(move(x),move(y)))
                if h!=t:
                    assert max(map(abs,t))>=g
                    wrapped[t,h]+=1
                    tot+=1
        for (t,h),n in wrapped.items():
            assert n <= L*max(map(abs,t))
print("24e:",tot,"wrapped pairs, 2D integer seam test at every shift")
# Eigenphase triples on two uniform angles. Very close candidate boxes with false relation.
for N in [11,17,29]:
    v=[2*pi*i/N for i in range(N)]
    m=fsum(cos(x)*cos(y)*cos(x+y) for x in v for y in v)/N**2
    assert abs(m-.25)<1e-13
    assert abs((fsum(map(cos,v))/N)**3)<1e-13
for k in range(5,105):
    e=Q(1,2**k)
    for mult in [2,3,4]:
        I=[(Q(r)-e,Q(r)+e) for r in (1,2,3+mult*e)]
        lo,hi=I[2]
        assert (max(lo,I[0][0]+I[1][0])<=min(hi,I[0][1]+I[1][1])) == (mult<=3)
        if mult<=3:assert lo/2-e/2<=2+2*e and I[0][0]<=lo-I[1][1]<=I[0][1]
t=cos(2*pi/23)
assert 1-cos(4*pi/23)>2*(1-t)
print("38-48: resonant and independent moments 1/4 vs 0. 300 rational interval cases inc. 100 endpoint lifts. PSD partition obstruction checked.")
# Synthetic cap 1 vs unrestricted cap 2 with diminishing objective gap.
ell=1
good=[]
for m in range(2,20001):
    if Q(1,1+isqrt(m))<Q(1,ell):
        good.append(m)
        ell+=1
assert good==[2]+[i*i for i in range(2,142)]
print("52:",len(good),"small-budget rounds out of 19999 with a vanishing gap. Last 4:",good[-4:])
v=[Q(-3,5),Q(7,8),Q(-9,11),Q(2,9),Q(1,2)]
p=[Q(1,k) for k in [1,3,5,7,11]]
s2=Q()
for mask in product([0,1], repeat=5):
    wt=Q(1)
    for b,pr in zip(mask,p):wt*=pr if b else 1-pr
    s2+=wt*(sum(v)-sum(b*a/pr for b,a,pr in zip(mask,v,p)))**2
assert s2==sum(a*a*(1-pr)/pr for a,pr in zip(v,p))
print("63: exact conditional variance",s2)
def kl(a,b):return fsum(x*log(x/y) for x,y in zip(a,b))
def prob(xs,ref):
    z=fsum(b*exp(x) for x,b in zip(xs,ref))
    return [b*exp(x)/z for x,b in zip(xs,ref)],log(z)
def dot(a,b):return fsum(x*y for x,y in zip(a,b))
ref=[.14,.21,.32,.33]
t=[.19,.13,.26,.42]
sg=set()
for _ in range(200):
    a,b,y,q=[rng.uniform(-2,2) for i in range(4)]
    X=[j*y-q*j*(j-1)/2 for j in range(4)]
    mu,nu=[prob([x-j*f for j,x in enumerate(X)],ref)[0] for f in (a,b)]
    assert abs(kl(mu,nu)+kl(nu,mu)-(dot(mu,range(4))-dot(nu,range(4)))*(b-a))<2e-12
    Xk=X[:2]+[0,0]
    qq,lz=prob(Xk,ref)
    theta=dot(t,Xk)-dot(t,X)
    sg.add(theta>0)
    assert abs(lz-dot(t,X)-kl(t,qq)+kl(t,ref)-theta)<1e-12
assert len(sg)==2
print("64,66: 200 conditional laws and truncated partition tests, both signs of theta present")
def h(p):return -p*log(p)-(1-p)*log(1-p)
for t0,c in [(1/4,2/3),(.3,.5),(.37,.8)]:
    gap=h(.5+t0*sqrt(c))-c*h(.5+t0)-(1-c)*log(2)
    assert gap>0
    print("71: symmetric three-point mixture offset %.3f, combined outer mass %.5f, entropy gap %.14g"%(t0,c,gap))
print("PASS. Finite examples only.")
