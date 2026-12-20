"""Finite tests for [T]. Python >= 3.11, standard library only. No proof of limits."""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from math import prod
from itertools import product
from functools import lru_cache
getcontext().prec = 73

def dec(x):
    if type(x) is F:
        return D(x.numerator) / D(x.denominator)
    return D(x)

def check(a,b):
    assert abs(a-b) < D("1e-58") * max(1,abs(a),abs(b)),(a,b)

# Discrete translation-invariant simple processes with the same mean.
# P_* is a distribution on subsets with some displacement probabilities zero.
# P_0 is Bernoulli product with the same mean. Logarithms use Decimal.
def thinning(n):
    I=range(n)
    states=[tuple(i for i in I if (mask>>i)&1) for mask in range(1<<n)]
    def dist(s):
        if any((i+1)%n in s for i in s):
            return 0
        return (3**len(s))*(1+sum((i+2)%n in s for i in s))
    z=sum(map(dist,states))
    target={s:F(dist(s),z) for s in states if dist(s)}
    rho=sum(p*len(s) for s,p in target.items())/n
    prior={s:rho**len(s)*(1-rho)**(n-len(s)) for s in states}
    for p in (target,prior):
        assert sum(p.values())==1
        assert all(sum(w for s,w in p.items() if x in s)==rho for x in I)
    def pairs(p):
        return [F(0) if h==0 else sum(w for s,w in p.items() if 0 in s and h in s)/rho**2 for h in I]
    g,b=pairs(target),pairs(prior)
    assert b[1]==1 and g[1]==0 and g[2]>0
    v=[D(h*(n-h))/7 for h in I]
    lam=D('0.341')
    update=[v[h]+lam*(dec(b[h])/dec(x)).ln() if x else None for h,x in enumerate(g)]
    cost=[dec(y)-dec(x)+dec(x)*(dec(x)/dec(y)).ln() if x else dec(y) for x,y in zip(g,b)]
    # Recover H_w directly from thinned subconfigurations, without a pair formula.
    def energy(s,w):
        return sum((w[i-j] for i in s for j in s if i>j),D(0))
    def thin(q):
        t={}
        for s,p in target.items():
            for take in product((0,1),repeat=len(s)):
                x=tuple(i for i,k in zip(s,take) if k)
                w=p*prod(q[i] if k else 1-q[i] for i,k in zip(s,take))
                t[x]=t.get(x,F(0))+w
        assert sum(t.values())==1
        return t
    def variance(q,p):
        m=sum(q)*rho
        return sum(w*(sum(q[i] for i in s)-m)**2 for s,w in p.items())
    def vk(q,pairs):
        return rho**2*sum(q[i]*q[j]*pairs[i-j] for i in I for j in I)
    cos=(1,0,-1,0)
    def S(p,freq):
        a=[cos[(freq*i)%4] for i in I]
        b0=[cos[(freq*i-1)%4] for i in I]
        return (variance(a,p)+variance(b0,p))/(rho*n)
    cnt=0
    for freq in range(4):
        s1=s2=F(0)
        for phase in range(4):
            q=[F(1+cos[(i*freq+phase)%4],2) for i in I]
            t=thin(q)
            hd=sum(dec(p)*(energy(s,update)-energy(s,v)) for s,p in t.items())
            t1=variance(q,target)
            t2=variance(q,prior)
            assert t1-t2==vk(q,g)-vk(q,b)
            inter=dec(rho**2)*sum(dec(q[i]*q[j])*cost[i-j] for i in I for j in I)
            check(hd,lam/2*(dec(t2-t1)-inter))
            s1+=t1
            s2+=t2
            cnt+=1
        for s,p in [(s1,target),(s2,prior)]:
            assert s/4==rho*n*(S(p,0)/4+S(p,freq)/8)
        for i,j in product(I,repeat=2):
            assert sum(F(1+cos[(i*freq+ph)%4],2)*F(1+cos[(j*freq+ph)%4],2)
                       for ph in range(4))/4==F(1,4)+F(cos[(i-j)*freq%4],8)
    return cnt

# Exact Laplace tests. Scale the length by log(2); the gap becomes
# log(2) + Exp(A). Use r,s positive integers, hence exact rational moments.
@lru_cache(None)
def mu(A,r):
    return F(A,(A+r)*2**r)
def j(A,r):
    return F(r)/(r+A*(1-F(1,2**r)))

# Sum the covariance over all pairs of intervals containing common gaps.
# The common part has exactly h steps. The possible two flanks each contribute
# 1 + sum mu_r^k + sum mu_s^k. Independent gaps cancel in the covariance.
def projected(A,r,s):
    u,v,z=mu(A,r),mu(A,s),mu(A,r+s)
    def geom(x):return x/(1-x)
    legs=1+geom(u)+geom(v)
    raw=(geom(z)-geom(u*v))*legs**2
    # Sum of the cross terms from placing X at each position of one interval.
    def cross(t):
        m=mu(A,t)
        return m*(F(1,A+t)-F(1,A))/(1-m)**2
    return raw-A**2*cross(r)*cross(s)

def laplace():
    cnt=0
    for A,r,s in product([1,2,3,5,12,21,50,128,1024],range(1,14),range(1,14)):
        z=mu(A,r+s)
        p=projected(A,r,s)
        assert p==z/(1-z)*j(A,r)**2*j(A,s)**2 and p>0
        cnt+=1
    return cnt

# Directly enumerate finite interval lengths and offsets; compare the grouped
# overlap calculation to products of independent gap moments and the projection.
def overlaps():
    cnt=0
    for A,r,s,H in product((1,3,7),range(1,5),range(1,5),(2,3,4,6)):
        u,v,w=mu(A,r),mu(A,s),mu(A,r+s)
        direct=grouped=F(0)
        for m,n in product(range(1,H+1),repeat=2):
            for k in range(1-n,m):
                left,right=min(k,0),max(m,k+n)
                joint=prod(mu(A,(0<=i<m)*r+(k<=i<k+n)*s) for i in range(left,right))
                direct+=joint-u**m*v**n
                cnt+=1
        for h in range(1,H+1):
            flanks=[(0,0)]+[(i,0) for i in range(1,H-h+1)]+[(0,i) for i in range(1,H-h+1)]
            for (m,n),(p,q) in product(flanks,repeat=2):
                if h+m+p<=H and h+n+q<=H:
                    grouped+=u**(m+p)*v**(n+q)*(w**h-(u*v)**h)
        assert direct==grouped
    return cnt

# Independent fixed-density perturbation of a nearest-neighbour interaction.
# For support [1,2), differentiate the normalized tilted iid spacing law while
# preserving its mean. Compare, point by point, with integrating J^2 from (T94)
# against exp(-s x) U(x), including the factor j(s)^2 from the other test.
def local_gap():
    cnt=0
    for A,s,m in product((1,3,6,12,32,50,89),range(1,12),range(1,19)):
        a=D(A); s=D(s); y=D(m)/19
        x=1+y
        u=a*(-s).exp()/(a+s)
        co=-u*s/(a*(a+s))
        # This is the kernel of -delta m_s against f(x) delta v(x) dx.
        direct=((-s*x).exp()-u-co*a*a*(y-1/a))/(1-u)**2
        # For input supported in the first interval J = I-A.
        # Integrate (I-2A+A^2) after exchanging the order of the integrals.
        i0=((-s).exp()-(-s*x).exp())/s
        i1=y*(-s).exp()/s-i0/s
        recover=((-s*x).exp()-2*a*i0+a*a*i1)*(s/(s+a*(1-(-s).exp())))**2
        check(recover,direct)
        cnt+=1
    return cnt

def shrink():
    cnt=0
    for A,r,s in product((1,2,4,9,101),range(1,10),range(1,10)):
        b=mu(A,r+s)
        # (T90) for two exponential tests, polarized.
        mass=b/(1-b)
        assert mass*(F(r,A+r)*F(s,A+s))+mu(A,r)*mu(A,s)*(1+mass)==mass
        assert j(A,r)*(1-mu(A,r))==F(r,A+r)
        cnt+=1
    return cnt

def critical():
    # 3.14159 < pi < 3.14160 by direct alternating-series enclosures.
    def bounds(x):
        u=sum(F((-1)**i,2*i+1)*x**(2*i+1) for i in range(12))
        return u,u+x**25/25
    u,v=bounds(F(1,5))
    w,z=bounds(F(1,239))
    p,q=F(314159,100000),F(31416,10000)
    assert p<16*u-4*z<16*v-4*w<q
    low=(p/2)**2/(1+(q/2-1)**2)
    assert low>F(185,100) and 2/low**2<F(58,100)
    return str(low),str(2/low**2)
if __name__=='__main__':
    print('T10,T11,T13: finite subset trials',sum(thinning(n) for n in (4,8,12)))
    print('T55,T56: S lower and lambda_c upper at rho=3/4',*critical())
    print('T63-T68: directly enumerated overlap terms',overlaps())
    print('T63-T72: exact projected Laplace pairs',laplace())
    print('T68,T94: local iid-gap derivative tests',local_gap())
    print('T90,T91: polarized contraction tests',shrink())
    print('Finite checks passed. No continuum or asymptotic assertion certified.')
