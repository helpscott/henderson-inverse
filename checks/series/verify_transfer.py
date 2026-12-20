"""Finite checks for the mathematical note V.  Uses Python standard library only."""
from fractions import Fraction as F
from itertools import product
from math import log, exp, fsum
from random import Random

def rigid_indicator():
    # C2 acts by multiplying every letter by the same sign.
    alphabet=(-1,1)
    total=0
    for n in range(1,9):
        for prob in [F(0),F(1,4),F(1,2),F(3,4),F(1)]:
            equal=F(0)
            for flip in product(alphabet,repeat=n):
                w=prob**flip.count(-1)*(1-prob)**flip.count(1)
                # Equality of the quotient code x[0]*x[i] is independent of x.
                if all(flip[i]*flip[0]==1 for i in range(n)):
                    equal+=w
                total+=1
            assert equal==prob**n+(1-prob)**n
    print("joint rotation tests:", total)

def occupied():
    p=F(1,6)
    rho=p*(1-p)
    k=0
    for d in range(1,11):
        a=b=F(0)
        for x in product((0,1),repeat=d+2):
            w=p**sum(x)*(1-p)**(len(x)-sum(x))
            o=[u*(1-v) for u,v in zip(x,x[1:])]
            a+=o[0]*o[-1]*w
            if o[0] and o[-1] and not any(o[1:-1]):
                b+=w
            k+=1
        assert a==(rho*rho if d>=2 else 0)
        assert b==rho**2*((1-p)**(d-1)-p**(d-1))/(1-2*p)
    print("independent occupancy strings:", k)

def compare():
    # Check square wave cross energies on complete finite grids via direct averages.
    cases=0
    for n in range(8,161,8):
        x=[1 if i<n//2 else -1 for i in range(n)]
        y=[sum(x[t]*x[(t+i)%n] for t in range(n)) for i in range(n)]
        assert all(m==-n+4*abs(i-n//2) for i,m in enumerate(y))
        l,h=3*n//8,5*n//8
        assert F(sum(y[l:h])+sum(y[l+1:h+1]),2*n*(h-l))==-F(3,4)
        cases+=n*n
    print("square wave pairs:",cases)
    # Each mixed conditional density lies in [-1/2,2] after centering and rescaling.
    # Check product lower bound pointwise, before integrating the linear terms.
    grid=[F(-1,2)+F(i,40) for i in range(101)]
    for a,b in product(grid,repeat=2):
        assert a*b>=-F(1,2)*(a+b)-F(1,4)
    print("conditional mean pairs:",len(grid)**2)
    def ent(r):
        p=2*r/(1+(1-4*r)**.5)
        q=1-p
        masses=[r*(q**(n-1)-p**(n-1))/(q-p) for n in range(2,11000)]
        assert abs(fsum(masses)-1)<1e-13
        assert abs(fsum(i*w for i,w in enumerate(masses,2))*r-1)<1e-13
        return -1-r*fsum(w*log(w) for w in masses if w)
    for rho in [.02,.04,.06]:
        sigma=rho*rho*.01
        h=(ent(rho-sigma)+ent(rho+sigma))/2
        g=(4*ent(rho-sigma/2)+ent(rho+2*sigma))/5
        assert 0<2*(g-h)<sigma*sigma/2
    print("renewal entropy illustrations: 3 (floating point only)")

def cut(cost,r,t):
    # Direct exact greedy optimum under one weighted cell error allowance.
    left=max(0,sum(x*a for x,a in zip(cost,r))-t)
    used=F(0)
    for x,a in sorted(zip(cost,r),key=lambda xs:-xs[1]):
        if a==0:continue
        b=min(left,x*a)
        used+=b/a
        left-=b
    assert left==0
    return used

def ramp(cost,r,t,m):
    W=[x*a for x,a in zip(cost,r)]
    needed=max(0,sum(W)-t)
    points=sorted(set([-F(1,m),F(1)]+[x for a in r for x in (a-F(1,m),a)]))
    def output(c):
        return [min(1,max(0,m*(a-c))) if a else F(0) for a in r]
    def keep(c):
        return sum(x*f for x,f in zip(W,output(c)))
    if not needed:
        return [F(0)]*len(r)
    y=points[0]
    if keep(y)==needed:return output(y)
    for c in points[1:]:
        b=keep(c)
        if b<=needed:
            top=keep(y)
            assert top>b
            z=y+(c-y)*(top-needed)/(top-b)
            assert keep(z)==needed
            return output(z)
        y=c
    raise RuntimeError("missing rational segment")

def projection():
    rng=Random(161215)
    n=0
    for _ in range(800):
        r=[F(rng.randint(0,8),8) for _ in range(5)]
        cost=[F(rng.randint(0,20),9) for _ in r]
        weighted=sum(x*a for x,a in zip(cost,r))
        last=None
        for k in [0,1,2,3,4,5]:
            t=weighted*F(k,5)
            f=ramp(cost,r,t,8)
            assert sum(x*z for x,z in zip(cost,f))==cut(cost,r,t)
            if last:
                assert all(a<=b for a,b in zip(f,last))
            last=f
            for i,j in product(range(len(r)),repeat=2):
                if r[i]==r[j]: assert f[i]==f[j]
            n+=1
    print("rational projection problems:",n)
    # The smoothed tie converges to the unique equal split even with alternating input errors.
    for m in range(4,160):
        h=F((-1)**m,4*m**3)
        r=[F(1,2)+h,F(1,2)-h]
        f=ramp([F(1)]*2,r,F(1,2),m)
        assert abs(f[0]-f[1])==2*m*abs(h)
        assert max(abs(x-F(1,2)) for x in f)<=F(1,m*m)
    print("alternating tie checks:",156)

def units():
    cases=0
    for scale,h,b,v in product([1,2,5,16,2048],range(12),range(7),range(-2,9)):
        bp=max(0,b-(scale-1)*h)
        diff=min(b,(scale-1)*h)
        assert (v-bp)-diff==v-b
        cases+=1
    print("singular split identities:",cases)
    # Numeric spot-check of the parameter choices in V60.
    n=0
    for M,d,K in product(range(2,22),range(1,6),range(1,24)):
        V=2**(d*(K+1))
        eta=F(1,8)
        eps=(eta/(8*M**2*K*(1+V)))**2
        assert M*M*M*eps*K*V<(eta/2)**2
        assert M*M*eps*(V+K)<eta/2
        n+=1
    print("local error budgets:",n)


def marks_and_insertions():
    # A single occupancy lattice gas.  These identities do not assume independent sites.
    tests=0
    for a,b in product(range(129), repeat=2):
        a,b=F(a,7),F(b,13)
        da=a/(1+a)
        db=b/(1+b)
        assert (b-a)*(db-da)/(1+a) == (1+b)*(db-da)**2
        tests+=1
    print("normalized insertion identities:",tests)
    rng=Random(1500)
    pairs=0
    for sample in range(30):
        n=6
        act=[F(rng.randint(1,12),rng.randint(1,9)) for _ in range(n)]
        w={(i,j):F(rng.randint(1,10),rng.randint(1,8)) for i in range(n) for j in range(i+1,n)}
        def prod(it):
            out=F(1)
            for a in it:out*=a
            return out
        def x(i,s):
            if s[i]:return F(0)
            return act[i]*prod(w[tuple(sorted((i,j)))] for j in range(n) if s[j])
        z={}
        for s in product([0,1],repeat=n):
            z[s]=prod(act[i] for i in range(n) if s[i])*prod(v for (i,j),v in w.items() if s[i] and s[j])
        X={(i,s):x(i,s) for s in z for i in range(n)}
        def drop(s,i):
            return s[:i]+(0,)+s[i+1:]
        for (i,j),v in w.items():
            full=sum(z[s] for s in z if s[i] and s[j])
            assert full==v*sum(m*X[i,s]*X[j,s] for s,m in z.items())
            for L in (F(1),F(3),F(9)):
                loss=full-v*sum(m*min(L,X[i,s])*min(L,X[j,s]) for s,m in z.items())
                bad=sum(m for s,m in z.items() if s[i] and s[j] and max(X[i,drop(s,i)],X[j,drop(s,j)])>v*L)
                assert 0<=loss<=bad
                pairs+=1
    print("tagged pair truncation inequalities:",pairs)


if __name__=="__main__":
    rigid_indicator()
    occupied()
    compare()
    projection()
    units()
    marks_and_insertions()
    print("finite checks passed")
