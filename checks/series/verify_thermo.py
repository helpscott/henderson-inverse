#!/usr/bin/env python3
"""Finite algebra tests for [H]. Python 3.11+, no nonstandard packages.
H46 is compared to inversion of a bivariate polynomial gradient in an
8-dimensional ring. H38 is tested by listing endpoint pairings without
assuming the coefficient or signs. No infinite-volume assertion is tested.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial
from random import Random

if not __debug__: raise SystemExit("enable assertion checks")
rng=Random(23061)
def sample():
    return F(rng.randrange(-13,14),rng.randrange(1,7))

def pairings(labels):
    if not labels:
        yield ()
        return
    a=labels[0]
    for i,b in enumerate(labels[1:],1):
        for later in pairings(labels[1:i]+labels[i+1:]):
            yield ((a,b),)+later

def contraction():
    # Infinite line of lattice sites. Centered Gaussian covariance is
    # supported on [-1,1]. Point coincidence is the mass at displacement 0.
    blocks=[p for p in pairings(tuple(range(6))) if all(i//2!=j//2 for i,j in p)]
    assert len(blocks)==8
    C={-1:2,0:7,1:2}
    triple={}
    for x,y,z in product(C,repeat=3):
        h=x+y+z
        triple[h]=triple.get(h,0)+C[x]*C[y]*C[z]
    n=0
    for e,f,g in product(range(-4,5),repeat=3):
        a,b,c=80+e,240+f,320+g
        actual=0
        for p in blocks:
            # positions (0,a), (i,i+b), (j,j+c).
            # For each pairing edge set its displacement. Solve the
            # three resulting linear equations by propagation from 0.
            for h in product(C,repeat=3):
                t=[0,a,None,None,None,None]
                for _ in range(3):
                    for (k,l),d in zip(p,h):
                        if t[k]!=None: t[l]=t[k]+d
                        elif t[l]!=None: t[k]=t[l]-d
                    for k,l,r in [(2,3,b),(4,5,c)]:
                        if t[k]!=None: t[l]=t[k]+r
                        elif t[l]!=None: t[k]=t[l]-r
                if t[0]!=0 or t[1]!=a or t[3]-t[2]!=b or t[5]-t[4]!=c: continue
                if all(t[l]-t[k]==d for (k,l),d in zip(p,h)):
                    actual+=C[h[0]]*C[h[1]]*C[h[2]]
        assert actual==2*triple.get(c-b-a,0)
        n+=1
    print("H38: %d triples of edge offsets, 8 cross pairings, 27 covariance offsets"%n)

def add(x,y):
    return tuple(a+b for a,b in zip(x,y))
def mul(k,x):
    return tuple(k*a for a in x)
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def nilprod(a,b):
    # rational polynomial in e1,e2,e3 modulo e1^2=e2^2=e3^2=0
    v=[F(0)]*8
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            if not (i&j): v[i|j]+=x*y
    return tuple(v)
def poly(t,k,X,Y):
    # raw partial derivatives t[(a,b)], k=-1 for value, k=0,1 for gradient
    one=(F(1),)+(F(0),)*7
    p=(F(0),)*8
    for (a,b),v in t.items():
        a-=int(k==0)
        b-=int(k==1)
        if a<0 or b<0 or a+b>3:continue
        t0=mul(v/(factorial(a)*factorial(b)),one)
        for j in range(a):t0=nilprod(X,t0)
        for j in range(b):t0=nilprod(Y,t0)
        p=add(p,t0)
    return p
def testjets():
    for _ in range(80):
        # F(v,d) = P(v)+deltad^3 Q(v)/6. At the evaluation point the
        # v-gradient of F is grad P, and F_ddd=Q.
        D=F(rng.randrange(1,9),10)
        p={(j,k-j):sample() for k in range(1,5) for j in range(k+1)}
        q={(j,k-j):sample() for k in range(1,4) for j in range(k+1)}
        a,b,c=F(3),F(2,5),F(2)
        p[2,0],p[1,1],p[0,2]=-a,-b,-c
        def inv(z):
            return mul(1/(a*c-b*b),(c*z[0]-b*z[1],a*z[1]-b*z[0]))
        # Solve grad P(v(e)) = grad P(0)+D^2 sum f_i e_i by exact
        # fixed point iteration in the nilpotent ideal. Each iteration
        # gains at least one polynomial degree.
        fs=[(sample(),sample()) for _ in range(3)]
        target=[(p[1-j,j],)+(F(0),)*7 for j in range(2)]
        for i,f in enumerate(fs):
            for j in range(2):
                target[j]=add(target[j],tuple((D*D*f[j] if k==1<<i else F(0)) for k in range(8)))
        sol=[(F(0),)*8]*2
        for n in range(3):
            defect=[add(poly(p,j,*sol),mul(-1,target[j])) for j in range(2)]
            change=list(zip(*(inv(t) for t in zip(*defect))))
            sol=[add(sol[j],change[j]) for j in range(2)]
        assert all(poly(p,j,*sol)==target[j] for j in range(2))
        v=poly(q,-1,*sol)
        def tensor(t,*args):
            return sum(t[len(I)-sum(I),sum(I)]*prod(u[j] for u,j in zip(args,I))
                       for I in product(range(2),repeat=len(args)))
        h=inv((q[1,0],q[0,1]))
        x=[mul(-D*D,inv(f)) for f in fs]
        def tau(*args):return -tensor(p,*args)
        def M(y,z):return -tensor(q,y,z)+tau(h,y,z)
        def Mx(y):return (M((1,0),y),M((0,1),y))
        for i in range(3):
            j=(i+1)%3
            assert v[1<<i]==-D*D*dot(h,fs[i])
            assert v[(1<<i)|(1<<j)]==-M(x[i],x[j])
        third=tensor(q,*x)-tau(h,*x)+sum(tau(inv(Mx(x[i])),x[(i+1)%3],x[(i+2)%3]) for i in range(3))
        assert third==v[7]
    print("H46: 80 polynomial inverse jets, 560 nonconstant coefficients, exact")
def prod(xs):
    s=F(1)
    for v in xs:s*=v
    return s

def scalar():
    for _ in range(4096):
        c=abs(sample())+1
        x,y,z=[sample() for j in range(3)]
        d3_2=6*x*y+2*c*z
        d3_3=6*x*x*x+18*c*x*y+3*c*c*z
        sym=2*(d3_3-3*c*c*z)-6*c**3*(d3_2-2*c*z)/(c*c)
        assert sym==12*x**3
        r=abs(sample())+1
        Fp,Fq,Yp,Yq,Ap,Aq,sp,sq,Cp,Cq=[sample() for j in range(10)]
        Tp=Yp-r*Ap+sp
        Tq=Yq-r*Aq+sq
        Pp=r*Tp-Fp+Ap*r**2/2+Cp
        Pq=r*Tq-Fq+Aq*r**2/2+Cq
        assert Pp-Pq-r*(Tp-Tq)/2==Fq-Fp+r*(Yp-Yq+sp-sq)/2+Cp-Cq
        z1,z2=sample(),sample()
        T,P,E=z1,r*z1/2+z2,r*z1/2-z2
        assert P-r*T+E==0 and P-r*T/2==z2
    print("H47, H65, H68: 4096 rational identities each")
def bounds_and_rows():
    for _ in range(3000):
        alpha=abs(sample())+F(1,8)
        d=F(rng.randrange(1,99),100)
        rho=d/alpha
        # Keep log(alpha) a separate indeterminate. The identity is linear in it.
        T,P,E,ell=[sample() for _ in range(4)]
        T0,P0,E0=T-ell,(P+1)/alpha-1,E/alpha
        assert P0+E0-rho*T0==(P-d*T+E+1+d*ell)/alpha-1
        # Simulated coordinates h, log(k/d^2) and v, each rational.
        h=abs(sample())+1
        logk=sample()
        b=max(0,-h-logk)
        bp=max(0,-alpha*h-logk)
        v=sample()
        assert abs(alpha*abs(v-bp)-alpha*abs(v-b))<=alpha*(b+bp)
        M=1+abs(T0)+abs(P0)+abs(E0)
        t=sample()
        rows=[(abs(sample()),rng.randrange(1,11)) for _ in range(4)]
        b2=sum(w for w,j in rows)
        b3=sum(w*(1+F(1,j)) for w,j in rows)
        delta=max(abs(t+rho),abs(b2-1),abs(b3-1))
        # Arbitrary lower readings, including signed field contribution
        low=t*T0-abs(sample())+sum(w*(P0+(1+F(1,j))*E0-abs(sample())) for w,j in rows)
        assert low-M*delta<=P0+E0-rho*T0
    print("H104-H106: 3000 rational lower-bound, scaling and cutoff tests each")
    N=11
    C=list(range(1,10))
    xs=[None,(F(2),F(-3))]
    for n in range(1,N+2):
        a,b=-n-1,n
        assert a+b==-1
        assert all(a+(1+F(1,i))*b>=0 for i in range(1,n+1))
        assert a+(1+F(1,n+1))*b<0
        p,e=xs[n]
        t=F(1,2**(2*n+3))
        xs.append((p+t*a,e+t*b))
    val={(i,n):p+(1+F(1,i))*e for i in C for n,(p,e) in enumerate(xs[1:],1)}
    table={}
    checked=0
    for omega in product([0,1],repeat=N):
        nfinal=1+sum(omega)
        for i in C:
            for m in range(1,N+1):
                prefix=omega[:max(i,m)]
                n=1+sum(prefix)
                q=val[i,n]-F(1,2**(m+1))
                key=i,m,prefix
                assert table.setdefault(key,q)==q
                if n>=i or n==nfinal:
                    assert q<val[i,nfinal]
                    checked+=1
    print(f"H109-H117: {2**N} finite paths, {len(table)} consistent answer keys, {checked} protected entries")


if __name__=="__main__":
    contraction()
    testjets()
    scalar()
    bounds_and_rows()
