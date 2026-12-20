#!/usr/bin/env python3
"""Finite cross-checks for [N]. Run with ordinary Python >=3.9.
Only finite identities: no theorem about an infinite Gibbs law is tested here."""
from fractions import Fraction as F
from itertools import product
from math import comb
from functools import lru_cache

if not __debug__:
    raise SystemExit("Run without -O")

def mean(items):
    v=list(items)
    return sum(v,F(0))/len(v)

def wall_cut():
    # Probability that no cut falls in each grid cell = 4/5.
    # Track states (neither forbidden cut, at least one separating cut)
    q=F(4,5)
    n=0
    for d in [1,2,4,8,16]:
        for h in range(d,10*d+1):
            prob=[F(1),F(0)]
            for k in range(-d,h+d):
                if k<d or k>=h-d:
                    prob=[p*q for p in prob]
                else:
                    prob=[prob[0]*q,prob[1]+(1-q)*prob[0]]
            assert prob[0]==q**(h+2*d)
            assert prob[1]==(q**(4*d)-prob[0] if h>=2*d else 0)
            n+=1
    print("N9 protected Poisson cuts:",n,"grid displacements")

def sliding_pair():
    # On a ring of size 2L+3 a directed pair at 0<h<L appears in L-h windows.
    n=0
    for L in range(2,9):
        M=2*L+3
        for seed in range(1,42):
            occ=[int((i*i+seed*11*i+seed*seed)%13 in {0,1,2,4,6,7}) for i in range(M)]
            a=[F(((min(k,L-k)+1)*seed)%7-3,L+2) for k in range(L)]
            full=mean(sum(occ[(i+s)%M]*occ[(j+s)%M]*a[(i-j)%L]
                          for i in range(L) for j in range(L)) for s in range(M))/(2*L*L)
            nonself=sum(F(L-h,L**2)*a[h]*mean(occ[i]*occ[(i+h)%M] for i in range(M))
                        for h in range(1,L))
            assert full-a[0]*mean(occ)/(2*L)==nonself
            n+=1
    print("N13 sliding window with diagonal subtraction:",n,"weighted cycles")

def check_quartic_pair():
    # Two true energy branches; rigorous enclosures, not a float root.
    def phi(x):
        return x**4-F(3,8)*max(0,1-4*x*x)**2
    def derivative(z,b):
        return 6*z-20*z**3+4*b*b*z-4*b**3
    def bracket(b):
        l,r=F(0),F(1,4)
        for _ in range(48):
            m=(l+r)/2
            if derivative(m,b)<0:l=m
            else:r=m
        # f is increasing on [0,1/4]. Bound positive and negative terms separately.
        def val(x,y):
            return 2*phi(x)+4*b**2*x**2-8*b**3*y-phi(0)+3*b**4
        return l,r,val(l,r),val(r,l)
    a0,a1=F(64,100),F(66,100)
    L=bracket(a0)
    R=bracket(a1)
    assert F(145310,10**6)<L[0]<L[1]<F(145311,10**6)
    assert F(158893,10**6)<R[0]<R[1]<F(158894,10**6)
    assert L[3]<-F(19,1000) and R[2]>F(17,1000)
    # Sign brackets at much shorter endpoints as a check on printed decimal values.
    bl,bh=F(65058286834,10**11),F(65058286836,10**11)
    assert bracket(bl)[3]<0<bracket(bh)[2]
    assert 6-20*F(1,10)-4*a1**4/(F(1,4)+a0/2+a0**2)>0
    assert a1*a1 < F(1,16)+F(1,8)+F(1,4)
    assert F(1,8)+a0*a0/2>a1**3
    assert a1**4<F(3,8)
    assert derivative(F(1,4),a1)>0
    print("N30-N31 rational enclosures: 0.65058286834 < one b < 0.65058286836")

def sparse_order():
    # Direct enumeration of weighted legal 0-1 configurations on periodic lattices.
    # Empirical energy covariance and the fixed-density cumulant contraction are
    # computed separately. A discrete diagonal is retained throughout.
    configurations=comparisons=0
    for n in (9,11,13,15):
        D=tuple(range(2,n//2+1))
        rows=[]
        for mask in range(1<<n):
            x=[(mask>>i)&1 for i in range(n)]
            if any(x[i]*x[(i+1)%n] for i in range(n)):continue
            y=tuple(sum(x[i]*x[(i+h)%n] for i in range(n)) for h in D)
            weight=2**sum(x)*3**y[0]*5**y[1]
            rows.append((mask,sum(x),y,weight))
        configurations+=len(rows)
        total=sum(r[-1] for r in rows)
        def E(f):
            return F(sum(weight*f(mask,count,y) for mask,count,y,weight in rows),total)
        @lru_cache(None)
        def moment_from_mask(required):
            return E(lambda mask,c,y:int((mask & required)==required))
        def moment(idx):
            return moment_from_mask(sum(1<<j for j in {i%n for i in idx}))
        r=moment((0,))
        @lru_cache(None)
        def central(idx):
            return sum((-r)**(len(idx)-bin(sel).count("1"))*
                       moment(tuple(idx[i] for i in range(len(idx)) if (sel>>i)&1))
                       for sel in range(1<<len(idx)))
        def c2(i,j):
            return central((i%n,j%n))
        def c3(i,j,k):
            return central((i%n,j%n,k%n))
        def c4(i,j,k,l):
            return (central((i%n,j%n,k%n,l%n))-c2(i,j)*c2(k,l)
                    -c2(i,k)*c2(j,l)-c2(i,l)*c2(j,k))
        def cov(A,B):
            return (E(lambda *v:A(*v)*B(*v))-E(A)*E(B))/n
        def count(mask,c,y):return c
        def pair(h):return lambda mask,c,y:y[D.index(h)]
        den=cov(count,count)
        assert den>0 and den==sum(c2(0,i) for i in range(n))
        B={h:sum(c3(0,h,i) for i in range(n)) for h in D}
        for h in D:
            assert B[h]==cov(pair(h),count)-2*r*den
        Hess=[]
        for h in D:
            row=[]
            for l in D:
                direct=(cov(pair(h),pair(l))-cov(pair(h),count)*cov(pair(l),count)/den)
                formula=sum(c4(0,h,y,y+l)+c2(0,y)*c2(h,y+l)+c2(0,y+l)*c2(h,y)
                            for y in range(n))-B[h]*B[l]/den
                assert direct==formula
                assert moment((0,h,0,h))==moment((0,h))
                row.append(direct)
                comparisons+=1
            Hess.append(row)
        assert Hess==[list(row) for row in zip(*Hess)]
        # Exact Schur complements test positive definiteness for this finite model.
        while Hess:
            t=Hess[0][0]
            assert t>0
            Hess=[[Hess[i][j]-Hess[i][0]*Hess[0][j]/t for j in range(1,len(Hess))]
                    for i in range(1,len(Hess))]
    print("N53-N54 direct vs projected cumulants:",configurations,"legal states,",
          comparisons,"matrix entries, all finite Schur pivots positive")


def projection():
    # All independent binary cells, different occupancies, shared-index covariances.
    tests=0
    for n in range(3,9):
        p=[F(i+1,n+2) for i in range(n)]
        pairs=[(i,j) for i in range(n) for j in range(i+1,n)]
        prob=[]
        for x in product((0,1),repeat=n):
            w=F(1)
            for i in range(n):w*=p[i] if x[i] else 1-p[i]
            prob.append((x,w))
        for seed in (1,2,5,7,11):
            c=[F((seed+i)%7-3,i+3) for i in range(n)]
            f={(i,j):F((seed*(j+3)+2*i)%11-5,j-i) for i,j in pairs}
            def energy(x):
                return sum(c[i]*x[i] for i in range(n))+sum(f[i,j]*x[i]*x[j] for i,j in pairs)
            m=sum(w*energy(x) for x,w in prob)
            lin=[c[i]+sum(v*p[j if k==i else k] for (k,j),v in f.items() if i in (k,j))
                  for i in range(n)]
            var=[v*(1-v) for v in p]
            q=sum(v*v*var[i]*var[j] for (i,j),v in f.items())
            assert sum(w*(energy(x)-m)**2 for x,w in prob)==q+sum(a*a*b for a,b in zip(lin,var))
            for i,j in pairs:
                s=F(0)
                for u,v in product((0,1),repeat=2):
                    x=[int((k+seed)%3==2) for k in range(n)]
                    x[i],x[j]=u,v
                    s+=(-1)**(u+v)*energy(x)
                assert s==f[i,j]
                tests+=1
    print("N55-N56 distinct and shared-cell projections:",tests,"alternating differences")

def mul(p,q):
    z=[F(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q):z[i+j]+=a*b
    return z

def power(p,n):
    z=[F(1)]
    for _ in range(n):z=mul(z,p)
    return z

def av(p):
    # Exact uniform phase average of polynomial in cos(theta).
    return sum(a*F(comb(i,i//2),2**i) for i,a in enumerate(p) if i%2==0)

def harmonics():
    H2=[-1,0,2]
    count=0
    for i in range(-14,15):
        x=F(i,13)
        for j in range(14):
            a=F(j,7)
            p=[x,a]
            assert av(mul(H2,p))==0
            assert av(mul(H2,H2))==F(1,2)
            assert av(power(p,4))==x**4+3*x*x*a*a+F(3,8)*a**4
            assert 4*x*a*a*av(mul(power(p,3),H2))==3*x*x*a**4
            assert av(power(p,4))-F(3,4)*a*a>=x**4-F(3,8)*max(1-4*x*x,0)**2
            if x*a:
                # Exact negative first variation, finite small amplitude.
                h=F(1,10**6)
                q=[x+h*x*a*a,a,-2*h*x*a*a]
                assert av(power(q,4))<av(power(p,4))
                assert av(power(q,2))-av(power(p,2))==(h*x*a*a)**2/2
            count+=1
    print("N28-N29 and N75-N83 phase integrals and signs:",count,"profiles")

def transfer_of_moments():
    count=0
    for i in range(640,661):
        b=F(i,1000)
        m,c,d=b/2,b*b/2,F(1,2)
        base=b**4/2+F(3,16)
        assert b**3-F(3,8)/b<0
        for ex in range(3,17):
            s=F(1,2**ex*100)
            y=(c-m*s)/(m-s)
            p=(y-m)/(y-s)
            A2=d/p
            assert 0<p<1
            assert p*s+(1-p)*y==m and p*s*s+(1-p)*y*y==c and p*A2==d
            obj=p*(s**4+3*s*s*A2+F(3,8)*A2*A2)+(1-p)*y**4
            assert obj<base and p*s*s*A2*A2>0
            count+=1
    print("N72-N74 strict improvements with unchanged moments:",count)

def purified_interval():
    # Positive kernel near the antipode and disjoint perturbation support.
    n=48
    a=F(49,100)
    q=F(1,100)
    b=F(13,20)
    def L(x):
        edge=mean(x[i]*x[(i+h)%n] for i in range(n) for h in [n//2-1,n//2,n//2+1])
        return mean(a*y+q for y in x)-4*b**3*mean(x)+2*b*b*edge-q*mean(x)**2/2
    count=0
    for w in range(1,n//2):
        x=[F((j*17)%31,31) for j in range(n)]
        t=F(1,70)
        v=[t*int(j<w) for j in range(n)]
        e=(L([r+s for r,s in zip(x,v)])+L([r-s for r,s in zip(x,v)]))/2-L(x)
        assert e==-q*t*t*F(w,n)**2/2<0
        count+=1
    print("N40 alternating sign on an affine interval:",count,"exact strict inequalities")

if __name__=="__main__":
    wall_cut()
    sliding_pair()
    check_quartic_pair()
    sparse_order()
    projection()
    harmonics()
    transfer_of_moments()
    purified_interval()
    print("PASS. Finite checks only. No infinite-volume Gibbs or convergence claim certified.")
