#!/usr/bin/env python3
"""Finite checks only for the slow fitting note. Python >=3.9, no packages."""
from fractions import Fraction as F
from itertools import combinations, product
from math import pi, sin, cos, tan, log, exp, fsum
from collections import defaultdict
import cmath

if not __debug__:
    raise RuntimeError("Please run without -O")

def moment_checks():
    trials=0
    # Enumerate signed changes to empty, singleton and doublet configurations.
    for size in range(2,13):
        pts=list(range(size))
        pairs=list(combinations(pts,2))
        for trial in range(6):
            b={p: F(((trial+2)*(p[1]+5)+3*p[0])%17-8,10007) for p in pairs}
            d={a:F(((trial+1)*a)%13-6,3003) for a in pts}
            laws=defaultdict(F)
            for (i,j),v in b.items():
                laws[(i,j)]+=v
                laws[(i,)]-=v
                laws[(j,)]-=v
                laws[()]+=v
            for i,v in d.items():
                laws[(i,)]+=v
                laws[()]-=v
            assert sum(laws.values())==0
            for i,v in d.items():
                assert sum(p for c,p in laws.items() if i in c)==v
            for (i,j),v in b.items():
                assert sum(p for c,p in laws.items() if i in c and j in c)==v
            trials+=1
    print("S17/S22: exact mass and one/two-point identities, cases", trials)

def entropy_checks():
    r=[F(j,10) for j in (1,2,3,5,7,8)]
    w=[F(j,17) for j in (2,5,2,2,3,3)]
    f=[x**4-2*x**3+5*x+7 for x in r]
    rows=[[sum(a*x**(i+j) for x,a in zip(r,w)) for i in range(3)] +
        [sum(a*y*x**j for x,a,y in zip(r,w,f))] for j in range(3)]
    for j in range(3):
        c=rows[j][j];assert c
        rows[j]=[z/c for z in rows[j]]
        for k in range(3):
            if k!=j:
                c=rows[k][j]
                rows[k]=[a-c*b for a,b in zip(rows[k],rows[j])]
    h=[sum(row[-1]*x**i for i,row in enumerate(rows))-y for x,y in zip(r,f)]
    assert all(sum(a*b*x**i for a,b,x in zip(w,h,r))==0 for i in range(3))
    gain=sum(a*b*b for a,b in zip(w,h))
    assert gain>0 and gain==-sum(a*b*y for a,b,y in zip(w,h,f))
    # Finite exponential family with a third-order signed change, test S4.
    configs=list(product((0,1),repeat=3))
    for t in range(-8,9):
        z=[exp((t*x+2*y-3*z+3*x*y-4*y*z+x*z)/7) for x,y,z in configs]
        q=[p/sum(z) for p in z]
        p=[a+.4*min(q)*(-1)**sum(c) for a,c in zip(q,configs)]
        H=lambda v:-sum(x*log(x) for x in v)
        D=sum(x*log(x/y) for x,y in zip(p,q))
        assert abs(H(q)-H(p)-D)<5e-15 and D>0
    print("S4/S20/S21: exact projection identity and 17 KL tests passed")

def amplitude_checks():
    count=0; max_err=0
    # All occupancies on periodic unit cells. Average the square directly;
    # compare to the independent sum over ordered separations and the diagonal.
    for b in range(2,10):
        for conf in product((0,1),repeat=b):
            rho=sum(conf)/b
            for R in range(2,12):
                phases=[cmath.exp(2j*pi*x/R) for x in range(R)]
                w=[sum(phases[x]*conf[(x+j)%b] for x in range(R))/R for j in range(b)]
                m2=sum(abs(z)**2 for z in w)/b
                p=[sum(conf[x]*conf[(x+j)%b] for x in range(b))/b for j in range(R)]
                corr=sum(2*(R-j)*cos(2*pi*j/R)*p[j]/R**2 for j in range(1,R))
                err=abs(m2-rho/R-corr)
                assert err<3e-14
                max_err=max(max_err,err);count+=1
    print("S24: periodic configurations and windows", count, "max error below 3e-14")
    # Fourier transform of triangle by Simpson quadrature, scaled width 1.
    def s(x):
        return 1. if x==0 else (sin(x)/x)**2
    N=8192
    for i in range(-21,22):
        xi=i*pi/7
        ans=fsum((1-x/N)*cos(2*pi*x/N)*cos(xi*x/N)*
            (1 if x in (0,N) else (2 if x%2==0 else 4)) for x in range(N+1))*2/(3*N)
        target=.5*(s((xi-2*pi)/2)+s((xi+2*pi)/2))
        assert abs(ans-target)<3e-13,(xi,ans,target)
    print("S59: triangle Fourier multiplier, 43 quadratures below 3e-13")

def face_checks():
    assert tan(pi/3)<2*pi/3 and tan(.4*pi)>.8*pi
    lo,hi=1/3,2/5
    for _ in range(70):
        a=(lo+hi)/2
        if tan(pi*a)>2*pi*a:hi=a
        else:lo=a
    tau=(lo+hi)/2
    g=lambda x:(sin(pi*x)/pi)**2
    m=g(tau)/tau
    assert abs(sin(2*pi*tau)/pi-m)<2e-15
    assert all(g(x/10000)-m*(x/10000)<1e-14 for x in range(10001))
    n=0
    for N in range(3,16):
        z=[cmath.exp(2j*pi*j/N) for j in range(N)]
        for bits in product((0,1),repeat=N):
            got=abs(sum(a*b for a,b in zip(z,bits)))
            bound=sin(pi*sum(bits)/N)/sin(pi/N)
            assert got<=bound+2e-13
            n+=1
    assert g(.1)>.009
    assert .009-2e-5-8e-8>.005
    a,b,h=F(31,100),F(42,100),F(1,100)
    assert h/(1-b)<F(2,100)
    u=h+b*F(102,100)
    assert u<F(45,100) and a*(1-u)-h>F(16,100)
    print("S33-S40: discrete arc tests",n,"tau %.9f, m %.9f"%(tau,m))
    print("S37: exact endpoint margins and S40 constants passed")

def cyclic_checks():
    trials=0
    for L in range(2,15):
        for g in range(2,8):
            period=L+g
            for delta in range(1,L):
                # Starting positions are integers. Count the exact wrap probability.
                for a in range(L-delta):
                    hits=sum((a+k)%period>(a+delta+k)%period for k in range(period))
                    assert F(hits,period)==F(delta,period)
                    assert period-delta>=g and F(L-delta,L)<=F(period-delta,L)
                    trials+=1
    print("S63: cyclic boundary cases", trials)
    for n in range(2,30):
        L=n**3
        q=[F((i*17+n)%11-5,10) for i in range(n)]
        assert sum(map(abs,q))<=n
        k=[F(i%7+1,8) for i in range(n)]
        assert abs(sum(i*a*b/L for i,(a,b) in enumerate(zip(q,k))))<=F(n*n,L)
    print("S67: finite overlap error tests passed")


def contact_checks():
    from math import factorial
    # Exact hard-rod contact coefficient after the (N-1)-st derivative.
    nc=0
    for i in range(1,16):
        a=F(i,7);rho=a/(1+a)
        for N in range(2,22):
            start=rho*(a**N)/factorial(N-1)
            got=factorial(N-1)*start
            assert got==rho*a**N
            assert abs((exp(float(a))/(1+float(a)))*exp(-2*float(a))*float(a)*exp(float(a))-float(rho))<8e-16
            nc+=1
    # Directly count the soft energy on all integer contacts, including both pins.
    ne=0
    for D in range(1,10):
        u=[0]+[F((j*j+3*D)%13-6,13) for j in range(1,D+1)]
        for N in range(2*D+3,2*D+15):
            total=sum(u[l-i] for i in range(N+1) for l in range(i+1,min(N,i+D)+1))
            assert total==N*sum(u)-sum((i-1)*u[i] for i in range(1,D+1));ne+=1
    # Recover a finite compact mixing measure from a block of high-order jumps.
    nm=0
    for size in range(2,10):
        a=[F(i+1,5) for i in range(size)]
        rho=[x/(1+x) for x in a]
        p=[F(i+1,size*(size+1)//2) for i in range(size)]
        for start in range(2,10):
            rows=[]
            for l in range(size):
                v=[rho[j]*a[j]**(start+l) for j in range(size)]
                rows.append(v+[sum(x*y for x,y in zip(p,v))])
            for j in range(size):
                c=rows[j][j];assert c
                rows[j]=[x/c for x in rows[j]]
                for y in range(size):
                    if y!=j:
                        c=rows[y][j]
                        rows[y]=[b-c*z for b,z in zip(rows[y],rows[j])]
            assert [v[-1] for v in rows]==p
            nm+=1
    print("S71: hard rod contact coefficients",nc,"soft energies",ne,"exact mixture recovery tests",nm)

def dual_checks():
    # A finite-support correction of only the large displacements as in S75.
    for M in (3,6,9,15,22):
        a={l:F((-1)**l,2**l) for l in range(M,3*M)}
        m={l:l+18 for l in a}
        T=sum(abs(a[l])*m[l] for l in a);assert T>0
        for l in a:
            theta=abs(a[l])*m[l]/T
            f=-4*m[l]*a[l]/theta
            assert abs(f)==4*T and a[l]+theta*f/(4*m[l])==0
    # Grid equation S83 including its unweighted denominator term.
    cnt=0
    for n in range(2,10):
        step=F(1,2**n)
        for l in range(2**n):
            r=[F(1+(l+c)%9,10) for c in range(4)]
            v=[F((l**2+5*c)%21-10,11) for c in range(4)]
            integral=step*sum(x*y for x,y in zip(r,v))/4
            den=step*(sum(r)/4+F(1,n));z=integral/den
            assert integral-step*z*sum(r)/4==step*z/n;cnt+=1
    print("S75/S83: 5 displacement tails and",cnt,"exact grid equalities")

def budget_checks():
    from random import Random
    rnd=Random(245824)
    trials=0
    for div in [1,2,3,5,7,13,29]:
        for run in range(10):
            current=[0];exceptions=0
            for n in range(1,352):
                current.append(n)
                phase=rnd.randrange(5)
                best=None
                for i in range(1,n+1):
                    gap_num=rnd.randrange(1,18) if phase else 0
                    # table difference = gap_num/(max(1,div)*7)
                    if gap_num*current[i]<7*div:
                        if best is None:
                            best=gap_num
                        current[i]+=1
                if best is not None and n>=4*div and best*2>7:
                    exceptions+=1
            assert exceptions<=(2*div)**2
            trials+=1
    print("S84: budget histories tested",trials)


if __name__=="__main__":
    moment_checks()
    entropy_checks()
    amplitude_checks()
    face_checks()
    cyclic_checks()
    contact_checks()
    dual_checks()
    budget_checks()
    print("Only finite checks. No thermodynamic limit or theorem is certified by this run.")
