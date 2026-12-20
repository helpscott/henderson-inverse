"""Finite checks for V and VI. Pure Python, exact rational arithmetic.
The inverse series is checked by enumerating configurations, without the recursive KS solver.
The marked insertion equation is checked in an independent discrete gas.
"""
from itertools import combinations
from fractions import Fraction as F
from math import prod


def conv(a,b):
    n=len(a)
    return [sum(a[j]*b[(i-j)%n] for j in range(n)) for i in range(n)]


def inverse_series(n, seed):
    pos=range(n)
    g=[F((seed*(1+min(i,n-i))+min(i,n-i)**2)%13,8) if i else F(0) for i in pos]
    assert g==g[:1]+g[:0:-1]
    h=[x-1 for x in g]
    U=conv(h,h)
    V=conv(h,U)
    B=[sum(h[u]*h[x-u]*h[v]*h[x-v]*h[u-v] for u in pos for v in pos)/2 for x in pos]
    s1=U
    s2=[b-v for b,v in zip(B,V)]
    # Potential factors g * exp(-r*s1-r^2*s2), r denotes density.
    phi1=[-x*a for x,a in zip(g,s1)]
    phi2=[x*(a*a/2-b) for x,a,b in zip(g,s1,s2)]
    # Independent Z=1+n*z+pair*z^2+triple*z^3 through degree three.
    pair=sum(g[x-y] for x,y in combinations(pos,2))
    pair_dot=sum(phi1[x-y] for x,y in combinations(pos,2))
    triple=sum(g[x-y]*g[x-z]*g[y-z] for x,y,z in combinations(pos,3))
    # The condition z*partial_z log Z/n = r determines a, b for z=r+a*r^2+b*r^3.
    q2=2*pair/n-n
    q3=n*n-3*pair+3*triple/n
    a=-q2
    b=-2*a*q2-q3-2*pair_dot/n
    ell1=-a
    ell2=a*a/2-b
    assert ell1==sum(h)
    press2=a+pair/n-F(n,2)
    press3=b+2*a*(pair/n-F(n,2))+pair_dot/n+triple/n-pair+F(n*n,3)
    assert press2==-ell1/2
    assert press3==-2*ell2/3-sum(x*u for x,u in zip(g,U))/6
    # Marginals with 2 pinned sites. The empty cavity is included in both numerators.
    # Compare coefficients before dividing by Z, so no truncation ambiguity.
    checked=caught=0
    for x in pos:
        if not g[x]:
            continue
        inside=sum(g[y]*g[x-y] for y in pos)
        d_inside=sum(phi1[y]*g[x-y]+g[y]*phi1[x-y] for y in pos)
        pairs_in=sum(g[y]*g[z]*g[x-y]*g[x-z]*g[y-z] for y,z in combinations(pos,2))
        first=2*a+inside
        second=a*a+2*b+3*a*inside+d_inside+pairs_in
        assert g[x]*first+phi1[x]==g[x]*n
        lhs=g[x]*second+phi1[x]*first+phi2[x]
        assert lhs==g[x]*(n*a+pair)
        checked+=1
        caught+=int(lhs+g[x]*B[x]!=g[x]*(n*a+pair))
    return checked, caught


def marked(n,seed):
    # The full factor is short * long. Nontrivial values below and above one.
    ids=range(n)
    z=F(1+seed,23)
    short=[F(0)]+[F(1+(seed+min(i,n-i))%4,4) for i in range(1,n)]
    long=[F(0)]+[F(2+(3*seed+min(i,n-i))%5,4) for i in range(1,n)]
    def intra(X,coeff):
        return prod((coeff[i-j] for i,j in combinations(X,2)),start=F(1))
    def cross(X,N,coeff):
        return prod((coeff[i-j] for i in X for j in N),start=F(1))
    def subsets(S):
        for a in range(len(S)+1):
            yield from combinations(S,a)
    conf=list(subsets(ids))
    mass={X:z**len(X)*intra(X,short)*intra(X,long) for X in conf}
    # Common normalizer cancels. Group the Y sums by subsets, removing 1/l!.
    def base(X,N):
        return mass[N]*z**len(X)*intra(X,short)*cross(X,N,short)
    def full(X,N):
        return intra(X,long)*cross(X,N,long)
    tests=mutations=0
    for X in [ (0,), (0,1), (1,n-1), (2,0,1) ]:
        i=X[0]
        Xp=X[1:]
        for y in [-1,0,1,n-1]:
            def field(X):
                if y<0:
                    return 1
                return sum(3*((y-u)%n)**2-2 for u in X)
            target=sum(base(X,N)*field(N) for N in conf)
            good=bad=F(0)
            for Y in subsets([v for v in ids if v not in Xp]):
                outer=z*cross([i],Xp,short)*prod(short[i-u]-1 for u in Y)
                rest=[v for v in ids if v not in Xp and v not in Y]
                for N in subsets(rest):
                    term=outer*base(Xp+Y,N)*full(Y,N)
                    good+=term*field(N+Y)
                    if y>=0:
                        bad+=term*field(N)
                    else:
                        bad+=term*field(N+Y)*cross(Xp,Y,long)
            assert target==good
            tests+=1
            mutations+=int(bad!=good)
    return tests, mutations


def tri():
    # Piecewise exact integrals of G_L-G_2L, including its interior sign change.
    cnt=0
    for L in [F(i,4) for i in range(9,133)]:
        y=F(0)
        norm=sq=F(0)
        for u,v,a,b in [(F(0),2*L/3,1/(2*L),F(0)),
                        (2*L/3,L,F(0),-1/(4*L)),
                        (L,2*L,-1/(4*L),F(0))]:
            y+=(v-u)*(a+b)
            norm+=(v-u)*(abs(a)+abs(b))
            sq+=2*(v-u)*(a*a+a*b+b*b)/3
        assert y==0 and norm==F(2,3) and sq==1/(6*L)
        cnt+=1
    return cnt


def monotone_fold():
    # SR3-4, arbitrary signs and zeros. Interpolate all stages, not only endpoints.
    total=0
    for n in range(5,13):
        r=[F((9+7*x)%8,8) for x in range(n)]
        a=[F((13*x+2*n)%11-5,4) for x in range(n)]
        points=[]
        for j in range(n+1):
            points.append([u*min(1,j*t) if x < j else F(0) for x,(u,t) in enumerate(zip(a,r))])
        interp=[[(k*y+(3-k)*x)/3 for x,y in zip(p,q)]
                for p,q in zip(points,points[1:]) for k in range(3)]+[points[-1]]
        for p,q in combinations(interp,2):
            assert sum(abs(y-x) for x,y in zip(p,q))==sum(map(abs,q))-sum(map(abs,p))
            total+=1
    return total


if __name__=="__main__":
    assert __debug__
    print("V.6 exact area, absolute area and square",tri())
    print("SR3-4 nested paths, exact distances",monotone_fold())
    examples=[inverse_series(n,k) for n in range(4,14) for k in range(1,14)]
    m=sum(u for u,_ in examples)
    wrong=sum(v for _,v in examples)
    assert wrong>m//2
    print("VI.25-26 pressure cases",len(examples),"pinned pair tests",m,"bridge deletions detected",wrong)
    examples=[marked(n,k) for n in (4,5,6) for k in range(1,5)]
    m=sum(u for u,_ in examples)
    wrong=sum(v for _,v in examples)
    assert wrong>m//2
    print("V.24 marked equations",m,"wrong inserted/set terms detected",wrong)
    print("PASS  Finite algebra only. No thermodynamic or low-density uniform estimates tested.")

