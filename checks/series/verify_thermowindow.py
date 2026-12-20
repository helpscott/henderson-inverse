#!/usr/bin/env python3
"""Reproducible finite checks for [O]. Python >=3.11, standard library only.
All calculations use exact integers and fractions. No proof of a Gibbs limit.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
from random import Random

if not __debug__:
    raise SystemExit("Assertions are required")
rng = Random(161228)

def dot(a,b):
    assert len(a)==len(b)
    return sum(x*y for x,y in zip(a,b))
def eye(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]
def tr(A):
    return [list(v) for v in zip(*A,strict=True)]
def mv(A,f):
    return [dot(a,f) for a in A]
def mm(A,B):
    return [[dot(x,y) for y in tr(B)] for x in A]
def plus(A,B):
    return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def linear(c,V):
    return [dot(c,w) for w in tr(V)]
def vec(n):
    return [Q(rng.randrange(-3,4),rng.randrange(1,5)) for _ in range(n)]
def invdet(A):
    n=len(A)
    rows=[list(map(Q,a))+z for a,z in zip(A,eye(n))]
    det=Q(1)
    for i in range(n):
        pivot=next((j for j in range(i,n) if rows[j][i]),None)
        if pivot is None: return None,Q(0)
        if i!=pivot: rows[i],rows[pivot]=rows[pivot],rows[i];det=-det
        v=rows[i][i]
        det*=v
        rows[i]=[x/v for x in rows[i]]
        for j in range(n):
            if j!=i and rows[j][i]:
                d=rows[j][i]
                rows[j]=[y-x*d for x,y in zip(rows[i],rows[j])]
    return [r[n:] for r in rows],det
def sqjet(a):
    return [sum(comb(j,t)*a[t]*a[j-t] for t in range(j+1)) for j in range(len(a))]
def op(d,k):
    return [k[3],k[1]-d*k[2],d*k[1]-k[0]-d*d*k[2]/2]
def randmat(h,w):
    return [vec(w) for _ in range(h)]
def div(f,g):
    return Q(f)/Q(g)
def sub(f,g):
    return [a-b for a,b in zip(f,g,strict=True)]
def scale(c,f):
    return [c*a for a in f]
def msub(A,B):
    return [sub(f,g) for f,g in zip(A,B,strict=True)]
def add(f,g):
    return [a+b for a,b in zip(f,g,strict=True)]
def sym(n):
    a=randmat(n,n)
    return plus(a,tr(a))
def solve(A,x):
    r,d=invdet(A)
    assert d
    return mv(r,x)
def fmt(k,n):
    print(f"{k}: {n}")
def shape():
    counts=0
    bad=[0]*4
    for A,m,hh,r,a,C3,C4,U,X in product(
        (Q(2,5),-Q(4,3)),(Q(1,4),-Q(1,4)),(Q(1,9),Q(2,7)),
        (Q(1,4),Q(1,3)), (Q(3,8),Q(7,9)),(Q(1,7),-Q(2,3)),
        (Q(3,2),-Q(1,3)),(Q(1,5), -Q(1,5)),(Q(0),Q(7,23))):
        # Derivatives of the common tangent at the two pure quartic supports.
        # Unknowns: x_+',x_-', A0', b0', Cq'. Constraints imposed separately.
        mat=[
            [8,0,-1,-1,0],[0,8,1,-1,0],
            [0,0,Q(1,2),1,-1],[0,0,Q(1,2),-1,-1],
            [1+m,m-1,0,0,0]]
        xp,xm,a1,b1,c1=solve(mat,[-5*A,-5*A,A,-A,0])
        assert (xp,xm,a1,b1,c1)==(-A/2+A*m/2,-A/2-A*m/2,4*A*m,A,2*A*m)
        # (O41)-(O42) directly in the two unknowns 4 Delta m3/s and sigma/s.
        K=a*r/2-C3/24
        assert K
        d3,s1=solve([[1,-1],[-C3/24,a*r/2]],
                [-b1-5*A*hh, a*hh*(U-r*X/2)-a*hh+C4*hh/24+a*r*b1/2])
        assert d3==s1-A-5*A*hh
        assert K*(s1-A)+hh*(a+(5*A*C3-C4)/24)==a*hh*(U-r*X/2)
        v=m*(1+hh*(a*(U-r*X/2-1)-(5*A*C3-C4)/24)/(A*K))
        assert m*s1==A*v
        # Remove, one at a time, a term on the left-hand side of (O42).
        correct=a*hh*(U-r*X/2)
        for j,lhs in enumerate((K*(s1-A)+hh*(a+5*A*C3/24),
                                K*(s1-A)+hh*(a-C4/24),
                                -C3*d3/24+a*r*s1/2+hh*(a-C4/24),
                                K*(s1-A)+hh*(5*A*C3-C4)/24)):
            if lhs!=correct: bad[j]+=1
        counts+=1
    assert all(x==counts for x in bad)
    fmt("O34/O41/O42/O44 exact tangent and height systems",counts)
    fmt("nonzero residuals if one term removed (C4,5AC3,b1,quartic)",bad)
def thermal():
    counts=0
    for _ in range(420):
        # Compare (O31) *before* cancellation with (O33)
        a,r,s,c,L,A,b,v,T,p,k,df,dt,dk,cp,cq=vec(16)
        Ap=k+dk-a*s**2*c+a*s**2*L
        aq=k+a*s**2*A
        tp=T+dt-Ap*r+a*s**3*v
        tq=T-r*k-a*s**2*r*A+a*s**3*b
        pp=r*tp-(p+df)+Ap*r*r/2+a*s**4*cp
        pq=r*tq-(p-k*r*r/2)-k*r*r/2+aq*r*r/2+a*s**4*cq
        assert tp-tq==dt-r*dk+a*s**2*r*(A+c-L)+a*s**3*(v-b)
        assert pp-pq-r*(tp-tq)/2==-df+r*dt/2+a*s**3*r*(v-b)/2+a*s**4*(cp-cq)
        d=Q(2,7);xi=Q(6,5);h=Q(7,21)
        # Jacobian determinant in columns eta,xi, compare with derivative of R2.
        b4=Q(4,17)
        m=Q(5,17)
        m1,b41=vec(2)
        D=1-m*m
        J=[[-h*xi**4*b41,-4*h*xi**3*b4],[-2*xi*xi*m*m1,2*xi*D]]
        det=invdet(J)[1]
        assert det==-2*h*xi**5*D**3*(b41/D**2+4*m*m1*b4/D**3)
        C=vec(4)
        assert linear([1,2*C[0],-2*C[0]],[op(d,sqjet(C)),op(d,[d,1,0,0]),op(d,C)])==[6*C[1]*C[2],2*C[0]-2*d*C[1]**2,C[0]**2-d*d*C[1]**2]
        counts+=1
    fmt("O13/O31/O33/O37 independent cancellations and determinants",counts)


def hess():
    count=0
    while count<126:
        n=4; T=sym(n)
        Z,det=invdet(T)
        if not det: continue
        # Arbitrary symmetric third jet of the free energy.
        C={(i,j,k):vec(1)[0] for i in range(n) for j in range(i,n) for k in range(j,n)}
        def Cx(a):
            return [[sum(C[tuple(sorted([i,j,k]))]*a[k] for k in range(n)) for j in range(n)] for i in range(n)]
        d=Q(3,7)
        f,g=vec(n),vec(n)
        du,dv=[scale(-d*d,mv(Z,a)) for a in [f,g]]
        # Free energy potential-Hessian = -T, so k(u) has C as second jet.
        d2u=mv(Z,mv(Cx(du),dv))
        Pk=vec(n)
        PT=sym(n)
        h=mv(Z,Pk)
        direct=dot(d2u,Pk)-dot(du,mv(PT,dv))
        M=msub(PT,Cx(h))
        assert direct==-d**4*dot(mv(Z,g),mv(M,mv(Z,f)))
        # Check I = u k - F, with k affine in X, by product differentiation.
        u,k=vec(n),vec(n)
        i2=dot(d2u,k)+d*d*(dot(du,g)+dot(dv,f))-dot(k,d2u)+dot(du,mv(T,dv))
        assert i2==-d**4*dot(mv(Z,g),mv(T,mv(Z,f)))
        count+=1
    fmt("O53 symmetric third jets and entropy Hessian",count)
def copies():
    count=0
    while count<48:
        C=randmat(8,9)
        # Independently construct a kernel vector from all signed maximal minors.
        b=[(-1)**j*invdet([v[:j]+v[j+1:] for v in C])[1] for j in range(9)]
        bb=dot(b,b)
        if not bb: continue
        assert mv(C,b)==[0]*8
        assert sum(map(abs,b))**2<=9*bb
        base=eye(4)
        candidate=[]
        for i in range(4):
            col=[]
            for j in range(4):
                z=[[Q(rng.randrange(-10,11),1000) for k in range(9)] for l in range(9)]
                D=plus(z,eye(9)) if i==j else z
                y=dot(b,mv(D,b))/bb
                assert abs(y-base[i][j])<=Q(9,100)
                col.append(y)
            candidate.append(col)
        assert invdet(candidate)[1]!=0
        count+=1
    fmt("O57/O58 nullspace, 9-copy estimate, preserved rank",count)
def block():
    count=0
    while count<60:
        j,k=3,8
        L,X,Y,H=randmat(j,j),randmat(j,k),randmat(k,j),randmat(k,k)
        U,det=invdet(L)
        if not det:continue
        Z=mm(U,X)
        S=msub(H,mm(Y,Z))
        V,dets=invdet(S)
        if not dets:continue
        b,c=vec(j),vec(k)
        f0=mv(U,b)
        a=mv(V,sub(c,mv(Y,f0)))
        f=sub(f0,mv(Z,a))
        assert add(mv(L,f),mv(X,a))==b
        assert add(mv(Y,f),mv(H,a))==c
        A=[l+x for l,x in zip(L,X)]+[y+h for y,h in zip(Y,H)]
        assert invdet(A)[1]==det*dets
        # Check self-adjoint quadratic cancellation in (O72)-(O73).
        p,d,T=vec(k),Q(4,13),sym(k)
        l=vec(k); beta=sum(l)
        assert (2*d*beta-d*(2*beta), -d*d*beta+d*d*(2*beta)/2)==(0,0)
        assert dot(p,mv(T,l))==dot(l,mv(T,p))
        count+=1
    fmt("O67/O72/O73/O74 full Schur/determinant and pairing",count)
def axes():
    count=0
    for r,d,x,y,z in product([Q(1,31),Q(5,14),Q(5,2)], [Q(1,3),Q(5,12)], *[range(-4,5)]*3):
        scale0=d/r
        assert -r*x+(y+z)/scale0==(-d*x+y+z)/scale0
        n=[-r,1,1]
        I=eye(3)
        for i in range(3):
            M=I[:i]+I[i+1:]
            U=solve(M+[n],[0,0,-1])
            assert mv(M,U)==[0,0] and dot(n,U)==-1
        assert invdet([I[0],add(I[1],I[2]),n])[1]==0
        count+=1
    fmt("O4/O38/O100 rescaling and exact reading ranks",count)
if __name__=="__main__":
    shape()
    thermal()
    hess()
    copies()
    block()
    axes()
    print("Exact finite algebra OK. No thermodynamic limit tested.")


# Independent certificate with rational error bounds: O5, J=3.
# Interval class and the polynomial rule from verify_shape.py, [H].
from fractions import Fraction as F
from itertools import product
from math import factorial, isqrt

if not __debug__:
    raise SystemExit("Run with assertions enabled")
L = 1 << 160

def iroot3(x):
    assert x >= 0
    if x == 0:
        return 0
    a = 1 << ((x.bit_length()+2)//3)
    while True:
        b = (2*a+x//(a*a))//3
        if b >= a:
            assert a**3 <= x < (a+1)**3
            return a
        a = b

class I:
    """Closed interval [l/L,h/L]. Constructor arguments are scaled integers."""
    __slots__ = ('l','h')
    def __init__(self,l,h):
        assert type(l) is int and type(h) is int and l<=h
        self.l,self.h=l,h
    def __neg__(x):
        return I(-x.h,-x.l)
    def __add__(x,y):
        y=iv(y)
        return I(x.l+y.l,x.h+y.h)
    __radd__=__add__
    def __sub__(x,y):
        return x+(-iv(y))
    def __rsub__(x,y):
        return iv(y)+(-x)
    def __mul__(x,y):
        y=iv(y)
        p=(x.l*y.l,x.h*y.l,x.l*y.h,x.h*y.h)
        return I(min(p)//L,-((-max(p))//L))
    __rmul__=__mul__
    def inv(x):
        if x.h<0:
            return -((-x).inv())
        assert x.l>0
        return I(L*L//x.h,-((-L*L)//x.l))
    def __truediv__(x,y):
        return x*iv(y).inv()
    def __rtruediv__(x,y):
        return iv(y)*x.inv()
    def __gt__(x,y):
        return x.l>iv(y).h
    def __lt__(x,y):
        return x.h<iv(y).l
    def __abs__(x):
        return I(min(abs(x.l),abs(x.h)) if x.l*x.h>0 else 0,max(abs(x.l),abs(x.h)))
    def sqrt(x):
        assert x.l>=0
        return I(isqrt(x.l*L),isqrt(x.h*L)+1)
    def cbrt(x):
        assert x.l>=0
        return I(iroot3(x.l*L*L),iroot3(x.h*L*L)+1)

def iv(x):
    if type(x) is I: return x
    if type(x) is int: return I(x*L,x*L)
    assert type(x) in (str,F)
    q=F(x)*L
    return I(q.numerator//q.denominator,-((-q.numerator)//q.denominator))

def span(a,b):
    return I(iv(a).l,iv(b).h)
def pm(e):
    return span(-iv(e),iv(e))

def atan1(q):
    # alternating bounds, q>1
    a=sum(F((-1)**k,(2*k+1)*q**(2*k+1)) for k in range(50))
    return span(a,a+F(1,101*q**101))

PI=16*atan1(5)-4*atan1(239)
assert PI>"3.14159265358979323846" and PI<"3.14159265358979323847"
def rule():
    # integral mean on [-1,1], exact polynomials of degrees 0..24
    a=[10000,9914,9659,9239,8660,7934,7071,6088,5000,3827,2588,1305]
    nodes=[F(x,10000) for x in a+[0]+[-u for u in a[::-1]]]
    weights=[]
    for x in nodes:
        p=[F(1)]
        for y in nodes:
            if x!=y:
                p=[(l-y*r)/(x-y) for l,r in zip([0]+p,p+[0])]
        weights.append(sum(p[j]/(j+1) for j in range(0,25,2)))
    assert min(weights)>0
    for j in range(25):
        assert sum(w*x**j for w,x in zip(weights,nodes)) == (0 if j%2 else F(1,j+1))
    return [(iv(x),iv(w)) for x,w in zip(nodes,weights)]

RULE=rule()
PANELS=128

# The H3 root box was proved in [H], by verify_shape.py.  Work on the
# entire box, with outward rounding at fixed denominator 2^160.
def harmonic3():
    z,w=[iv(x)+pm(F(1,10**12)) for x in ('-.43811448391674','-.38234072686243')]
    # See Appendix of [O]. Upper bound on each normalized integrand is 1e6.
    err=4*10**6*F(1,8)**25*F(8,7)
    assert err<F(1,10**15)
    moments=[1,2,-2,4,5]
    sums=[iv(0) for i in range(21)]
    for e in (-1,1):
        d=1-e*z
        for j in range(PANELS):
            for a,wt in RULE:
                y=(2*j+1+a)/(2*PANELS)
                t=y*(2-y)
                x=z+e*d*t*t*t
                xt=1-t*t*t
                P=1+2*w*(x+z)
                V=(P*d).cbrt()
                Z=e*t*V
                J=wt*6/PI*(d/((1+t+t*t)*(1+e*x))).sqrt()
                Z2=Z*Z
                b=J*t*t
                cols=[b*Z,b*Z2,J/(V*V),b*Z2*Z2,b*Z2*Z2*Z]
                vals=cols+[b*Z*x*(4*x*x-3)]
                # Differentiate the cubic-root and density factors after
                # cancelling the apparent singularities, with p=0.
                pdr=(4*(x*x+x*z+z*z)-3)
                for jd,vd in (((-e/d-e*xt/(1+e*x))/2,(-e/d+2*w*(1+xt)/P)/3),
                              (0,2*(x+z)/P/3),(0,pdr/P/3)):
                    vals += [v*(jd+k*vd) for v,k in zip(cols,moments,strict=True)]
                sums=add(sums,vals)
    M,A,B,C,D,V3,*dr=[x/PANELS+pm(err) for x in sums]
    # Form the 2 by 3 matrix of constraints, solve by Cramer's rule.
    cs=[]
    for j,du in enumerate((-1-4*w*z,1-2*z*z,3*z-4*z*z*z)):
        dm,da,db,dc,dd=dr[5*j:5*j+5]
        cs.append([du-da*M-A*dm,da*B+A*db])
    (a,c),(b,d),(x,y)=cs
    det=a*d-b*c
    assert det<"-.25"
    z1,w1=(b*y-d*x)/det,(c*x-a*y)/det
    dm,da,db,dc,dd=[dr[i]*z1+dr[i+5]*w1+dr[i+10] for i in range(5)]
    # Computing R1 directly as (D/M-A^2)/(C-A^2), R2 as
    # (C-A^2)/(A-M^2)^2 avoids the normalized moment formulas in the Arb script.
    U=C-A*A
    Vm=A-M*M
    N=D/M-A*A
    dU=dc-2*A*da
    dV=da-2*M*dm
    dN=dd/M-D*dm/(M*M)-2*A*da
    conv=A*V3/2
    s1=(dN*U-N*dU)/(U*U)*conv
    s2=(dU*Vm-2*U*dV)/(Vm*Vm*Vm)*conv
    for label,v,lo,hi in [
        ("E X cos(3 theta)",V3/A.sqrt(),"-.031047","-.031046"),
        ("dR1/deta",s1,"-.012548","-.012547"),
        ("dR2/deta",s2,"-.001328","-.001327")]:
        assert v>lo and v<hi
        print(f"O5, J=3: {lo} < {label} < {hi}")
if __name__=="__main__":
    harmonic3()
