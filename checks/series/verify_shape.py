#!/usr/bin/env python3
"""Rational certificate for [H] Lemma H3.
Only Python's standard library. All accepted bounds are checked by integer
inequalities. The independent shape_arb.py uses a different quadrature.
Run without -O. No files, environment variables or network are required.
"""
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
def sincos(x):
    # Taylor degree 39, both remainders at most 1/40! for |x|<=1
    assert abs(x)<1
    t=iv(1)
    ss=cc=iv(0)
    for i in range(40):
        if i%2: ss+=t*((-1)**(i//2))
        else: cc+=t*((-1)**(i//2))
        t=t*x/(i+1)
    e=pm(F(1,factorial(40)))
    return ss+e,cc+e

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
# Analytic continuation verified in [H] Section 4. Each branch of each
# integrand is bounded by 10000 in the disk of radius 1/32. The panel
# half-width is 1/256. The factor 4 is for integral + quadrature and +/-.
ERR=4*10000*F(1,8)**25*F(8,7)
assert ERR<F(1,10**17)

def integrals(z,w):
    vals=[iv(0)]*12
    for e in (-1,1):
        D=1-e*z
        for j in range(PANELS):
            for r,wt in RULE:
                y=(2*j+1+r)/(2*PANELS)
                # t=1-(1-y)^2 differs from the sine substitution in the Arb proof
                t=y*(2-y)
                t2=t*t
                t3=t*t2
                x=z+e*D*t3
                xz=1-t3
                P=1+2*w*(x+z)
                assert P>0 and D>0
                J=6/PI*(D/((1+t+t2)*(1+e*x))).sqrt()*wt
                V=(P*D).cbrt()
                v=e*t*V
                m=J*t2*v
                a=m*v
                b=J/(V*V)
                fs=[m,a,b,a*v*v,m*x,m*(2*x*x-1)]
                for jlog,vlog in [((-e/D-e*xz/(1+e*x))/2,(-e/D+2*w*(xz+1)/P)/3),
                                    (0,2*(x+z)/P/3)]:
                    fs.extend([m*(jlog+vlog),a*(jlog+2*vlog),b*(jlog-2*vlog)])
                vals=[a+b for a,b in zip(vals,fs)]
    m,a,b,C,v1,v2,mz,az,bz,mw,aw,bw=[r/PANELS+pm(ERR) for r in vals]
    u=-z-w*(2*z*z-1)
    fun=(u-a*m,a*b-iv(3)/2)
    jac=((-1-4*w*z-az*m-a*mz, 1-2*z*z-aw*m-a*mw),
         (az*b+a*bz,aw*b+a*bw))
    return fun,jac,(u,a,m/a.sqrt(),C/(a*a),a*v1,a*v2/w,C)

def root():
    z,w=iv("-.43811448391674"),iv("-.38234072686243")
    radius=iv('1e-12')
    f,_,_=integrals(z,w)
    Z,W=z+pm(radius),w+pm(radius)
    _,J,vals=integrals(Z,W)
    (a,b),(c,d)=J
    assert a*d-b*c<"-.25"
    U=[[iv("-1.562"),iv("1.632")],[iv("-.345"),iv("2.628")]]
    assert abs(U[0][0]*U[1][1]-U[0][1]*U[1][0])>1
    for i in range(2):
        err=sum(abs(int(i==j)-sum(U[i][k]*J[k][j] for k in range(2))) for j in range(2))
        res=abs(sum(U[i][k]*f[k] for k in range(2)))
        assert err<"0.002" and res/radius<"0.29"
    print("root: contraction + residual < .30, determinant < -.25")
    return Z,W,vals

U0, W0 = 20255, -38234
DEN = 100000
QDEN = 10**9
QLOW = [QDEN,427557962,457917965,457917965]
DLOW = 1099215963
RAD = 256
def local(Z,W,vals,N=2048):
    u,A,m,D,q1,q2,Q=vals
    assert D>F(DLOW,QDEN) and q1>F(QLOW[1],QDEN) and q2>F(QLOW[2],QDEN)
    assert 2/q1>"4.67" and 2/q1<"4.69" and 2/q2>"4.36" and 2/q2<"4.38"
    assert abs(m-iv(".29019"))<".00001" and D<"1.100"
    assert abs(u-iv(U0)/DEN)<".000001" and abs(W-iv(W0)/DEN)<".000001"
    a=iv(U0)/DEN+pm(F(1,RAD))
    c=iv(W0)/DEN+pm(F(1,RAD))
    d=pm(F(1,RAD))
    H=a*a+q1+q2*(c*c+d*d)
    # Q^(3/4)=sqrt(sqrt(Q^3)); lower bound raised to 4/3
    t=(Q*Q*Q).sqrt().sqrt()-iv(2)/RAD
    scale=iv(".82")
    assert t>0 and H<scale*(t*t*t*t).cbrt()
    eps=iv(".0083")
    se,ce=sincos(eps)
    sz=(1-Z*Z).sqrt()
    for e in (-1,1):
        x=Z*ce-e*sz*se
        y=sz*ce+e*Z*se
        assert e*(a+x+c*(2*x*x-1)+d*2*x*y)<0
    z=span(Z*ce-sz*se,Z*ce+sz*se)
    s,c0=sincos(2*eps)
    C,S=span(ce,1),pm(se)
    c2,s2=span(c0,1),pm(s)
    cp=c*c2+d*s2
    dp=d*c2-c*s2
    assert C+2*cp*(pm(1)+z)+2*dp*pm(1)>0
    M=[[iv(0)]*4 for i in range(4)]
    for j in range(N):
        r=span(F(j,N),F(j+1,N))
        t=r*(2-r)
        t2=t*t
        for e in (1,-1):
            D0=1-e*z
            x=z+e*D0*(t*t2)
            sy=(1-r)*((1+t+t2)*D0*(1+e*x)).sqrt()
            J=6/PI*(D0/((1+t+t2)*(1+e*x))).sqrt()
            for sign in (1,-1):
                y=sign*sy
                P=C+2*cp*(x+z)+2*dp*y
                assert P>0
                V=(P*D0).cbrt()
                weight=J/(V*V)
                xx=2*x*x-1
                v=[iv(1),C*x-S*y,c2*xx-2*s2*x*y,s2*xx+2*c2*x*y]
                for i in range(4):
                    for k in range(4):
                        M[i][k]+=v[i]*v[k]*weight
    for i in range(4):
        for k in range(4):
            M[i][k]=[iv(1),q1,q2,q2][i]*int(i==k)-M[i][k]*scale/(6*N)
    for l in range(4):
        print("pivot",l,">=",M[l][l].l*1000//L,"/ 1000")
        assert M[l][l]>[".46",".19",".04",".036"][l]
        for i in range(l+1,4):
            for j in range(l+1,4):
                M[i][j] -= M[i][l]*M[l][j]/M[l][l]

SHIFT=30
K=1<<SHIFT
SCALE=K**4
def basis(N):
    assert N>=16 and N%4==0
    # An interval recurrence encloses exp(2*pi*i*j/N).
    s,c=sincos(2*PI/N)
    x,y=iv(1),iv(0)
    co=[]
    for j in range(N):
        u=x*(K**3)
        n=(u.h+u.l)//(2*L)
        assert abs(u-n)<2
        co.append(n)
        x,y=x*c-y*s,y*c+x*s
    return [(co[j],co[(2*j)%N],co[(N//4-2*j)%N]) for j in range(N)]

def upper(V,M,B):
    a,b,c,d=V
    a*=K**3
    err=2*(abs(b)+abs(c)+abs(d))
    total=0
    for x,y,t in B:
        z=(abs(a+b*x+c*y+d*t)+err+M-1)//M
        r=int(z**(1/3))+1  # a suggestion only
        if r**3<z: r += 1
        assert r**3 >= z
        total+=z*r
    return total

def insideBOX(v,M):
    # v is the low corner in the chart b=1
    for j,o in [(0,U0),(2,W0),(3,0)]:
        if (v[j]*DEN-o*M)*RAD < -DEN*M: return False
        if ((v[j]+1)*DEN-o*M)*RAD > DEN*M: return False
    return True

def proof():
    boxes=leaves=inside=vertex=evals=0
    for i,k in [(0,1),(1,1),(2,1),(2,-1),(3,1)]:
        delta=sum(QLOW)-QLOW[i]
        corners = [p[:i]+(0,)+p[i:] for p in product([0,1],repeat=3)]
        old=[]
        for side in ([0,-1] if i!=2 else [k]):
            v=[0,0,side,0]
            v[i]=k
            old.append(tuple(v))
        for dep in range(16):
            if not old: break
            M=1<<dep
            N=16*M
            B=basis(N)
            data={}
            nxt=[]
            for v in old:
                boxes+=1
                if i==1 and insideBOX(v,M):
                    inside+=1
                    continue
                ok=True
                for u in corners:
                    w=tuple(x+y for x,y in zip(v,u))
                    if w not in data:
                        h = 4*sum(q*x*x for q,x in zip(QLOW,w))-delta
                        # H_low(w/M)-variance budget = h/(4*QDEN*M*M)
                        Q = upper(w,M,B)*N+42*SCALE
                        # Q_exact <= Q/(SCALE*N*N)
                        data[w] = h>0 and Q**3*QDEN*(4*QDEN*M*M)**2 < DLOW*h*h*(SCALE*N*N)**3
                    if not data[w]:
                        ok=False
                        break
                if ok:
                    leaves+=1
                else:
                    for p in corners:
                        nxt.append(tuple(2*x+y for x,y in zip(v,p)))
            vertex+=len(data)
            evals+=len(data)*N
            print("chart",i,k,"depth",dep,"boxes",len(old),"vertices",len(data),"split",len(nxt)//8)
            old=nxt
        assert not old
    print("boxes,excluded leaves,local leaves,vertices,grid points:",boxes,leaves,inside,vertex,evals)
    assert boxes==8*(boxes-leaves-inside)+8
if __name__=="__main__":
    local(*root())
    proof()
