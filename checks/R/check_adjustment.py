"""Two independent finite checks of the moment adjustment (85)-(86).

Part A uses a continuum hard-rod interval, field 1, and the single even pair
test equal to 1/8 on 1<=|h|<2 (A=1/2). The two-variable restriction has
unknown shifts of field and of this test's coefficient. The full growing
family of tests is not needed to check signs, units and the Hessian.
Part B is only a two-state example to illustrate selection of a mixture.
It is not a proof of phase coexistence in a continuum Gibbs model.
"""
from decimal import Decimal as D, localcontext
from math import factorial, comb, sqrt, exp

def allowed(L):
    # Exact numerator for N ordered rod positions with s short internal gaps.
    # Give each long gap 2 and each short gap 1, then exclude short gaps
    # reaching 2 by inclusion-exclusion. The floating point model is not used.
    r=[(0,0,D(1))]
    for n in range(1,L+1):
        total=0
        for s in range(n):
            slack=L-2*(n-1)+s
            a=comb(n-1,s)*sum((-1)**j*comb(s,j)*max(slack-j,0)**n for j in range(s+1))
            assert a>=0
            total+=a
            if a:r.append((n,s,D(a)/factorial(n)))
        assert total==(L-n+1)**n
    return r

def test(L):
    table=allowed(L)
    rho=D(1)/2
    goal=rho*(1-D(-1).exp())/8
    def score(x,y):
        a=(1+x).exp()
        b=(-y/8).exp()
        aa=[D(1)]
        bb=[D(1)]
        for _ in range(L):
            aa.append(aa[-1]*a)
            bb.append(bb[-1]*b)
        p=[(n,-D(s)/8,c*aa[n]*bb[s]) for n,s,c in table]
        z=sum(w for n,k,w in p)
        q=sum(n*w for n,k,w in p)/z
        u=sum(k*w for n,k,w in p)/z
        h00=1+(sum(n*n*w for n,k,w in p)/z-q*q)/L
        h11=1+(sum(k*k*w for n,k,w in p)/z-u*u)/L
        h01=(sum(n*k*w for n,k,w in p)/z-q*u)/L
        H=z.ln()/L-1-rho*x+goal*y+(x*x+y*y)/2
        return H,q/L-rho+x,u/L+goal+y,h00,h11,h01
    x,y=D(0),D(0)
    # Numerical derivatives against exact finite moments.
    e=D('1e-16')
    for a,b in [(x,y),(D('0.06'),D('-0.03'))]:
        H,*g=score(a,b)
        for j in (0,1):
            d=e if j==0 else 0
            f=0 if j==0 else e
            r=score(a+d,b+f)
            s=score(a-d,b-f)
            for i,k in enumerate((j,2 if not j else 4,4 if not j else 3)):
                assert abs((r[i]-s[i])/(2*e)-g[k])<D('1e-28')
    for _ in range(20):
        H,g0,g1,p,q,r=score(x,y)
        if abs(g0)+abs(g1)<D('1e-35'):break
        det=p*q-r*r
        assert p>=1 and q>=1 and det>=1
        x-=(q*g0-r*g1)/det
        y-=(p*g1-r*g0)/det
    assert abs(g0)+abs(g1)<D('1e-35')
    # Signs in (86): density error=-x and physical (unsigned) bin error=8y.
    assert score(x,y)[0]<=score(D(0),D(0))[0]
    assert 0<rho-x<1 and goal+y>0
    assert abs(x)+abs(y)<D(1)/L
    print(f"{L:4}  x0={x:.10f} x1={y:.10f}  density={rho-x:.10f}  pair_bin={8*(goal+y):.10f}")
    return float(abs(x)+abs(y))

def two():
    # The second weight starts at exp(-sqrt(V)) relative to the first.
    # The tilt solves dH/dx=logistic(V*x-sqrt(V))-0.7+x=0.
    def logistic(y):
        t=exp(-abs(y))
        return 1/(1+t) if y>=0 else t/(1+t)
    target=.7
    prev=1
    for V in (100,10**4,10**6,10**8):
        lo=0.
        hi=2/sqrt(V)
        for j in range(90):
            x=(lo+hi)/2
            r=logistic(V*x-sqrt(V))
            if r+x<target:lo=x
            else:hi=x
        assert abs(r+x-target)<2.e-11
        assert 0<x<prev and logistic(-sqrt(V))<.00005
        prev=x
        print(f"V={V:9} shift={x:.9f}  adjusted weight={r:.9f}")
if __name__=="__main__":
    if not __debug__: raise RuntimeError("Assertions disabled")
    with localcontext() as ctx:
        ctx.prec=65
        print("Continuum rods, one pair test. Exact sector volumes and 65-digit optimization.")
        prev=1
        for L in (4,8,16,32,64,128):
            t=test(L)
            assert t<prev
            prev=t
        print("Field and pair gradients and Hessians passed 72 centered-difference comparisons.")
    print("Toy two-state selection with target second weight 0.7.")
    two()
