"""Ball enclosures via analytic quadrature of the subtracted integrand and a series."""
import flint
from flint import acb,arb,ctx
import sys
if sys.flags.optimize: raise RuntimeError("Assertions required")
ctx.prec=256
print("python-flint",flint.__version__,"precision",ctx.prec,"bits")
pi=arb.pi()
def case(a,b,c,j):
    d=arb(a)/b;g=arb(c)/j
    chi=d*(1-d)**2;W0=g/(2*pi.sqrt())
    q=chi*g;T=arb(12)
    assert 0<q<1
    def f(x,analytic):
        u=q*(-x*x).exp()
        return -(1-u).log(analytic=analytic)-u
    integral=acb.integral(f,0,T,rel_tol=arb("1e-60"),abs_tol=arb("1e-60"))
    assert integral.is_finite() and integral.imag.contains(0)
    # -log(1-u)-u <= u^2 / (2(1-u)), int_T^infty exp(-2x^2) <= exp(-2T^2)/(4T).
    tail=q*q*(-2*T*T).exp()/(8*T*(1-q))
    y=(d-chi)*W0/2-(integral.real+arb(0,tail.abs_upper()))/(2*pi)
    assert y.is_finite() and y.rad()<arb("1e-50")
    n=64
    while q**(n+1)/(1-q)>arb("1e-65"):
        n*=2
        assert n<=32768
    L=sum(q**i/(i*arb(i).sqrt()) for i in range(1,n+1))
    bound=q**(n+1)/((n+1)*arb(n+1).sqrt()*(1-q))
    v=d*W0/2-(L+arb(0,bound.abs_upper()))/(4*pi.sqrt())
    assert y.overlaps(v) and v.rad()<arb("1e-50")
    if (a,b,c,j)==(1,3,1,1):
        assert y>arb("0.02492762632719257196758") and y<arb("0.02492762632719257196761")
        assert (-d*d/2+arb(1)/18).contains(0)
    print(f"d={a}/{b} g={c}/{j} N={n}")
    print("integrated response",y.str(42,radius=True))
    print("spectral series    ",v.str(42,radius=True))
for params in [(1,3,1,1),(1,5,2,1),(1,2,4,1),(18,25,5,1),(1,3,33,5)]:
    case(*params)
print("All interval comparisons passed. This checks the coefficient only.")
