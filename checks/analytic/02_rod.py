"""Validated numerics for K (32)-(33) and renewal linear response.
Python 3.12 with python-flint 0.9.0. No input data files or network.
These computations test coefficients. They do not estimate an unknown
constant for the true nonlinear free energy of the long-range gas.
"""
from math import factorial
from sys import flags
import flint
from flint import arb, ctx
if flags.optimize:
    raise SystemExit("Rerun with assertions enabled.")
ctx.prec = 224
pi = arb.pi()
d = arb(1)/3
p = d/(1-d)
chi = d*(1-d)**2
wzero = 1/(2*pi.sqrt())
def pr(x,digits=22):
    return x.str(digits,radius=True)
def errbox(x):
    return arb(0,x.abs_upper())

def continuum():
    n=75
    D=sum(chi**j/(j*arb(j).sqrt()) for j in range(1,n+1))
    tail=chi**(n+1)/((n+1)*arb(n+1).sqrt()*(1-chi))
    D=(D+errbox(tail))/(4*pi.sqrt())
    coef=d*wzero/2-D
    lower=11*wzero/138
    assert coef>lower>0
    print("continuum D =",pr(D))
    print("d W(0)/2 - D =",pr(coef))
    print("proved lower bound 11 W(0)/138 =",pr(lower))
    return D

def torus(D):
    prev=None
    for T in [2,4,8,16,32,64]:
        J=10*T
        a=(2*pi/T)**2
        val=-(1-chi).log()/(2*T)
        for j in range(1,J+1):
            val-=(-chi*(-a*j*j).exp()).log1p()/T
        tail=chi/(1-chi)*(-a*(J+1)**2).exp()/(T*(1-(-a*(2*J+3)).exp()))
        val+=errbox(tail)
        error=val-D
        assert error>0
        if prev is not None: assert error<prev
        prev=error
        print("T = %2d, discrete D - continuum D ="%T,pr(error,13))
    assert error<arb("1e-36")

def renewal():
    # A(x)=1+2 p sinc(x)+p^2 sinc(x/2)^2 = A(0)-x^2 V(x).
    # Only 0<=x<=1 enters the interval quadrature. Taylor at order 12
    # with the alternating-series tail stabilizes the subtraction at x=0.
    A=(1+p)**2
    def coeff(k):
        return 2*p/factorial(2*k+3)+2*p**2/factorial(2*k+4)
    a=[coeff(k) for k in range(13)]
    rest=errbox(coeff(13))
    def V(xx):
        v=a[-1]
        for t in reversed(a[:-1]):
            v=t-xx*v
        return v+rest
    assert (a[0]-arb(3)/16).contains(0)
    base=(d-chi)*wzero/2
    asym=d*a[0]/(8*A*A*pi.sqrt())
    print("lim R [dF/du(0)+d^2/2] =",pr(base))
    print("lim R^2 [base - R (dF/du(0)+d^2/2)] =",pr(asym))
    # Integrate z^2 exp(-z^2) exactly over each strip. Other factors
    # are enclosed simultaneously over every point of that strip.
    bins=4096
    step=arb(8)/bins
    def primitive(z):
        return pi.sqrt()*z.erf()/4-z*(-z*z).exp()/2
    weights=[]
    low=arb(0)
    for i in range(bins):
        high=primitive((i+1)*step)
        box=arb((2*i+1)*step/2,step/2)
        assert high-low>0
        weights.append((box*box,high-low))
        low=high
    last=None
    for R in [8,16,32,64,128,256]:
        area=arb(0)
        for zz,wt in weights:
            xx=zz/(R*R)
            v=V(xx)
            den=A-xx*v
            assert den>0
            area+=wt*d*v/(A*den)
        tail=R**2*(d/(1-p)**2+chi)*arb(-64).exp()/16
        correction=(area+errbox(tail))/(2*pi)
        linear=base-correction/R**2
        assert 0<linear<base
        if last is not None: assert linear>last
        last=linear
        print("R = %3d, scaled linear response ="%R,pr(linear,17),"; residual times R^2 =",pr(correction,14))
    assert (correction-asym).abs_upper() < arb("2e-9")

if __name__=="__main__":
    print("python-flint", flint.__version__, "precision",ctx.prec,"bits")
    torus(continuum())
    renewal()
    print("All finite interval checks passed.")
