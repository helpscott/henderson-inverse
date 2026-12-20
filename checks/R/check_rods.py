"""Checks for the signed rods example and pressure bracketing (pp. 35--39).

Exact fractions for the geometric identities, independent double precision
computations for the pressure bounds and for conditional vacancy probabilities.
No Monte Carlo data, no claim of certification by floating-point arithmetic.
"""
from fractions import Fraction as R
from itertools import combinations
from math import exp, factorial, fsum, lgamma, log

def g(L,x):
    return max(L-abs(x),0)*R(1,L**2)
def f(L,x):
    return g(L,x)-g(2*L,x)
def signed_box(L,x):
    if 0<=x<L: return R(1,2*L)
    if L<=x<2*L: return -R(1,2*L)
    return R(0)
def piecewise_integral(knots, fn):
    s=sorted(set(knots))
    return sum(fn(R(x+y,2))*(y-x) for x,y in zip(s,s[1:]))
def sliding(L,pts):
    # Integrate the actual counts, with no use of the triangular formula.
    def diff(x):
        return sum(int(x<=t<x+L)-int(x+L<=t<x+2*L) for t in pts)
    knots = [t-j*L for t in pts for j in (0,1,2)]
    return R(piecewise_integral(knots,lambda x:diff(x)**2),4*L**2)
def check_triangles():
    count=0
    for L in (2,3,4,5,13,32):
        knots=[0,1,R(2*L,3),L,2*L]
        integral = 2*piecewise_integral(knots,lambda x:abs(f(L,x)))
        outside = 2*piecewise_integral(knots[1:],lambda x:abs(f(L,x)))
        assert integral==R(2,3)
        assert outside==integral-R(1,L)+R(3,4*L**2)
        assert piecewise_integral(knots,lambda x:f(L,x))==0
        for k in range(-7*L,7*L+1):
            h=R(k,3)
            points=[y+t for y in (0,h) for t in (0,L,2*L)]
            cov=piecewise_integral(points,lambda x:signed_box(L,x)*signed_box(L,x-h))
            assert cov==f(L,h)
        locations=(R(-7,4),R(0),R(1),R(5,2),R(15,4),R(17),R(38))
        for n in range(len(locations)+1):
            for pts in combinations(locations,n):
                energy=sum(f(L,y-x) for x,y in combinations(pts,2))
                assert 2*energy+R(n,2*L)==sliding(L,pts)>=0
                count+=1
    print(f"Triangular kernels: 6 exact areas, signed-box convolution and {count} count identities passed.")

def limiting(t,a):
    # Maximize S(r) + t r - a r^2/2 in (0,1).
    lo,hi=0.,1.
    for _ in range(64):
        r=(lo+hi)/2
        d=log((1-r)/r)-r/(1-r)+t-a*r
        if d>0: lo=r
        else: hi=r
    return r*(1+log((1-r)/r))+t*r-a*r*r/2,r

def pressure_lower(L,t,a):
    val,r=limiting(t,a)
    s=r/(1-r)
    # The renewal density vanishes on [0,1), then starts in [0,s].
    # Oscillations contract by at least the removed fraction exp(-s).
    # Hence ||k_r-r^2||_1 <= B = 2 r (r + s exp(s)).
    B=2*r*(r+s*exp(s))
    return val-B*(.25+abs(a)/2)/L

def pressure_upper(L,t,a):
    if a>=0:
        return limiting(t+.25/L+a/(2*L),a)[0]
    # Jensen block upper bound from (57), evaluated in log coordinates.
    Q=[n*log(L-n+1)-lgamma(n+1)+(t+.25/L)*n-a*n*n/(2*L)
        for n in range(L+1)]
    v=max(Q)
    return (v+log(fsum(exp(x-v) for x in Q)))/L

def pressure_check():
    print("Pressure secants for field 1, a= +/- 0.25, increment 1/8")
    print("L         lower at -0.25      upper at +0.25")
    h=.125
    for L in (4096,16384,65536):
        lo=(pressure_lower(L,1,-.25)-pressure_upper(L,1-h,-.25))/h
        hi=(pressure_upper(L,1+h,.25)-pressure_lower(L,1,.25))/h
        print(f"{L:6}      {lo:.8f}          {hi:.8f}")
        if L>=16384: assert lo>.501 and hi<.499
    M,r=limiting(1.,0.)
    assert abs(r-.5)<1.e-14 and abs(M-1)<1.e-14
    for t in (.4,1.,1.5):
        for a in (-.7,-.2,0,.3,.7):
            _,r=limiting(t,a)
            y=r/(-1/(r*(1-r)**2)-a)
            s=1.e-5
            actual=(limiting(t,a+s)[1]-limiting(t,a-s)[1])/(2*s)
            assert abs(actual-y)<2.e-10
    print("Derivative with respect to a: 15 centered differences passed.")

def partition(length):
    # Physical partition without the unit Poisson prefactor.
    if length<=0: return 1.
    return fsum(exp(n)*max(0.,length-n+1.)**n/factorial(n)
                for n in range(int(length)+2))
def renewal(t):
    if t<1: return 0.
    return fsum(exp(n-t)*(t-n)**(n-1)/factorial(n-1)
                for n in range(1,int(t)+1))
def check_cavities():
    count=0
    # For h>=3 the exclusion intervals leave three uncoupled intervals.
    # Compare direct vacancy integrals with the renewal bridge (59).
    for T in (4.,7.,10.,13.):
        for h in (3.,4.25,7.5,15.,20.):
            for left in (0.,.35,.85):
                for right in (0.,.25,.95):
                    a,b=-T+left,h+T-right
                    physical=partition(-1-a)*partition(h-2)*partition(b-h-1)/partition(b-a)
                    middle=renewal(h)
                    bridge=renewal(1-a)*middle*renewal(b+1-h)/renewal(b+2-a)
                    assert abs(bridge-exp(2)*physical)<1.e-12
                    count+=1
    print(f"Two-cavity probabilities vs. (59): {count} direct partition comparisons passed.")

if __name__=="__main__":
    check_triangles()
    pressure_check()
    check_cavities()
