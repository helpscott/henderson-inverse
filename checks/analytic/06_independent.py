"""Independent local and coefficient checks for the FR / AC review. Standard library only."""
from collections import defaultdict
from itertools import product
from fractions import Fraction as Q
from math import exp, sqrt, pi, fsum

def support():
    # Bits -3...3 can be extended by zeros on a ring of size >=20.
    projected = defaultdict(set)
    enlarged = defaultdict(set)
    for bits in product((0,1), repeat=7):
        b = lambda i: int(any(bits[3+i-2:3+i+3]))
        last = b(0)*b(1)
        projected[bits[1:6]].add(last)
        enlarged[bits[1:]].add(last)
    ambiguous = sorted(k for k,v in projected.items() if len(v)>1)
    assert ambiguous==[(1,0,0,0,0)]
    assert all(len(v)==1 for v in enlarged.values())
    print('7-bit noise masks:', 2**7, 'ambiguous N2 projections:', ambiguous)
    print("N2 plus i+3: all",len(enlarged),"projections determine the active last cell.")
    print('witness (-3..3): 0100000 -> excluded, 0100001 -> included')

def simpson(f, a, b, n):
    assert n%2==0
    h=(b-a)/n
    return h/3*fsum(f(a+h*i)*(1 if i in (0,n) else (2 if i%2==0 else 4))
                    for i in range(n+1))

def coeff(d,g):
    # w(xi)=g exp(-xi^2), W(0)=g/(2 sqrt(pi)). chi=d(1-d)^2.
    chi=d*(1.-d)**2
    W0=g/(2*sqrt(pi))
    # Directly integrate the fixed-density response in s and xi, no logarithms.
    def ci(x):
        w=g*exp(-x*x)
        return simpson(lambda s: w*chi*chi*s*w/(1-chi*s*w),0.,1.,384)
    a=-.5*(W0*(chi-d)+simpson(ci,0.,9.,640)/pi)
    # Expand the log independently and integrate each Gaussian in closed form.
    b=d*W0/2-fsum((chi*g)**j/(j**1.5) for j in range(1,512))/(4*sqrt(pi))
    assert abs(a-b)<3e-11
    print(f'd={d:.8f}, g={g:.2f}  response={a:.14f} series={b:.14f} abs.diff={abs(a-b):.2e}')
    return b

def riccati():
    # Exact Taylor identities for a frequency mode: H'=w*(chi+H)^2.
    # k is the order in s; the sequence of exact integral coefficients also
    # checks that the chi*W(0) piece is removed just once.
    modes=0
    for chi in (Q(4,27), Q(1,12), Q(2,19)):
        for w in (Q(0),Q(1,10),Q(1),Q(5),Q(25,4)):
            assert chi*w<1
            a=[chi]
            for k in range(31):
                deriv=w*sum(a[j]*a[k-j] for j in range(k+1))
                a.append(deriv/(k+1))
                assert a[-1]==chi**(k+2)*w**(k+1)
                # [s^(k+1)] integral_0^s w*(chi+H) ds
                assert w*a[k]/(k+1)==(chi*w)**(k+1)/(k+1)
            modes+=1
    print('Exact Riccati + integration coefficient checks:',modes,'modes, orders 1..31')

def main():
    support()
    riccati()
    x=coeff(1/3,1.)
    assert abs(x-0.02492762632719257196759)<1e-16
    for d,g in ((0.20,2.),(0.5,4.),(0.72,5.)):
        coeff(d,g)
    print("All checks passed. Quadratures are floating-point checks, not certified interval bounds.")
if __name__=='__main__':
    main()
