"""Finite consistency checks for the second edition. Python 3.10+, standard library.
All logarithms use normalized Poisson probabilities. The tests do not verify
thermodynamic or variational limits.
"""
from itertools import product
from math import exp, fsum, isclose, log
from rodchecks import coex
from renewal import free_integral

def close(a,b):
    assert isclose(a,b,rel_tol=2e-12,abs_tol=2e-12), (a,b)

def pressure(V, z, t):
    """Free rods of length 1 in a box of length V, with Poisson reference z."""
    return log(free_integral(z*exp(t), V))/V-z

def coordinates():
    h, r1, r2, _ = coex(8.)
    z = exp(h)
    n = 0
    for V, rho, t in product((1.,2.25,4.,11.5), (r1,r2,(r1+r2)/2), (-.9,0.,.6,1.7)):
        # The linear energy term for a fixed correction is the same in both
        # references, so we can omit it from this comparison.
        def J(ref, off):
            return pressure(V,ref,off)-off*rho
        close(J(1.,h+t)-J(z,t), z-1-h*rho)
        close(J(1.,h+t)-J(1.,h), J(z,t)-J(z,0.))
        close(exp(h+t), z*exp(t))
        n+=1
    # Recover the mass coefficient and offset from the two contact equations.
    log_activity=lambda r: log(r/(1-r))+r/(1-r)
    c = (log_activity(r1)-log_activity(r2))/(r2-r1)
    t = c*r1+log_activity(r1)-h
    close(c,-8.)
    close(t,0.)
    close(h+t,h)
    assert abs(h)>1
    print(f"Sections 17 and 23: {n} finite reference changes and gaps: PASS")
    print(f"Contact equations: c={c:.9f}, offset={abs(t):.9f} (absolute), field={h+t:.9f}")

def band_tests():
    """Appendix C.2. The two allowed finite intervals and the infinite tail
    give a closed form for the normalization. Check it by quadrature and
    compare the gap product with exterior-only and conditional terms separately.
    """
    def simpson(f,l,r,n=200):
        h=(r-l)/n
        return h/3*(f(l)+f(r)+fsum((4 if j%2 else 2)*f(l+h*j) for j in range(1,n)))
    cases=0
    regression=0
    for p, lam in product((.3,.95,1.8),(0,1)):
        def weight(x):
            if x<1 or 1.5<x<1.75: return 0.
            return exp(lam) if 1<x<1.25 else 1.
        # Values at jump endpoints do not affect the integral. Use the
        # respective one-sided formula on each integration interval.
        total=(exp(lam)*(exp(-p)-exp(-1.25*p))+exp(-1.25*p)
               -exp(-1.5*p)+exp(-1.75*p))/p
        z=1/total
        split=(simpson(lambda x:exp(lam-p*x),1.,1.25)
                +simpson(lambda x:exp(-p*x),1.25,1.5)
                +exp(-1.75*p)/p)
        close(z*split,1.)
        assert weight(.8)==weight(1.6)==0 and weight(1.1)==exp(lam)
        if lam==1:
            d0=9/8
            # No interior particles: the conditional factor is one.
            gap_density=z*exp(-p*d0)*weight(d0)
            old_formula=z*exp(-p*d0)
            corrected=old_formula*exp(lam)
            close(gap_density,corrected)
            close(gap_density/old_formula,exp(1.))
            assert gap_density>2*old_formula
            regression+=1
        for n in range(1,5):
            for gaps in product((.85,1.1,1.32,1.62,1.88),repeat=n):
                points=[0.]
                lhs=1.
                for x in gaps:
                    points.append(points[-1]+x)
                    lhs*=z*exp(-p*x)*weight(x)
                distance=points[-1]
                # n gaps, n-1 interior points. The conditional interaction
                # includes only pairs containing at least one interior point.
                cond=z**(n-1)
                for i,x in enumerate(points):
                    for j in range(i+1,n+1):
                        if (i,j)!=(0,n):
                            cond*=weight(points[j]-x)
                outside=z*exp(-p*distance)*weight(distance)
                close(lhs,outside*cond)
                if n==1 and lam==1 and gaps[0]==1.1:
                    close(cond,1.)
                    close(lhs/(z*exp(-p*distance)),exp(1))
                    regression+=1
                cases+=1
    assert regression==6
    print("C.2 conditional energy excludes exterior pair: PASS (6 empty-interval regressions, including D=9/8)")
    print(f"Appendix C.2: 6 gap normalizations, {cases} ordered configurations: PASS")

def incompatible_data():
    # Exact arithmetic for the example of Appendix D.  An additional low
    # pair-density example uses the same bound at a different range.
    from fractions import Fraction as F
    for rho,k,L,expected in [(F(3,4), F(9,16),2, -F(3,128)),
                             (F(1,2), F(1,1000),4, -F(1741,32000))]:
        t=F(1,2)                         # t / a
        mass=(1-F(1,L))**2               # integral of g_L on allowed displacements
        pressure_bound=(t+F(1,2*L))**2/2
        entry=pressure_bound-t*rho+k*mass/2
        assert entry == expected and entry < 0
        if rho==F(3,4):
            assert 2*rho + k - 4*rho**2 == -F(3,16)
            assert pressure_bound==F(9,32) and k*mass/2==F(9,128)
    print("Appendix D: count variance = -3/16, objective bound = -3a/128: PASS")
    print("Additional case: rho=1/2, k=1/1000 outside unit core, bound = -1741a/32000: PASS")

if __name__ == '__main__':
    if not __debug__: raise RuntimeError("Run with assertions enabled.")
    coordinates()
    band_tests()
    incompatible_data()
