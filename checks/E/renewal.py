"""Independent, finite checks for the exact hard-rod formulas in Sections 18 and 27.
No trajectory is used. All distances are in units of the rod length.
"""
from math import exp, log, fsum, floor, lgamma, factorial, isclose
from rodchecks import coex

def renewal(s, r):
    """Density of a renewal to the right of a hard rod at 0 for r > 0."""
    if r < 1:
        return 0.0
    terms=[s*exp(-s*(r-1.0))]
    for n in range(2,floor(r)+1):
        y=r-n
        if y>0:
            terms.append(exp(n*log(s)+(n-1)*log(y)-s*y-lgamma(n)))
    return fsum(terms)

def pair_density(rho,x):
    return rho*renewal(rho/(1-rho),abs(x))

def free_integral(z,length):
    """Grand integral without Poisson normalization, endpoints omitted."""
    if length<=0:
        return 1.0
    return 1+fsum(z**n*(length-n+1)**n/factorial(n)
                  for n in range(1,floor(length)+2) if length>n-1)

def bridge_checks():
    # Test (17) against the grand integral in the allowed intervals left over
    # after fixing the internal points. Include separations below the hard core.
    tests=0
    for s in [0.15,0.77,1.3,2.0]:
        z=s*exp(s)
        for V in [4.,4.75,10.,13.5]:
            for inside in [[.25],[1.1,1.65],[.4,1.4],[.5,2.35,3.6]]:
                pts=[-1.]+inside+[V+1.]
                gaps=[y-x for x,y in zip(pts,pts[1:])]
                lhs=1.0/renewal(s,V+2)
                rhs=z**len(inside)/free_integral(z,V)
                for h in gaps:
                    lhs*=renewal(s,h)
                    rhs*=free_integral(z,h-2) if h>=1 else 0.
                assert isclose(lhs,rhs,abs_tol=1.e-12,rel_tol=2.e-12), (s,V,pts,lhs,rhs)
                tests+=1
    return tests

def field_gap_checks():
    # Equation (13) after the interval identity, treating variance as a symbol.
    from fractions import Fraction as F
    for rho in [F(1,9),F(2,5),F(3,4)]:
        for delta in [F(1,7),F(4,3)]:
            a=delta/rho
            for L in [1,2,19,384]:
                for var in [F(0),F(23,17),F(500)]:
                    moment=(rho*L)**2 + var - rho*L
                    lhs=(delta+a/(2*L))**2/(2*a)-delta*rho+a*moment/(2*L**2)
                    rhs=a*var/(2*L**2)+a/(8*L**2)
                    assert lhs==rhs

if __name__=='__main__':
    field_gap_checks()
    print('Equation (13) algebra, exact rational coefficients: PASS')
    n=bridge_checks()
    print(f'Renewal bridge (17) checked against direct partition sums in {n} cases: PASS')
    h,r1,r2,p=coex(8.)
    for t in [0.,.1,.5,.9,1.]:
        rho=t*r1+(1-t)*r2
        c=t*r1**2+(1-t)*r2**2
        assert isclose(c-rho**2,t*(1-t)*(r1-r2)**2,abs_tol=1e-14)
        for r in [r1,r2,rho]:
            assert pair_density(r,.95)==0
            assert isclose(pair_density(r,1),r*r/(1-r),abs_tol=1e-14)
            assert isclose(pair_density(r,80),r*r,abs_tol=1e-12)
        print(f'low-density weight={t:4.2f}, mean density={rho:.7f}, mixture plateau={c:.7f}, single-gas plateau={rho*rho:.7f}')
