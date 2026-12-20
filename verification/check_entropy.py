"""Finite, independent checks for ME and EN. Python 3.10+ and python-flint.
Run with assertions enabled. The interval tests use Arb, the rest rational arithmetic.
"""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from flint import arb, acb, ctx

ctx.prec = 280

def A(x):
    if isinstance(x, arb):
        return x
    z = F(x)
    return arb(z.numerator) / z.denominator

def sign(x):
    if x > 0:
        return 1
    if x < 0:
        return -1
    raise ArithmeticError("The interval does not decide the sign")

def bisect(fun, lo, hi, steps):
    lo, hi = F(lo), F(hi)
    assert lo < hi and sign(fun(A(lo))) == -1 and sign(fun(A(hi))) == 1
    for _ in range(steps):
        mid = (lo + hi) / 2
        if sign(fun(A(mid))) == -1:
            lo = mid
        else:
            hi = mid
    return lo, hi

def hull(u, v):
    return A(u).union(A(v))

def field(d):
    x = d / (1-d)
    return x.log() + x

def sigma(d):
    return d * (1-(d / (1-d)).log())

def pressure(d, a, h):
    return sigma(d) + h*d + a*d*d/2

def phases(a, left, right, h_lo, h_hi):
    left, right = F(left), F(right)
    assert left < F(1,3) < right
    for r in [left, right]:
        assert 1/(r*(1-r)**2) > a
    def roots(h):
        f = lambda d: field(d)-a*d-h
        low = hull(*bisect(f, F(1,10**6), left, 146))
        high = hull(*bisect(f, right, F(99,100), 146))
        return low, high
    def gap(h):
        l, r = roots(h)
        return pressure(r, a, h) - pressure(l, a, h)
    u, v = bisect(gap, h_lo, h_hi, 86)
    xl, xr = roots(A(u))
    yl, yr = roots(A(v))
    h, r1, r2 = hull(u, v), hull(xl, yl), hull(xr, yr)
    assert r1 < A(left) < A(right) < r2
    assert sign(gap(A(u))) == -1 and sign(gap(A(v))) == 1
    eq = pressure(r1, a, h)
    assert eq > 0 and (eq-pressure(r2, a, h)).contains(0)
    rho = A(F(1,3))
    weight = (r2-rho)/(r2-r1)
    second = weight*r1**2+(1-weight)*r2**2
    entropy = weight*sigma(r1)+(1-weight)*sigma(r2)-1
    assert rho**2 < second < rho
    assert (eq-1-h*rho-a*second/2-entropy).contains(0)
    assert (second-rho**2-(rho-r1)*(r2-rho)).contains(0)
    assert field(r1) < field(r2)
    # The isolated small-cell lower bound for ME16 has a nonzero margin.
    # Take a common test field midway between the two component fields.
    delta = (field(r2)-field(r1))/4
    y = (field(r2)+field(r1))/2
    odds = lambda t: t.exp()/(2+t.exp())
    assert odds(field(r1)) < odds(y-delta) < odds(y+delta) < odds(field(r2))
    args = [h, r1, r2, weight, second, entropy]
    print("ME   a=%d  rho=1/3   h, r1, r2, weight, c, s =" % a,
          " ".join(z.str(14, radius=False) for z in args))
    assert all(z.rad() < A("1e-20") for z in args)
    return second

def check_transition():
    n = 0
    for i in range(1, 20):
        r = A(F(i,20))
        x = r / (1-r)
        for j in range(40):
            u = A(F(j,40))
            # Directly integrate the transition into empty and nonempty layers.
            escape = (-x*(1-u)).exp()
            moving = acb.integral(lambda v, analytic: x*((-x)*(v-u)).exp(), u, 1)
            assert (escape + moving - 1).contains(0)
            arrivals = acb.integral(lambda y, analytic: r*x*((-x)*(u-y)).exp(), 0, u)
            stationary = (1-r)*x*(-x*u).exp() + arrivals
            assert (stationary-r).contains(0)
            if j == 0:
                returns = acb.integral(lambda y, analytic: r*((-x)*(1-y)).exp(), 0, 1)
                assert ((1-r)*(-x).exp()+returns-(1-r)).contains(0)
            # After n unit gaps the new truncated gamma term has jump r*x^n.
            for m in (4,7,11):
                Aend = x.exp()/(1+x)
                B = Aend*(-2*x).exp()*field(r).exp()
                th = (field(r)-x).exp()
                assert (B*th**m-r*x**m).contains(0)
            n += 1
    print("ME5  + AR9 pure rods   %d parameter-position pairs" % n)

def check_sliding():
    n = 0
    for count in range(1, 7):
        for xs in combinations(range(10), count):
            for L in (1, 2, 3, 5, 8):
                pair = sum((max(0, L-y+x) for x, y in combinations(xs, 2)))
                W = sum(sum(int(u <= x < u+L) for x in xs)**2 for u in range(-L, 11))
                assert W-count*L == 2*pair
                n += 1
    print("ME13 exact triangle / sliding counts  %d" % n)

def check_thinning():
    count = 0
    for K in range(2, 9):
        for n in range(K+1, K+5):
            inclusion = F(comb(n-2, K-2), comb(n, K))
            b = F(n*(n-1), K*(K-1))
            # Count all original pairs in every subsample, independent of formula.
            tally = {pair:0 for pair in combinations(range(n),2)}
            for subset in combinations(range(n),K):
                for pair in combinations(subset, 2):
                    tally[pair] += 1
            assert set(tally.values()) == {comb(n-2,K-2)}
            assert b*inclusion == 1
            for den in (50, 100, 997):
                p = 1-F(1,den)
                W = b*(1-p)
                u = 4*(W-1+p)/(3*p)
                assert 0 <= u <= 1
                assert p*(1-u+u/4)+W == 1
                assert (1-u)+4*u/4 == 1
                assert (1-u)+8*u/4 == 1+u
                for g in range(K+1):
                    assert (1-u)*comb(g,2)+u*comb(2*g,2)/4 == comb(g,2)+u*g/4
                    assert (1-u)*g+u*(2*g)/4 == (1-u/2)*g
                    count += 1
    print("EN10 exact mass, field, distinct pairs, copy pairs, cubic   %d" % count)

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions")
    check_transition()
    check_sliding()
    check_thinning()
    cs = [phases(*case) for case in (
        (8,".18",".51","-2.97","-2.78"),
        (10,".13",".60","-4.01","-3.18"),
        (12,".10",".65","-5.2","-3.45"))]
    assert cs[0] < cs[1] < cs[2]
    print("PASS  Arb 280 bits and exact rational checks. No thermodynamic limit tested.")

