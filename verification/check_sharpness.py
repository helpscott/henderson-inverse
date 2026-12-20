"""ME21--35. Exact signed marginals and finite interval checks, not a proof of a rate."""
from fractions import Fraction as F
from itertools import product, combinations
from math import comb
from flint import ctx, arb
from check_entropy import A, pressure, sigma, field, bisect, hull

ctx.prec = 280


def shifted_moments():
    # Three slots. Empty or one point, at one of three interior labels per slot.
    states = list(product(range(4), repeat=3))
    pts = {s: frozenset(3*i+x for i,x in enumerate(s) if x) for s in states}
    signed = {s: F((-1)**(3-len(pts[s])), 3**len(pts[s])) for s in states}
    counter = wrong = 0
    for n in range(4):
        for chosen in combinations(range(1, 10), n):
            subset = set(chosen)
            v = sum(signed[s] for s in states if subset <= pts[s])
            good = F(1,27) if len({(u-1)//3 for u in chosen}) == 3 else F(0)
            assert v == good
            # A missing empty layer destroys normalization.
            if n == 0:
                assert sum(signed[s] for s in states if pts[s]) != v
            counter += 1
    # Check all clipped windows represented by sets of retained point labels.
    for mask in range(1 << 9):
        active = {i+1 for i in range(9) if mask & (1 << i)}
        value = sum(signed[s]*comb(len(pts[s]&active),3) for s in states)
        expect = F(1)
        for l in (1,4,7):
            expect *= F(len(active & {l,l+1,l+2}),3)
        assert value == expect
    count = 0
    for z in (F(1,9), F(1,3), F(7,5), F(2), F(5)):
        # A finite reference kernel with arbitrary legal positive weights.
        unnormalized = {s: z**len(pts[s]) * (7+sum(s)) for s in states}
        p = {s: x/sum(unnormalized.values()) for s,x in unnormalized.items()}
        chisq = sum(signed[s]**2/p[s] for s in states)
        radius = min(p[s]/abs(signed[s]) for s in states)
        for factor in (-4,-3,-2,1,2,3,4):
            eps = radius * F(factor,8)
            q = {s:p[s]+eps*signed[s] for s in states}
            assert min(q.values())>0 and sum(q.values())==1
            kl = sum(A(q[s])*A(q[s]/p[s]).log() for s in states)
            assert 0 < kl < A(eps**2*chisq)
            # One block may carry at most two of three labels in a cross-block triple.
            for k in (1,2):
                a = sum(comb(len(pts[s]),k)*q[s] for s in states)
                b = sum(comb(len(pts[s]),k)*p[s] for s in states)
                assert a == b
            assert sum(comb(len(pts[s]),3)*(q[s]-p[s]) for s in states) == eps
            count += 1
    for j in range(len(states)):
        # Remove one signed layer (a detectable bad alternative).
        bad = dict(signed)
        del bad[states[j % len(states)]]
        assert sum(bad.values()) != 0
        wrong += 1
    print("ME23 marginals",counter,"clippings",1 << 9,"finite KL bounds",count,"omitted layers detected",wrong)


def windows():
    tests = 0
    for j in range(1000):
        u = F(j,100)
        m = sum(u<=10*i and 10*i+8<=u+18 for i in range(-1,5))
        assert m >= 1
        # Explicit clipped-slot intersection formula for the partial blocks.
        val = 0
        for i in range(-1,5):
            v = 1
            for off in (3,7,11):
                x = 10*i + F(off,2)
                v *= 4*max(0,min(x+F(1,4),u+18)-max(x,u))
            val += v
        assert val >= m
        tests += 1
    print("ME24 phase shifts",tests,"TV witness denominator",comb(18,3))


def tangent_test():
    low, high, a = F(18,100), F(51,100), 8
    def roots(h):
        fn = lambda q: field(q)-a*q-h
        return (hull(*bisect(fn,F(1,10000),low,152)),
                hull(*bisect(fn,high,F(99,100),152)))
    def gap(h):
        l,r=roots(h)
        return pressure(r,a,h)-pressure(l,a,h)
    u,v=bisect(gap,F(-297,100),F(-278,100),96)
    h=hull(u,v)
    rr=[x.union(y) for x,y in zip(roots(A(u)),roots(A(v)))]
    level=pressure(rr[0],a,h)
    n=0
    for d in range(1,100):
        q = A(F(d,100))
        r = rr[0] if 2*q < sum(rr) else rr[1]
        delta = level - pressure(q, a,h)
        rate = sigma(r)-sigma(q)-field(r)*(q-r)
        corr = (q-r)**2*a/2
        assert delta > 0 and rate > 0 and (rate-delta-corr).contains(0)
        assert rate-delta+corr > 0  # intentionally wrong sign fails
        # The normalized pure-rod likelihoods select the nearest peak.
        costs = [t/(1-t)-field(t)*q for t in rr]
        assert (costs[0]-costs[1]).is_finite()
        assert (min(costs)-level+h*q+a*q*q/2-corr).contains(0)
        n+=1
    print("ME22/25 tangent, max likelihood and rejection of opposite sign",n)


def entropy(first,second):
    return sum(A(p)*A(p/q).log() for p,q in zip(first,second) if p)


def first_cell():
    # Independent finite kernels. Rows contain possible zeros, but all kernels have a reset.
    n=0
    for size in (3,4,5,7):
        pi=[F(1,size)]*size
        for reset in (F(1,5),F(1,3),F(2,3)):
            kernel=[[reset/size+(1-reset)*((i+1)%size==j)
                      for j in range(size)] for i in range(size)]
            for focus in range(size):
                for v in (F(1,5),F(2,5),F(4,5)):
                    mu=[(1-v)/size+v*(j==focus) for j in range(size)]
                    predicted=[sum(mu[i]*kernel[i][j] for i in range(size)) for j in range(size)]
                    M=max(max(row) for row in kernel)*size
                    TV=sum(abs(x-y) for x,y in zip(mu,pi))/2
                    chi=sum((x-y)**2/y for x,y in zip(predicted,pi))
                    assert chi <= M**2*TV**2
                    d=entropy(mu,predicted)
                    assert entropy(mu,pi) < 2*d+(1+A(chi)).log()
                    assert A(TV*TV*reset**2*2)<d
                    assert entropy(mu,pi)<d*(2+A(M**2/(2*reset**2)))
                    n+=1
    print("ME26 reset-kernel marginal estimates",n)


def latent_shift():
    # Visible marginal of a discrete analogue with a uniformly shifted partition
    # into consecutive triples. Integrate *out* the shift and the phase.
    p,r,theta=F(1,3),F(3,4),F(2,5)
    eps=F(1,108)
    nrows=0
    for m in range(5,13):
        n=m//5
        mass=score=second=cov=err=linear=phi=F(0)
        kl_obs=arb(0);kl_one=arb(0);loss=arb(0);bh=arb(0)
        for bits in product((0,1),repeat=m):
            w=sum(bits)
            a=p**w*(1-p)**(m-w); b=r**w*(1-r)**(m-w)
            triples=[]
            for i in range(m-2):
                ones=sum(bits[i:i+3])
                triples.append((-1)**(3-ones)/(p**ones*(1-p)**(3-ones)))
            # First marginalize partial triples: they contribute likelihood 1.
            total=F(0)
            for shift in range(3):
                prod=F(1)
                for x in triples[shift::3]:
                    prod*=1+eps*x
                total+=prod/3
            q=a*total
            S=sum(triples)/3
            t=sum(comb(sum(bits[5*i:5*i+5]),3) for i in range(n))
            mass+=q;score+=a*S;second+=a*S*S;cov+=a*t*S
            err+=a*(total-1-eps*S)**2
            linear+=(q-a)*t
            phi+=a*abs(S)
            mix=theta*q+(1-theta)*b;target=theta*a+(1-theta)*b
            kl_obs+=A(mix)*A(mix/target).log()
            kl_one+=A(q)*A(q/a).log()
            # Exact two positive terms bounding the entropy loss upon hiding the phase.
            loss+=A(theta*q)*A(target/(theta*a)).log()
            loss+=A((1-theta)*b)*A(target/((1-theta)*b)).log()
            bh+=A(a*b).sqrt()
            nrows+=1
        assert mass==1 and score==0 and cov==n and linear==n*eps
        assert second==F(m-2,9)*(1/(p*(1-p)))**3
        assert phi>0
        cap=(m+2)//3
        t=eps**2*(1/(p*(1-p)))**3
        assert err <= (1+t)**cap-1-cap*t
        assert 0<kl_obs<A(theta)*kl_one
        assert A(theta)*kl_one-loss<kl_obs
        assert (bh-(A(p*r).sqrt()+A((1-p)*(1-r)).sqrt())**m).contains(0)
    print("ME28-31 visible binary configurations",nrows,"window sizes",8,"shifts per window",3)


def short_windows():
    """ME32--35. Marginal cancellation by exhaustive integer counting.
    Count shifts directly on a half-mesh, including the half-open boundaries.
    The midpoint cubature is exact for affine functions of the gaps.
    """
    from collections import Counter
    triples = atoms = pairs = shifts = 0
    for b in (1,2,3,4,7,16):
        for n in (1,2,3,5):
            u=F(1,b)
            # h=u/(8n); coordinates in half units of h
            den=16*b*n
            h=F(2,den)
            length=2*den+den//b
            signed=Counter()
            tests=Counter()
            by_span=Counter()
            for k,i,j in product(range(den//2),range(n),range(n)):
                x=2*den+2*k
                y=x+den+2*n+2*i+1
                z=y+den+2*n+2*j+1
                pts=(x,y,z)
                assert 1*den < x < y < z < 7*den and 2*den < z-x < length
                by_span[z-x]+=1
                for degree in range(4):
                    for s in combinations(pts,degree):
                        signed[s]+=(-1)**(3-degree)
                triples+=1
            for pts,v in signed.items():
                order=len(pts)
                for j in range(min(2,order)+1):
                    for chosen in combinations(pts,j):
                        tests[chosen]+=v
                density=h**(3-order)*v
                if order==3: assert density==1
                if order==2:
                    assert -3*u/8<=density<0
                    pairs+=1
                if order==1: assert 0<density<=3*u**2/64
                if order==0: assert density==-u*u/64
                atoms+=1
            assert set(tests.values())=={0} and sum(abs(x) for x in signed.values())*h**3==u*u/8
            # Number of discrete shifts in one period that put all points in the window.
            # A crossing of the period cannot put all three inside, since length <= 3.
            count=closed=0
            for span,v in by_span.items():
                hits=extra=0
                for t in range(10*den):
                    last=(t+span)%(10*den)
                    hits+=t<length and last<length
                    extra+=t<=length and last<=length
                    shifts+=1
                count+=v*hits
                closed+=v*extra
            incidence=h**3*count/(10*den)
            assert incidence==u**3/1024 and count<closed
            assert h**3*sum(by_span.values())==u**2/64
            # A mistaken normalization to total triple mass one cannot have this rate.
            assert incidence/(u*u/64)!=incidence
    print("ME34-35 triple cells",triples,"signed atoms",atoms,"pair projections",pairs,"shifts",shifts)


def rare_events():
    def cost(t):
        if t==-1:
            return arb(1)
        x=A(t)
        return (1+x)*(1+x).log()-x
    binary = scales = 0
    for n in (2,3,7,11,19,31):
        for i,j in product(range(n+1),range(1,n)):
            if i==j:
                continue
            p=F(i,n)
            q=F(j,n)
            w=abs(p-q)
            d=entropy((p,1-p),(q,1-q))
            assert d>A(q)*cost(w/q)
            assert A(q)*cost(w/q)>cost(w)
            binary+=1
    for r in (1,2,4,8,32,1024,2**24):
        u=F(1,r)
        for mul in range(1,17):
            t=F(mul,16)/u
            assert cost(t)>A(t*t/(2*(1+t)))
            assert A(u*t*t)<4*cost(t)
            assert cost(3*t)<9*cost(t)
            assert 3*cost(t/3)<cost(t)
            scales+=1
    print("ME32-33 binary rare-event bounds",binary,"entropy scaling tests",scales)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    shifted_moments()
    windows()
    tangent_test()
    first_cell()
    latent_shift()
    short_windows()
    rare_events()
    print("PASS  Finite checks only. No assertion about an infinite-volume optimizer.")

