"""Finite arithmetic checks for the conditional proofs and abstract obstruction.
Python 3 standard library. These calculations do not certify any infinite limit.
"""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
import hashlib
import math


def eps(j):
    return F(1, 2**(2*j+16))


def radius(index):
    return 4**(index+1)


def f_triangular_integral(r, t):
    # Direct integral of -P(h/r)/(2r) against (1-h/t)_+ over both signs.
    acc = F(0)
    for i, sign in enumerate([1, -1, -1, 1]):
        a, b = F((i+2)*r, 4), min(F((i+3)*r, 4), t)
        if a < b:
            acc -= sign*(b-a)*(1-F(a+b, 2*t))/r
    return acc


def check_channels():
    count = 0
    for i in range(1, 51):
        for j in range(1, 51):
            assert f_triangular_integral(radius(i), radius(j)) == (-F(1,16) if i == j else 0)
            count += 1
    print("exact pair integrals verified:", count)


def huber(x):
    if abs(x) < 3:
        return x*x/2
    return 3*abs(x) - F(9,2)


@lru_cache(None)
def verify_group(j, length, event, activated):
    # For a fixed group, directly enumerate its finite table. No precomputed winner.
    e = eps(j)
    rows = []
    for flags in product([0,1], repeat=length+1):
        b = F(flags[0])
        a = tuple(2*e*f for f in flags[1:])
        amt = sum(a, F(0))
        p = e**2*b**2/2+sum((t*t for t in a), F(0))/2+2*e*amt+e**2*huber(b+amt/e)
        lin = -2*e**2*event*b
        if activated >= 0:
            lin -= 6*e*a[activated]
        rows.append((p+lin,b,a))
    rows.sort()
    assert rows[0][0] < rows[1][0]
    _, b, a = rows[0]
    z = b+sum(a, F(0))/e
    assert z <= 2
    assert b+z == 2*event
    for i, u in enumerate(a):
        r = u+e*z-6*e*(i==activated)
        if u:
            assert r == -2*e
        else:
            assert abs(r) <= 2*e
    return b, a, len(rows)


def check_table():
    trials = 0
    bitstrings = 0
    h = hashlib.sha256()
    for n in range(1, 11):
        for x in product((0,1),repeat=n):
            bmass = F(0)
            other = F(0)
            bitstrings += 1
            for j in range(1,n+1):
                activated = next((l-j-1 for l in range(j+1,n+1)
                                  if x[j-1] and x[l-1]),-1)
                b,a,N = verify_group(j,n-j,x[j-1],activated)
                assert b == int(bool(x[j-1]) and activated < 0)
                assert all(t == 2*eps(j)*(i==activated) for i,t in enumerate(a))
                trials+=1
                bmass += b
                other += sum(a)
            assert bmass == int(any(x))
            assert 0 <= other < F(1,4)
            assert other == 2*sum(eps(j) for j in range(1,n) if x[j-1] and any(x[j:]))
            h.update(f"{x} {bmass} {other}\n".encode())
    print("all nonempty bit strings of lengths 1 to 10:", bitstrings)
    print("component optima with repetitions:",trials)
    print("independent component tables evaluated:", verify_group.cache_info().misses)
    print("bit strings and minimizing norms SHA-256:",h.hexdigest())
    # bound sqrt(192) by 14
    assert F(1,16)+F(8,3*2**16)+F(14,2**8)<F(1,4)
    print("absolute bound for the random retention field: passed")


def check_block():
    # Count ordered block displacements directly. The two factors should agree
    # exactly, including the gap and the oscillatory Fourier bound.
    tests=0
    max_err=0
    for L in range(3,10):
        for gap in range(1,5):
            n=L+gap
            a=[F((13*j+23)%19,19) if j<L else F(0) for j in range(n)]
            def avg(values):
                return sum(values,F(0))/n
            def periodic(h):
                return avg(a[i]*a[(i+h)%n] for i in range(n))
            def ordinary(h):
                return avg(a[i]*a[i+h] for i in range(n) if 0<=i+h<n)
            for h in range(-3*n,3*n+1):
                cross = avg(a[i]*a[(i+h)%n] for i in range(L)
                            if (i+h)//n != 0 and (i+h)%n<L)
                avg_pair = avg(F(int(i<L and (i+h)%n<L)) for i in range(n))
                overlap = F(max(L-abs(h),0),n)
                assert periodic(h)-ordinary(h) == cross
                assert abs((avg_pair-overlap)-(1-F(max(L-abs(h),0),L)))<=F(2*gap,n)
                assert 0 <= cross <= min(1,F(abs(h),L))
                if abs(h)<=gap:
                    assert cross==0
                tests += 1
            # Compare Fourier calculation and direct computation on discrete tori.
            for pad in [0,n,3*n]:
                b=list(map(float,a))+[0.0]*pad
                m=len(b)
                from cmath import exp, pi
                ps=[abs(sum(v*exp(-2j*pi*k*j/m) for j,v in enumerate(b)))**2/(m*n)
                    for k in range(m)]
                for h in range(-n,n+1):
                    direct=sum(v*b[(j+h)%m] for j,v in enumerate(b))/n
                    via=sum(w*exp(2j*pi*h*k/m) for k,w in enumerate(ps))
                    max_err=max(max_err,abs(via-direct))
    assert max_err<1e-12
    print("ordered block displacement identities:",tests)
    print("finite spectral identity maximum roundoff:",format(max_err,'.4g'))


def check_jitter():
    # Condition on j iid grid points in one dimension. Compare the exact
    # averaged energy and the independently perturbed one before exponentiation.
    count=0
    for j in range(1,5):
        for x in product(range(4),repeat=j):
            def q(h):
                return [3,-2,1,-1][abs(h)] if abs(h)<4 else 0
            smoothed=sum(sum(F(q(x[b]+u-x[a]-v),9)
                             for u,v in product((-1,0,1),repeat=2))
                         for a in range(j) for b in range(a+1,j))
            energies=[]
            for delta in product((-1,0,1),repeat=j):
                energies.append(sum(q(x[b]+delta[b]-x[a]-delta[a])
                                     for a in range(j) for b in range(a+1,j)))
            assert F(sum(energies),3**j)==smoothed
            assert math.exp(-float(smoothed)) <= math.fsum(math.exp(-u) for u in energies)/len(energies)+1e-10
            count+=1
    print("independent jitter and Jensen examples:",count)


def check_signed():
    # Compare the integrated norm loss identity in the scalar lemma when the
    # candidate has arbitrary leakage into the forbidden region.
    v=(0,-2,1,0,4)
    n=0
    for w in product(range(-3,4),repeat=len(v)):
        s=sum(abs(i) for i in w)
        e=sum(abs(i-j) for i,j in zip(w,v))
        assert abs(s-e)<=sum(map(abs,v))
        assert all(abs(abs(i)-abs(i-j))<=abs(j) for i,j in zip(w,v))
        n+=1
    print("signed mass inequalities:",n)


def check_marker():
    # Test the empirical high-pass formula on finite exactly symmetric spectra
    # by independently summing spatial and spectral sides on three cyclic grids.
    err=0.
    for N in (19,41,67):
        for m in (1,2,3,5,7,11):
            c=[0.25 if t==0 else 1/(2+min(t,N-t))**2 for t in range(N)]
            def cs(t,h):
                return math.cos(2*math.pi*t*h/N)
            G=[sum(c[t]*cs(t,h) for t in range(N)) for h in range(N)]
            Gm=[sum(G[(h+i-j)%N] for i in range(m) for j in range(m))/m**2 for h in range(N)]
            eta=[sum(cs(t,i-j) for i in range(m) for j in range(m))/m**2 for t in range(N)]
            assert min(eta)>-1e-12
            assert min(Gm)>=2*c[0]-Gm[0]-1e-12
            for seed in range(1,7):
                w=[((min(i,N-i)*seed)%7-3)/N for i in range(N)]
                W=[sum(w[h]*cs(t,h) for h in range(N)) for t in range(N)]
                spatial=sum(w[h]*(Gm[0]-Gm[h]) for h in range(N))
                spectral=sum(c[t]*eta[t]*(W[0]-W[t]) for t in range(N))
                err=max(err,abs(spatial-spectral))
                assert spatial <= G[0]*max(eta[t]*max(W[0]-W[t],0.) for t in range(N))+1e-11
    assert err<1e-10
    print("108 one-sided spectral examples, maximum roundoff:",format(err,'.4g'))


if __name__=="__main__":
    check_channels()
    check_table()
    check_block()
    check_jitter()
    check_signed()
    check_marker()
    print("PASS. Finite checks only. No thermodynamic or computability claim is proved by this run.")
