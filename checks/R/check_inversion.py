"""Independent finite analogues for pp. 8--9, 17--20. Python standard library.

This file is not a solver for the continuum problem. Its finite state space
allows exact summation, with the logarithms and linear solve in floating point.
The signed updates in the second test use only rational arithmetic.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import exp, fsum, log

SITES = range(4)
STATES = tuple(product((0, 1), repeat=4))
EDGES = tuple(combinations(SITES, 2))
# Full moment coordinates: total occupation, then all *unordered* edge counts.
FEATURES = tuple((sum(s),) + tuple(s[i]*s[j] for i, j in EDGES) for s in STATES)
F = range(1 + len(EDGES))
def dot(x, y):
    return fsum(a*b for a, b in zip(x, y))
def moments(prob):
    return [fsum(p*x[j] for p, x in zip(prob, FEATURES)) for j in F]
def synthetic_data(t, interaction):
    # Direct Hamiltonian calculation, independent of the dual solver.
    weights = []
    for s in STATES:
        H = fsum(v for (i, j), v in zip(EDGES, interaction) if s[i] and s[j])
        weights.append(exp(t*sum(s)-H))
    z = fsum(weights)
    return moments([w/z for w in weights])

def dual(theta, target):
    a = [dot(theta, x) for x in FEATURES]
    c = max(a)
    z = fsum(exp(x-c) for x in a)
    logz = c+log(z)
    p = [exp(x-logz) for x in a]
    return logz-dot(theta,target), p

def linear(A, b):
    rows = [list(r)+[x] for r, x in zip(A,b)]
    for j in F:
        pivot = max(range(j,len(rows)), key=lambda i:abs(rows[i][j]))
        rows[j], rows[pivot] = rows[pivot], rows[j]
        d = rows[j][j]
        assert abs(d)>1e-12
        rows[j] = [x/d for x in rows[j]]
        for i in F:
            if i==j: continue
            t = rows[i][j]
            rows[i] = [x-t*y for x,y in zip(rows[i],rows[j])]
    return [row[-1] for row in rows]

def fit(target):
    # No Hamiltonian parameter is passed to this routine.
    theta = [0.0 for j in F]
    for _ in range(80):
        val,p = dual(theta,target)
        m = moments(p)
        b = [m[j]-target[j] for j in F]
        if max(map(abs,b))<2e-15:
            return theta,val,p
        cov = [[fsum(prob*(row[i]-m[i])*(row[j]-m[j])
                     for prob,row in zip(p,FEATURES)) for j in F] for i in F]
        step = linear(cov,b)
        factor = 1.0
        while factor>=2.0**-25:
            r = [theta[j]-factor*step[j] for j in F]
            if dual(r,target)[0] <= val-.1*factor*dot(step,b)+3e-15: break
            factor /= 2
        assert factor>=2.0**-25
        theta=r
    raise ArithmeticError("Dual optimizer did not converge")

def invert(target, delta):
    # A unit mass on the two ordered orientations puts delta/2 on
    # the corresponding unordered pair moment. Baseline dual upper bound
    # and the two perturbed primal lower bounds share the same base measure.
    theta, U, baseline = fit(target)
    assert abs(U+fsum(x*log(x) for x in baseline))<8e-15
    intervals = []
    for j in range(1,len(target)):
        slopes=[]
        for sign in (1,-1):
            m = list(target)
            m[j] += sign*delta/2
            _,_,p = fit(m)
            assert max(abs(x-y) for x,y in zip(m,moments(p)))<2.1e-15
            ell = -fsum(x*log(x) for x in p)
            slopes.append(2*(ell-U)/delta)
        intervals.append((slopes[0],-slopes[1]))
    return theta[0],intervals

def test_inversion():
    field = 0.41
    hidden = (0.9,-0.55,0.25,0.7,-0.3,1.2)
    data = synthetic_data(field,hidden)
    print("Finite inversion: 16 states, one field, six unordered pairs")
    print("delta      max width     max midpoint error    recovered field")
    old=1.
    for d in (.02,.002,.0002,.00002):
        t,intervals = invert(data,d)
        assert abs(t-field)<1.e-12
        assert all(l<=v<=r for (l,r),v in zip(intervals,hidden))
        width=max(r-l for l,r in intervals)
        err=max(abs((l+r)/2-v) for (l,r),v in zip(intervals,hidden))
        print(f"{d:8.1e}   {width:9.3e}         {err:9.2e}        {t:8.6f}")
        assert width<old
        old=width
    assert err<2.e-7
    print("Midpoints:", " ".join(f"{(l+r)/2:+.6f}" for l,r in intervals))

def test_moves():
    # Distinct sites play the role of positions, keeping both orientations.
    count=0
    for n in range(2,12):
        for dist in range(1,n):
            oriented = [Q(0) for j in range(2*n-1)]
            move={}
            for i,j in product(range(n),repeat=2):
                if abs(i-j)!=dist: continue
                # Each of the two signed displacements has target mass 1/2.
                alpha=Q(1,4*(n-dist))
                for atoms,sign in (({i,j},1),({i},-1),({j},-1),(set(),1)):
                    key=tuple(sorted(atoms))
                    move[key]=move.get(key,0)+sign*alpha
            assert sum(move.values())==0
            assert all(sum(p for x,p in move.items() if i in x)==0 for i in range(n))
            for atoms,weight in move.items():
                for i,j in product(atoms,repeat=2):
                    if i!=j: oriented[j-i+n-1] += weight
            assert all(x==(Q(1,2) if abs(i-(n-1))==dist else 0)
                       for i,x in enumerate(oriented))
            count+=1
    print(f"Signed 0/1/2 updates: {count} exact rational displacement tests passed.")

def test_entropy():
    # One two-site block in each of two cells. Verify entropy signs and the cost of a separate product comparison.
    base = [Q(2,10),Q(3,10),Q(4,10),Q(1,10)]
    n = (0,1,1,2)
    signed = (1,-1,-1,1)
    count = 0
    kl = lambda u,v: fsum(float(x)*log(float(x)/float(y)) for x,y in zip(u,v))
    outer=lambda x,y: [i*j for i in x for j in y]
    q = outer(base,base)
    for h in (-.1,-.01,0,.01,.1):
        V=[h*i*j for i in n for j in n]
        raw = [float(x)*exp(-v) for x,v in zip(q,V)]
        g = [x/fsum(raw) for x in raw]
        assert abs(kl(q,g)+kl(g,q)-(dot(q,V)-dot(g,V)))<2.e-15
        for sign in (-1,1):
            for power in range(5,11):
                alpha = Q(sign,2**power)
                r=[x+alpha*y for x,y in zip(base,signed)]
                p=outer(r,r)
                assert abs(dot(q,V)-dot(p,V))<1.e-15
                u=kl(p,g)
                assert abs(u-kl(q,g)-2*kl(r,base))<3.e-15
                assert u<=2*kl(r,base)+dot(p,V)-dot(g,V)+1.e-14
                assert kl(r,base)<=20*float(alpha**2)
                count+=1
    print(f"Sparse entropy and cross-energy identities: {count} tests passed.")

if __name__=="__main__":
    test_inversion()
    test_moves()
    test_entropy()
