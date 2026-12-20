"""Exact insertion identities on finite point spaces, and an entropy chain check.
No randomness. Fractions are exact. Only the log in the block check needs Arb.
Run with assertions enabled. This is a test of factors and signs, not of limits.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from flint import arb, ctx

ctx.prec = 196


def insertion(n, seed):
    points = range(n)
    pairs = list(product(points, repeat=2))
    edges = list(combinations(points, 2))
    rate = [F(1+(seed+3*i) % 7, 5) for i in points]
    R = {(i,j): F(0) if i == j else
         F((seed + (i-j)**2 + 2*i*j) % 9, 4) for i,j in pairs}
    B = {x: y-1 for x,y in R.items()}
    f = {(x,y): F((3*(x+y)+x*y+seed) % 11-4, 7) for x,y in pairs}
    ell = [F(4*x-seed, 13) for x in points]
    conf = [frozenset(i for i in points if (m >> i) & 1) for m in range(1 << n)]
    mass = {X: prod((rate[i] for i in X), start=F(1)) *
            prod(R[i,j] for i,j in combinations(X, 2)) for X in conf}
    norm = sum(mass.values())
    prob = {X:w/norm for X,w in mass.items() if w}
    pap, z, H, Y, S, tilde, tests = {}, {}, {}, {}, {}, {}, {}
    for X in conf:
        pap[X] = a = [rate[i]*prod(R[i,j] for j in X) for i in points]
        H[X] = sum((f[i,j] for i,j in combinations(X,2)), F(0))
        z[X] = (H[X] - sum(f[i,j]*a[j] for i in X for j in points)
                + sum(f[i,j]*R[i,j]*a[i]*a[j] for i,j in edges))
        Y[X] = len(X)-sum(a)
        S[X] = F(4,9)*len(X)-H[X]
        tilde[X] = H[X]-sum(ell[i] for i in X)
        tests[X] = F((sum((i+3)**2 for i in X)+2)**3, 17)
    def expect(g):
        return sum((p*g(X) for X,p in prob.items()), F(0))
    def P(*args):
        return expect(lambda X:prod(pap[X][x] for x in args))
    assert expect(lambda X:z[X]) == expect(lambda X:Y[X]) == 0
    for U in [tests,H,z,S,tilde]:
        rhs = F(0)
        for X,p in prob.items():
            a=pap[X]
            for i,j in edges:
                dd = U[X|{i,j}]-U[X|{i}]-U[X|{j}]+U[X]
                rhs += p*f[i,j]*R[i,j]*a[i]*a[j]*dd
        assert rhs == expect(lambda X:z[X]*U[X])
    q2 = sum(f[i,j]**2*R[i,j]*P(i,j) for i,j in edges)
    assert q2 == expect(lambda X:z[X]*tilde[X])
    # The last two integrals include coincidences between distinct inserted pairs.
    q3 = -sum(f[i,j]*f[i,k]*R[i,j]*R[i,k]*B[j,k]*P(i,j,k)
              for i,j,k in product(points,repeat=3))
    q4 = q4_wrong = F(0)
    for (i,j),(k,l) in product(edges, repeat=2):
        coeff = f[i,j]*f[k,l]*R[i,j]*R[k,l]*P(i,j,k,l)
        a,b,c,d = B[i,k], B[i,l], B[j,k], B[j,l]
        q4 += coeff*(a*d+b*c-a*b*c*d)
        q4_wrong += coeff*(a*d+b*c)
    assert q2+q3+q4 == expect(lambda X:z[X]**2)
    ordered = sum(f[i,j]*R[i,j]*P(i,j) for i,j in pairs)
    assert ordered == 2*expect(lambda X:H[X])
    assert expect(lambda X:Y[X]*S[X]) == F(4,9)*expect(len)-ordered
    return q4 != q4_wrong, ordered != 0, len(prob)


def as_arb(x):
    x=F(x)
    return arb(x.numerator)/x.denominator


def kl(a,b):
    return sum(as_arb(x)*as_arb(x/y).log() for x,y in zip(a,b) if x)


def unit(a):
    s=sum(a)
    return [x/s for x in a]


def blocks(seed):
    n = 4
    configs = list(product((0,1), repeat=n))
    col = [F((i+seed)%4+1,6) for i in range(n)]
    K = [prod(r if j else 1-r for r,j in zip(col,x)) for x in configs]
    d = [sum((i-j+seed)%5-2 for i,j in combinations(range(n),2)
             if x[i] and x[j]) for x in configs]
    w = [k*F(2)**(-u) for k,u in zip(K,d)]
    G = unit(w)
    # Arbitrary correlated law P, including zeros.
    P = unit([F((seed*i*i+2*i+3) % 31) for i in range(2**n)])
    pd = sum(p*u for p,u in zip(P,d))
    kd = sum(k*u for k,u in zip(K,d))
    margins=arb(0)
    for i,r in enumerate(col):
        y=sum(p*x[i] for p,x in zip(P,configs))
        margins+=kl([1-y,y],[1-r,r])
    ent=kl(P,G)
    assert (ent-kl(P,K)-as_arb(pd)*arb(2).log()-as_arb(sum(w)).log()).contains(0)
    assert kl(P,K) > margins
    assert ent > margins+as_arb(pd-kd)*arb(2).log()
    assert ent > margins-as_arb(sum((p+k)*abs(u) for p,k,u in zip(P,K,d)))*arb(2).log()
    return len(configs)


def local_direction(n):
    # Discrete II.5. Signed masses on two-point, singleton and empty layers.
    ans = {}
    for i,j in combinations(range(n),2):
        h=j-i
        f=F(2*h-5, n+h)
        for cfg,sg in [((i,j),1),((i,),-1),((j,),-1),((),1)]:
            ans[cfg]=ans.get(cfg,F(0))+sg*f/(n-h)
    assert sum(ans.values())==0
    assert all(sum(z for cfg,z in ans.items() if i in cfg)==0 for i in range(n))
    for h in range(1,n):
        assert sum(z for cfg,z in ans.items() if len(cfg)==2 and cfg[1]-cfg[0]==h)==F(2*h-5,n+h)
    return n-1


if __name__ == "__main__":
    assert __debug__
    cases = [insertion(n,k) for n in range(3,7) for k in range(1,10)]
    m=len(cases)
    mutant=sum(a for a,_,_ in cases)
    double=sum(b for _,b,_ in cases)
    assert mutant >= m-2 and double >= m-2
    print("PC3-5 exact, Gibbs arrays", m, "supported configurations",sum(c for _,_,c in cases))
    print("Detected quartic-term deletion", mutant, "and spurious one-half (V.5)",double)
    print("VB6 joint/marginal and Jensen checks, configurations", sum(blocks(k) for k in range(1,57)))
    print("II.5 zero mass, zero one-body and signed displacement tests", sum(local_direction(n) for n in range(2,42)))
    print("PASS  Exact rational insertion tests, 196-bit interval checks for logarithms.")

