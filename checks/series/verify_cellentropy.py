"""Finite arithmetic checks for note J. Python 3.11+, standard library."""
from decimal import Decimal, getcontext
from fractions import Fraction as F
from itertools import product, combinations
from math import comb
getcontext().prec = 60
D = Decimal
TOL = D('1e-48')

def dec(x):
    return D(x.numerator)/D(x.denominator) if isinstance(x,F) else D(x)

def H(p):
    return -sum(dec(x)*dec(x).ln() for x in p if x)

def kl(p,q):
    return sum(dec(x)*(dec(x)/dec(y)).ln() for x,y in zip(p,q) if x)

def subsets(n):
    return list(range(1 << n))

# J10-J11. Average over all cyclic translates of a nonnegative field.
def shift_bound(n):
    done=0
    for bits in product(range(3),repeat=n):
        g=[sum(a*bits[(i+h)%n] for i,a in enumerate(bits)) for h in range(n)]
        for u in range(1,1+n//2):
            z=[bits[(i+u)%n]-a for i,a in enumerate(bits)]
            R=[sum(a*z[(i+h)%n] for i,a in enumerate(z)) for h in range(n)]
            assert R==[2*g[h]-g[h-u]-g[(h+u)%n] for h in range(n)]
            for side in range(1,1+n//2):
                rhs=g[0]*sum(abs(R[(j-i)%n]) for i in range(side) for j in range(side))
                for a in range(n):
                    lhs=sum(abs(g[(i+u)%n]-g[i%n]) for i in range(a,a+side))**2
                    assert lhs<=rhs
                    done+=1
    return done
print("J10-J11 cyclic fields, shifts and translated boxes:",sum(shift_bound(n) for n in (4,5,6)))

# J13-J14. Independent reallocation in the same cell is distinct from
# translating both points by one common offset. Use integer grid phases.
def cell_kernel(q):
    # coordinates are in units of 1/q cell, common phase is uniform.
    C=range(q)
    def tent(x):
        return max(0,q-abs(x))
    cases=0
    for y in range(-3*q,3*q+1):
        T={}
        for t,i,j in product(C,C,C):
            x=q*((y+t)//q)+j-i
            T[x]=T.get(x,0)+1
        assert sum(T.values())==q**3
        for x in range(-6*q,6*q+1):
            n=sum(tent(x-q*l)*tent(y-q*l) for l in range(-6,7))
            assert T.get(x,0)==n
            assert 0<=n<=q*q and (not n or abs(x-y)<2*q)
            cases+=1
    return cases
print("J13-J14 direct phase and reallocation kernel entries:",sum(cell_kernel(q) for q in range(1,11)))

# J15, J18. Count the all-zero state and every occupancy bit pattern.
def binary_reference(n,c):
    E=subsets(n)
    weights=[(3+s.bit_count()**2+7*s%11) for s in E]
    p=[F(x,sum(weights)) for x in weights]
    o=(-c).exp()
    q=[o**(n-s.bit_count())*(1-o)**s.bit_count() for s in E]
    q1=[o**n*c**s.bit_count() for s in E]
    nu=sum(dec(p[s])*s.bit_count() for s in E)
    V=c*n
    j=-kl(p,q)/V
    assert abs(sum(q)-1)<TOL
    assert abs(j-(-1+(H(p)+nu*(c.exp()-1).ln())/V))<TOL
    assert abs(kl(p,q1)-kl(p,q)-nu*((c.exp()-1)/c).ln())<TOL
    assert kl(p,q1)-kl(p,q)<=nu*c+TOL
    return len(E)
print("J15,J18 occupied-pattern reference terms (60 digits):",
      sum(binary_reference(n,D(2)**(-m)) for n in range(1,8) for m in range(1,8)))

# J20, J23, J24. Point labels in distinct cells. Keep one or delete
# both endpoints of any edge of a prescribed set of separations.
# Atomic model here is only a count-layer calculation.
def del_check(n,edge):
    E=subsets(n)
    weights=[(2+s.bit_count())**2+5*s%13 for s in E]
    total=sum(weights)
    p=[F(x,total) for x in weights]
    pp=[F(0)]*len(E)
    lost=F(0)
    energy=F(0)
    cost=F(0)
    removal=F(0)
    pairs=list(combinations(range(n),2))
    def occ(s,i):return (s>>i)&1
    def value(s):
        return sum(F(((-1)**(i+j))*(j-i),n)*occ(s,i)*occ(s,j) for i,j in pairs)
    for s in E:
        d=0
        for i,j in pairs:
            if j-i in edge and occ(s,i)*occ(s,j):
                d|=(1<<i)|(1<<j)
                removal+=2*p[s]
        t=s & ~d
        pp[t]+=p[s]
        lost+=p[s]*d.bit_count()
        energy+=p[s]*(value(s)-value(t))
        cost+=p[s]*sum(F(j-i,n)*occ(s,i)*occ(s,j)*(occ(d,i)+occ(d,j))
                       for i,j in pairs)
        assert not any(j-i in edge and occ(t,i)*occ(t,j) for i,j in pairs)
    assert sum(pp)==1 and abs(energy)<=cost and lost<=removal
    for eta in [D(1)/2,D(1)/9,D(1)/124]:
        # Each original occupied-cell configuration has unit relative
        # Poisson count weight exp(-n) at c=1.
        assert H(pp)>=H(p)-n*eta+dec(lost)*eta.ln()-TOL
    return len(E)
print("J19-J24 deletion patterns with entropy and energy checks:",
      sum(del_check(n,set(e)) for n in range(3,9) for e in ((1,),(2,),(1,3),(1,2,4))))

# J32. Independent retention, including sites retained with certainty.
def thinning(n):
    ps=[F(1,2**(i%3)) for i in range(n)]
    w=[F((-1)**i,i+2) for i in range(n)]
    v=sum(a*a*(1-p)/p for a,p in zip(w,ps))
    mean=F(0); var=F(0)
    for b in product((0,1),repeat=n):
        prob=F(1)
        for bit,p in zip(b,ps):
            prob*=p if bit else 1-p
        t=sum(i*a/p for i,p,a in zip(b,ps,w))-sum(w)
        mean+=prob*t
        var+=prob*t*t
    assert not mean and var==v
    return 2**n
print("J32 thinning patterns:",sum(thinning(n) for n in range(1,10)))

# J35-J37. Include the empty and the full sets. Stress signed inversion
# with alternating errors, then test clipping and normalization.
def invert(n):
    E=subsets(n)
    wt=[int((s.bit_count()+n)%4!=0)*(2+(s*5+2)%11) for s in E]
    p=[F(x,sum(wt)) for x in wt]
    def zeta(p):
        return [sum(p[t] for t in E if t&s==t) for s in E]
    def mob(y):
        return [sum((-1)**(t.bit_count()-s.bit_count())*y[s] for s in E if t&s==s) for t in E]
    y=zeta(p)
    assert mob(y)==p
    delta=F(1,4*3**n)
    for pattern in range(3):
        signs=[(-1)**(s.bit_count() if not pattern else (s//pattern)) for s in E]
        z=[x+delta*e for x,e in zip(y,signs)]
        pp=mob(z)
        diff=sum(abs(x-a) for x,a in zip(pp,p))
        assert diff<=3**n*delta
        if not pattern:assert diff==3**n*delta
        pp=[max(F(0),x) for x in pp]
        pp=[x/sum(pp) for x in pp]
        eps=sum(abs(x-a) for x,a in zip(pp,p))
        assert eps<=2*3**n*delta
        assert abs(H(pp)-H(p))<=3*(dec(eps)*2**n).sqrt()+TOL
    return 3*len(E)
parity=[[F(1,8)*(1+theta*(-1)**s.bit_count()) for s in subsets(3)]
        for theta in (F(0),F(1,2))]
for p in parity:
    assert sum(p)==1
    for pattern in range(7):
        assert sum(x for i,x in enumerate(p) if i&pattern==pattern)==F(1,2**pattern.bit_count())
assert (parity[0][0],parity[1][0])==(F(1,8),F(3,16))
assert H(parity[0])>H(parity[1])
print("J35 parity distributions: single/pair marginals agree; void and entropy differ")
print("J35-J37 signed perturbations and normalization entries:",sum(invert(n) for n in range(1,9)))

# J49-J52. Integrate all dyadic masks with a volume limit. The absolute
# bias is at most the sum of the heavy-mask and collision probabilities.
def mask(n,p):
    E=subsets(n)
    cap=n//2
    prob=[p**s.bit_count()*(1-p)**(n-s.bit_count()) for s in E]
    assert sum(prob)==1
    heavy=sum(prob[s] for s in E if s.bit_count()>cap)
    assert cap>n*p and heavy<=n*p*(1-p)/(cap-n*p)**2
    a=0
    for t in E:
        un=sum(prob[s] for s in E if not (s&t))
        limited=sum(prob[s] for s in E if s.bit_count()>cap or not(s&t))
        assert un==(1-p)**t.bit_count()
        assert abs(limited-un)<=heavy
        a+=len(E)
    return a
print("J49-J52 mask/subset comparisons:",sum(mask(n,p) for n in range(2,8) for p in (F(1,8),F(1,10),F(1,16))))

# J53. Independent check from deterministic configurations with 0,1,2
# particles on two small intervals. Reconstruct their laws from moments.
def two(n):
    legal=[s for s in subsets(2*n) if (s & ((1<<n)-1)).bit_count()<=1 and (s>>n).bit_count()<=1]
    w=[(s*7+2)%19+1 for s in legal]
    p={s:F(x,sum(w)) for s,x in zip(legal,w)}
    m=[sum(x for s,x in p.items() if s>>i&1) for i in range(2*n)]
    m2=[[sum(x for s,x in p.items() if s>>i&1 and s>>j&1 and i!=j)
         for j in range(2*n)] for i in range(2*n)]
    assert p[0]==1-sum(m)+sum(map(sum,m2))/2
    for i,v in enumerate(m):
        assert p[1<<i]==v-sum(m2[i])
        for j in range(i+1,2*n):
            assert p.get((1<<i)|(1<<j),0)==m2[i][j]
    return len(legal)
print("J53 patterns with at most two points:",sum(two(n) for n in range(1,9)))
print("Finite checks only. No infinite-volume result is certified by this output.")
