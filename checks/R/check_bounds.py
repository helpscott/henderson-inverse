"""Exact finite checks for (69)-(70), (74), (76)-(80).

Standard library only. This checks discrete identities and the scalar
inequalities in the proof, not the limiting arguments in the paper.
For (76)-(78) the calculation bounds the score gap without enumerating
an exponentially large grid, conditional on the inequalities in the text.
"""
from fractions import Fraction as Q
from itertools import product

def pd():
    # Periodic real vector with rational coordinates. Aperiodic shifts of
    # a process on this finite orbit have PSD correlation. D is its square.
    n=0
    for p in (7,13,23,31):
        z=[((i*i+3*i)%11)-5 for i in range(p)]
        R=[sum(z[i]*z[(i+h)%p] for i in range(p)) for h in range(p)]
        D=[x*x for x in R]
        l=2
        while l<=32:
            tent=lambda y:sum((l-abs(h))*D[(y+h)%p] for h in range(-l,l+1))
            tensor={(i,j):sum(z[(i+h)%p]*z[(j+h)%p] for h in range(l))
                    for i,j in product(range(p),repeat=2)}
            assert tent(0)==sum(v*v for v in tensor.values())
            for y in range(p):
                translated=sum(tensor[i,j]*tensor[(i+y)%p,(j+y)%p] for i,j in tensor)
                assert translated==tent(y)<=tent(0)
                n+=1
            for ratio in [1,2,4,8]:
                avg=lambda h:Q(sum(D[i%p] for i in range(-h,h)),2*h)
                assert avg(l*ratio)<=4*avg(l)
            l*=2
    print(f"Translated tent integrals: {n} exact Gram comparisons and 80 scale comparisons passed.")

def tile():
    # Three tiles of two binary sites. The signed move on one tile preserves
    # both site occupations, while the rest has an arbitrary environment.
    # Cross-tile pair terms must not enter the score increment.
    n=0
    for l in range(3):
        moves={}
        for cfg in product((0,1),repeat=6):
            ext=cfg[:2*l]+cfg[2*l+2:]
            mass=1+sum((k+3)*x for k,x in enumerate(ext))
            moves[cfg]=mass*(-1)**sum(cfg[2*l:2*l+2])
        def mv(fn):
            return sum(m*fn(cfg) for cfg,m in moves.items())
        dx=mv(lambda x:x[2*l]*x[2*l+1])
        assert dx>0 and sum(moves.values())==0
        for y,q,r in product(range(-2,3),repeat=3):
            def score(x):
                return y*sum(x)-sum(x[i]*x[j]*(q if i//2==j//2 else r)
                      for i in range(6) for j in range(i+1,6))
            assert mv(score)==-q*dx
            n+=1
    print(f"Repeated tiles: {n} signed, untruncated score identities passed.")

def rods():
    # Discrete sliding count variance vs. triangular pair sum; stationarity
    # here means averaging a finite configuration over a cyclic group.
    n=0
    for p in (8,11,15):
        for x in product((0,1),repeat=p):
            if any(v*x[(i+1)%p] for i,v in enumerate(x)):continue
            rho=Q(sum(x),p)
            pairs=[sum(v*x[(i+h)%p] for i,v in enumerate(x)) for h in range(p)]
            for L in range(1,p//2):
                counts=[sum(x[(i+h)%p] for h in range(L)) for i in range(p)]
                lhs=Q(sum(i*i for i in counts),p*L*L)-rho*rho
                rhs=rho/L+Q(sum(2*(L-h)*pairs[h] for h in range(1,L)),p*L*L)-rho*rho
                assert lhs==rhs>=0
                n+=1
    print(f"Sliding variance identity: {n} rational comparisons on cyclic hard rods passed.")

def bound():
    # Score gaps multiplied by m. Use B<4 and the conservative a=1/128,
    # lambda<=1/m. This bound is valid in the proof for m>=32.
    a=Q(1,128)
    def majorant(m):
        common=Q((m+1)*(m+2),4*m*m)+Q(1,m*m)+18*a+(m**4+m*m)*Q(1,2**m)
        # m/(4*floor(m/2)) <= m/(2*(m-1)) for both parities.
        return common + a/(8*m) + 5*a*m/(2*(m-1))
    def lbound(m):
        return a*(Q(2,3)-Q(2,m-1))-Q(4*m,2**m)
    assert majorant(32)<Q(1,2) and lbound(32)>Q(1,256)
    assert Q(33,32)**4<2   # m^4/2^m decreases for m>=32.
    assert Q(33,32)<2      # m/2^m too. Other terms are monotone rational.
    for m in range(32,513):
        V=m**3
        s=m//2
        # Lower bound on the table minimum, common upper errors and rounding.
        cost=Q(m+1,2*V)+Q(m*(m+1),4*V)+Q(1,V)+Q(18,m)*a+Q(V+m,2**m)
        u=cost+a*m/(8*V)+5*a/(2*m)
        v=cost+5*a/(4*s)
        assert max(u,v)*m<=majorant(m)<=majorant(32)
        g=a*(1-Q(1,m))**2
        f=a*(Q(2,3)-Q(1,s)+Q(3,4*s*s))
        assert min(f,g)-Q(4*m,2**m)>=lbound(m)>=lbound(32)
    print("Grid tolerance: scalar bounds verified for m=32..512 including both parities.")
    print("At m=32 the monotone majorants give:")
    print(f"  m*gap <= {majorant(32)} < 1/2, L1 error >= {lbound(32)} > 1/256.")

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Assertions disabled")
    pd()
    tile()
    rods()
    bound()
