"""Independent finite-site checks for [G]. Python 3.11+. No simulation libraries."""
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from decimal import Decimal as D, getcontext
from functools import lru_cache

def subsets(xs):
    xs=list(xs)
    for r in range(len(xs)+1):
        yield from combinations(xs,r)

def cycle(n, phi, z):
    dist=lambda i,j:min((i-j)%n,(j-i)%n)
    cells=tuple(range(n))
    edges=tuple(range(1,n//2+1))
    def val(i,j): return phi[dist(i,j)]
    def w(X):return z**len(X)*prod(val(i,j) for i,j in combinations(X,2))
    rows=[(set(X),w(X)) for X in subsets(cells)]
    Z=sum(y for X,y in rows)
    @lru_cache(None)
    def inc(X):
        return sum((y for S,y in rows if S>=set(X)), F(0))/Z
    rho=inc((0,))
    @lru_cache(None)
    def H(X):
        return inc(tuple(sorted(X)))/rho**len(X) if len(X)==len(set(X)) else F(0)
    # H is normalized. Evaluate KS by summing subsets of inserted integrated positions.
    ntest=nkill=nrat=0
    for root in (0,1):
        f=[val(root,i)-1 for i in cells]
        direc=[F((dist(root,i)*5+3)%9-4,3) for i in cells]
        def calc(X):
            value=total=rem=F(0)
            for Y in subsets(cells):
                if set(X).intersection(Y):continue
                k=prod((f[i] for i in Y),start=F(1))*rho**len(Y)
                h=H(tuple(sorted(X+Y)))
                value+=k*h
                # differentiate by inserting one labeled position y, including collisions
                c=F(0)
                for i in cells:
                    a=H(tuple(sorted(X+Y+(i,))))
                    c+=direc[i]*a
                total+=k*rho*c
                rem+=k*rho*(c-sum(direc)*h)
            assert total==rho*sum(direc)*value+rem
            return value,total,rem
        den,dder,drem=calc(())
        assert den==rho/z
        for X in subsets([i for i in cells if i!=root]):
            val0,der,rm=calc(X)
            assert H(tuple(sorted((root,)+X)))==prod(val(root,i) for i in X)*val0/den
            assert der*den-val0*dder==rm*den-val0*drem
            ntest+=1
            if any(not val(root,i) for i in X):
                nkill+=1
            if len(X)==1:
                y=X[0]
                # Cavities use no direct edge. Give each unmarked site both factors.
                cav=sum(p*prod(val(root,i)*val(y,i) for i in S) for S,p in rows)/Z/den**2
                assert val0/den==cav
                nrat+=1
    return ntest,nkill,nrat

def responses(n):
    pairs=tuple(range(1,n//2+1))
    def counts(X):
        d=[min(j-i,n-j+i) for i,j in combinations(X,2)]
        return (len(X),)+tuple(d.count(r) for r in pairs)
    phi=[F(0)]+[F(n+r,2*n) for r in pairs]
    rows=[(t,F(1,13)**t[0]*prod(phi[i]**t[i] for i in pairs))
          for X in subsets(range(n)) for t in [counts(X)]]
    p=sum(w for x,w in rows)
    E=lambda f:sum((w*f(x) for x,w in rows),F(0))/p
    mu=[E(lambda x:x[i]) for i in range(len(phi))]
    cov=lambda i,j:E(lambda x:x[i]*x[j])-mu[i]*mu[j]
    vol={i:1 if 2*i==n else 2 for i in pairs}
    a=0
    for i,j in product(pairs,repeat=2):
        # A change of edge Boltzmann factor with simultaneous density correction.
        def J(i,j):
            dt=-cov(0,j)/phi[j]/cov(0,0)
            dmi=E(lambda x:(x[i]-mu[i])*(x[j]/phi[j]+dt*x[0]))
            return 2*(dmi-(i==j)*mu[i]/phi[i])/n/vol[i]/(mu[0]/n)**2/phi[i]
        assert vol[i]*J(i,j)==vol[j]*J(j,i)
        a+=1
    return a

def iterate(n):
    getcontext().prec=50
    m=n//2
    def counts(X):
        d=[min(j-i,n-j+i) for i,j in combinations(X,2)]
        return (len(X),)+tuple(d.count(r) for r in range(1,m+1))
    a=[counts(x) for x in subsets(range(n))]
    vols=[1 if 2*i==n else 2 for i in range(1,m+1)]
    def curves(phi,density=None):
        data=[[D(0)]*(m+1) for i in range(n+1)]
        for x in a:
            v=prod((u**k for k,u in zip(x[1:],phi) if k),start=D(1))
            for i,k in enumerate([1]+list(x[1:])):data[x[0]][i]+=v*k
        def d(z):
            w=[z**k*t[0] for k,t in enumerate(data)]
            return sum(k*u for k,u in enumerate(w))/n/sum(w)
        z=D(1)/100
        if density is not None:
            l=D('0.0001');r=D('0.1')
            for j in range(125):
                z=(l+r)/2
                if d(z)<density:l=z
                else:r=z
            assert abs(d(z)-density)<D('1e-35')
        rho=d(z)
        v=[sum(z**k*t[i] for k,t in enumerate(data)) for i in range(m+1)]
        return rho,[2*s/(n*w*v[0]*rho**2) for s,w in zip(v[1:],vols)]
    target=[D('0') if i==1 else D(7+i)/10 for i in range(1,m+1)]
    rho,g=curves(target)
    cur=list(g)
    for j in range(12):
        _,a1=curves(cur,rho)
        nxt=[a*b/c if b else D(0) for a,b,c in zip(cur,g,a1)]
        for norm in [sum,max]:
            er=lambda x:norm(abs(u-v) for u,v in zip(x,target))
            assert er(nxt)<er(cur)/5
        cur=nxt
    assert max(abs(u-v) for u,v in zip(cur,target))<D('1e-17')
    return 12

if __name__=='__main__':
    stats=[cycle(n,[F(0)]+[F(0) if j==1 and k==1 else F((n+3*j+k),n+6)
                 for j in range(1,n//2+1)],F(1,17)) for n in range(4,9) for k in range(3)]
    print('G25,G41,G51,G53 exact cycles, zero layers, direct cavities:',*map(sum,zip(*stats)))
    print('G39 fixed-density weighted Hessian entries:',sum(responses(n) for n in range(4,10)))
    print('G69,G70 illustrative IBI steps with extra forbidden pairs:',sum(iterate(n) for n in (7,8,9)))
    print('finite checks only; no continuum or asymptotic claims')
