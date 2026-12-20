#!/usr/bin/env python3
"""Independent finite arithmetic checks for [M]. Standard library, Python 3.11+.
No floating-point tolerances. These finite tests do not certify Gibbs limits.
"""
from itertools import product, combinations
from fractions import Fraction as F
from math import comb, prod
from random import Random
if not __debug__: raise SystemExit("run without -O")
rng=Random(291216)
def pick(n): return rng.randrange(n)
def weights(n):
    v=[pick(7)+1 for _ in range(n)]
    return tuple(F(x,sum(v)) for x in v)
def average(xs,ws): return sum(x*w for x,w in zip(xs,ws,strict=True))
def quantile_cost(x,px,y,py,r=2):
    # x,y sorted. Integrate the two quantile functions on [0,1].
    k=l=F(0)
    i=j=0
    a,b=px[0],py[0]
    while i<len(px) and j<len(py):
        u=min(a,b)
        k+=u*abs(x[i]-y[j])**r
        l+=u
        a-=u; b-=u
        if not a:
            i+=1
            if i<len(px): a=px[i]
        if not b:
            j+=1
            if j<len(py): b=py[j]
    assert l==1
    return k

def block_law():
    # Independent conditioned draws on each block; labels are correlated.
    # Compare full path enumeration with a formula retaining only a
    # same-block remainder. Blocks on a finite cycle. Do not wrap h within
    # a block in the formula for the remainder.
    s=4
    patterns=[(0,0,0,0),(1,0,1,0),(0,1,0,0),(1,1,0,0)]
    raw=[[2,1,5,2],[1,6,1,2],[3,4,1,2]]
    means=[[sum(raw[u][i]*patterns[i][x] for i in range(4))
            for x in range(s)] for u in range(3)]
    cov=[[[10*sum(raw[u][i]*patterns[i][x]*patterns[i][y] for i in range(4))
           -means[u][x]*means[u][y] for y in range(s)] for x in range(s)] for u in range(3)]
    labels=(0,1,1,2)
    V=len(labels)*s
    direct=[0]*V
    for ids in product(range(4),repeat=len(labels)):
        p=prod(raw[u][i] for u,i in zip(labels,ids))
        N=sum((patterns[i] for i in ids),())
        for i,a in enumerate(N):
            if not a: continue
            for j,b in enumerate(N):
                if i!=j: direct[(j-i)%V]+=b*p
    test=0
    for h in range(1,V):
        base=extra=0
        for i in range(V):
            b,x=divmod(i,s)
            c,y=divmod((i+h)%V,s)
            base+=means[labels[b]][x]*means[labels[c]][y]
            if b==c: extra+=cov[labels[b]][x][y]
        assert (base+extra)*10**(len(labels)-2)==direct[h]
        test+=1
    assert any(cov[u][0][2] for u in range(3))
    print(f"M34: {4**len(labels)} block paths, {test} nonzero cyclic displacements")
def moments():
    x=[F(3,10),F(7,10)]
    px=[F(1,2)]*2
    y=[F(i,10) for i in (1,5,9)]
    py=[F(i,8) for i in (1,6,1)]
    def mom(t,p,j):return average([e**j for e in t],p)
    assert all(mom(x,px,j)==mom(y,py,j) for j in range(4))
    assert mom(y,py,4)-mom(x,px,4)==F(3,625)
    assert quantile_cost(x,px,y,py)==F(1,25)
    # Only the scalar first three raw moments. Enumerate all moment-matched
    # distributions on a five-site grid with denominator 16.
    grid=sorted(x+y)
    target=[mom(x,px,j) for j in range(5)]
    k=l=0
    for a,b,c,d in combinations(range(20),4):
        p=[F(t,16) for t in (a,b-a-1,c-b-1,d-c-1,19-d)]
        if any(mom(grid,p,j)!=target[j] for j in range(4)):continue
        k+=1
        extra=mom(grid,p,4)-target[4]
        assert extra==average([prod((z-e)**2 for e in x) for z in grid],p)
        if extra<=0:
            l+=1
            assert quantile_cost(x,px,grid,p)==0
    assert k>1 and l==1
    print(f"M51, M95: {k} laws matching the first three moments, {l} surviving the fourth-moment bound")
    for _ in range(1250):
        n=pick(6)+1
        xs=sorted(F(pick(16),5) for _ in range(n))
        w=weights(n)
        a=F(pick(10),5); b=a+F(1+pick(10),6)
        r=average(xs,w); t=(a+b)/2
        R=average([min((v-a)**2,(v-b)**2) for v in xs],w)
        assert R==mom(xs,w,2)-(a+b)*r+(a*a+b*b)/2-(b-a)*average([abs(v-t) for v in xs],w)
        assert R*(b-a)**2<=4*average([((v-a)*(v-b))**2 for v in xs],w)
        p=weights(2)
        pr=sum(q for v,q in zip(xs,w) if v>=t)
        # Cost of the explicit coupling from the rounded law to the target
        c=(b-a)**2*abs(pr-p[1])
        assert max(F(0),c/(b-a)-abs(r-a-(b-a)*p[1]))**2<=R
        cstar=quantile_cost(xs,w,[a,b],p)
        assert max(F(0),cstar-c-R)**2<=4*R*c
    print("M54-M56: 1250 rational nearest-point and transport tests")
def bit():
    # Input exp(-h*x_i) values are rational. Enumerate the categorical draw,
    # then the two binary outcomes. Check a signed estimate for every index.
    total=0
    for n,D in ((1,6),(2,5),(3,4),(4,3)):
        indices=[a for a in product(range(D+1),repeat=n) if sum(a)<=D]
        L=2**(len(indices)-1).bit_length()
        for _ in range(20):
            h=F(1,1+pick(19))
            exps=[F(pick(10)+1,10) for i in range(n)]
            pp=[1-prod(r**j for r,j in zip(exps,a)) for a in indices]
            for beta in indices[1:]:
                sig=[]
                for a in indices:
                    binom=prod(comb(i,j) for i,j in zip(beta,a))
                    sig.append(-L*(-1)**sum(a)*binom/h**sum(beta))
                mean=sum(x*p/L for x,p in zip(sig,pp))
                assert mean==prod(((1-r)/h)**b for r,b in zip(exps,beta))
                second=sum(x*x*p/L for x,p in zip(sig,pp))
                assert mean**2<=second<=L**2*4**D*max(pp)/h**(2*D)
                total+=1
    print(f"M68-M71: {total} signed pointwise estimates up to degree 6 checked exactly")

def masks():
    # Eight fine cells in two macroblocks. The target law chooses a point
    # independently; the mask law instead selects at most one whole cell
    # per block, with a slightly different probability.
    total=0
    cases=[(F(1,32),F(1,30)), (F(1,32),F(1,32))]
    for pp,qq in cases:
        for x in product(range(3),repeat=8):
            n=sum(x)
            thinned=1-(1-pp)**n
            empty=F(1)
            correction=F(0)
            for j in (0,4):
                z=x[j:j+4]
                empty*=1-qq*sum(y!=0 for y in z)
                correction+=qq*sum(comb(y,2) for y in z)+qq**2*comb(sum(z),2)
            masked=1-empty
            assert abs(thinned-masked)<=n*abs(pp-qq)+correction
            total+=1
    print(f"M76: {total} two-block configurations with shared and repeated cells")
def likelihood():
    # Conditional probabilities depend on history through a reordering of
    # distinct volumes. The reference model retains the Bonferroni order 2.
    rates=[F(1,j) for j in range(4,13)]
    def branch(active,path):
        if not active: return F(1),F(1),F(bool(path%3))
        idx=path%len(active)
        v=active[idx]
        rest=active[:idx]+active[idx+1:]
        p=1-(1-v/2)**3
        q=3*v/2-3*(v/2)**2
        K=1+(p-q)**2/(p*(1-p))
        assert p>q and K<=1+v**5
        left=branch(rest,path*2)
        right=branch(rest,path*2+1)
        return ((1-q)**2/(1-p)*left[0]+q**2/p*right[0],
                (1-p)*left[1]+p*right[1],
                (1-q)*left[2]+q*right[2])
    # Re-evaluate an event probability independently under both laws.
    def event(active,path,actual):
        if not active:return F(bool(path%3))
        i=path%len(active)
        v=active[i]; rest=active[:i]+active[i+1:]
        p=1-(1-v/2)**3 if actual else 3*v/2-3*(v/2)**2
        return p*event(rest,path*2+1,actual)+(1-p)*event(rest,path*2,actual)
    moment,unit,Psim=branch(rates,1)
    assert unit==1 and moment<=prod(1+v**5 for v in rates)
    assert Psim==event(rates,1,False) and Psim**2<=moment*event(rates,1,True)
    print(f"M84-M87: {2**len(rates)} adaptive paths with nonidentical volumes")
def threshold():
    for _ in range(480):
        J=pick(7)+2; H=pick(4)+1; step=F(H,J)
        y=sorted(F(pick(30),5) for i in range(6)); w=weights(6)
        delta=F(1+pick(3),6)
        q=[]; p=[]
        err=F(0)
        for i in range(J):
            th=(F(i)+F(1,2))*step
            dev=[max(0,x+F(pick(5)-2,8)) for x in y]
            q.append(average([int(x>=th) for x in y],w))
            p.append(average([int(x>=th) for x in dev],w))
            err+=average([(a-b)**2 for a,b in zip(y,dev)],w)/J
        p0=sorted(p,reverse=True)
        assert sum(abs(a-b) for a,b in zip(q,p0))<=sum(abs(a-b) for a,b in zip(q,p))
        B=H*err/delta**2+2*delta+3*step
        assert step*sum(abs(a-b) for a,b in zip(q,p0))<=B-step
        grid=[i*step for i in range(J+1)]
        pg=[a-b for a,b in zip([F(1)]+p0,p0+[F(0)])]
        yh=[min(x,H) for x in y]
        assert quantile_cost(yh,w,grid,pg,1)<=B
        loss=average([x*x for x in y],w)-average([x*x for x in grid],pg)+2*H*B
        assert loss>=average([(x-h)**2 for x,h in zip(y,yh)],w)
        assert max(0,quantile_cost(y,w,grid,pg)-loss-H*B)**2<=4*loss*H*B
    print("M91-M93: 480 discrete heterogeneous threshold and quantile couplings")
if __name__=="__main__":
    block_law()
    moments()
    bit()
    masks()
    likelihood()
    threshold()

def cap_series():
    """Taylor coefficients via explicit integration of independent uniforms."""
    from math import factorial as fac
    n=0
    for l in range(1,5):
        for i in range(1,l+1):
            for k in range(0,33):
                left=sum(F((-1)**(a+k)*comb(l,a)*a**k,fac(k)) for a in range(l+1))
                right=0
                if k>=i:
                    for a in range(l-i+1):
                        m=[F((1+a)**t) for t in range(k-i+1)]
                        for _ in range(i-1):
                            m=[sum(F(comb(t,j),j+1)*m[t-j] for j in range(t+1)) for t in range(k-i+1)]
                        right+=F((-1)**(a+k-i)*l*comb(l-i,a),k*fac(k-i))*m[-1]
                assert left==right
                n+=1
    print("M99: %d rational coefficients for 10 order/threshold pairs through degree 32"%n)

def cap_coordinates():
    """Compare observation by direct subsampling to factorial inclusion-exclusion."""
    from collections import defaultdict
    laws=[[(F(1,2),F(3,10)),(F(1,2),F(7,10))],
          [(F(1,8),F(1,10)),(F(3,4),F(1,2)),(F(1,8),F(9,10))]]
    n=7
    sets=[frozenset(x for x in range(n) if mask&(1<<x)) for mask in range(1<<n)]
    def report(full,cap):
        direct=defaultdict(F)
        fact=defaultdict(F)
        for R,p in full.items():
            k=min(cap,len(R))
            for A in combinations(sorted(R),k):
                direct[frozenset(A)]+=p/comb(len(R),k)
            for l in range(len(R)+1):
                for A in combinations(sorted(R),l):
                    fact[frozenset(A)]+=p
        for A,p in direct.items():
            l=len(A)
            value=sum(((-1)**(len(B)-l))*(F(l,len(B)) if l==cap else F(1))*fact[B] for B in sets if A<=B)
            assert p==value
        assert sum(direct.values())==1
        return direct
    checked=0
    last={}
    for d in [1,2,4,8,16,64,256,1024]:
        v=F(1,d)
        a=[v*(x+1)/28 for x in range(n)]
        assert sum(a)==v
        full=[]
        for law in laws:
            full.append({S:sum(w*prod(a[i]*p if i in S else 1-a[i]*p for i in range(n)) for w,p in law) for S in sets})
        for cap in range(1,n+1):
            true,shadow=(report(part,cap) for part in full)
            checked+=len(true)+len(shadow)
            chi=sum((shadow[x]-p)**2/p for x,p in true.items())
            scaled=chi/v**(8-min(cap,4))
            assert scaled>0
            if d==1024:
                assert abs(scaled/last[cap]-1)<F(1,50)
            last[cap]=scaled
    print("M134, M139: %d exact reports with sampled coordinates; observed chi-square orders 7 6 5 4 4 4 4"%checked)

def cap_small_distances():
    """A discrete version of the squared-kernel estimate in (M137)."""
    from collections import defaultdict
    n=0
    rng=Random(20261216)
    for t in range(96):
        x=sorted(rng.sample(range(100),7))
        a={k:F(rng.randrange(5),35) for k in x}
        z=sum(a.values())
        for l in range(4):
            pos=defaultdict(F)
            square=0
            for xyz in product(x,repeat=3):
                delta=min(abs(p-q) for p,q in combinations(xyz,2))
                if delta<4:continue
                u=F(rng.choice([-1,1]),1+delta)
                pos[xyz[:l]]+=u*prod(a[y] for y in xyz[l:])
                square+=F(1,1+delta)*prod(a[y] for y in xyz)
            lhs=sum(prod(a[y] for y in xy)*r*r for xy,r in pos.items())
            assert lhs<=z**(3-l)*square
            n+=1
    print("M137: %d rational squared-kernel bounds with zero masses and forbidden triples"%n)
if __name__=="__main__":
    cap_series()
    cap_coordinates()
    cap_small_distances()
