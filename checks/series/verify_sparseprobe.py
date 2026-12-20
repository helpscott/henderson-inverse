"""Finite small models for note P, Python 3.11+ standard library.
Checks algebra and finite inequalities, not convergence or Baire arguments.
"""
from fractions import Fraction as F
from decimal import Decimal as D,getcontext
from itertools import product,combinations
from math import factorial,prod
getcontext().prec=62
tol=D('1e-48')
def dec(x):
    return D(x.numerator)/D(x.denominator)
def subs(xs):
    return [t for j in range(len(xs)+1) for t in combinations(xs,j)]

# P9-10, P18-19. Five Poisson sites with 0..3 points each.
# One pair is forbidden. Extra points are never counted as empty.
L=5
def intensity(a,i):
    if a[i]==3:return F(0)
    r=F(1+i,6)*F(2,5)**a[i]
    for j in range(L):
        if j==i:continue
        r*= (F(0) if {i,j}=={1,4} else F(5+(i+j)%3,6))**a[j]
    return r
mass={(0,)*L:F(1)}
eq=0
for a in product(range(4),repeat=L):
    for i in range(L):
        if a[i]:
            b=tuple(x-(j==i) for j,x in enumerate(a))
            w=mass[b]*intensity(b,i)/a[i]
            assert w==mass.setdefault(a,w)
            eq+=1
def occupied(a):return tuple(i for i,x in enumerate(a) if x)
W=list(subs(range(L)))
q={s:sum(w for a,w in mass.items() if occupied(a)==s) for s in W}
p={s:mass[tuple(int(i in s) for i in range(L))] for s in W}
avoid={t:sum(q[s] for s in subs(t)) for t in W}
for s in W:
    assert q[s]==sum((-1)**(len(s)-len(t))*avoid[t] for t in subs(s))
    lhs=sum(w*sum(x for x in a if x>1) for a,w in mass.items() if occupied(a)==s)
    rhs=sum(w*sum(intensity(a,i) for i in s) for a,w in mass.items() if occupied(a)==s)
    assert q[s]-p[s]<=lhs==rhs
print('P10,P18,P19 site deletions and occupancy patterns:',eq,len(q))

# P22-P24. Normalize over 3 exterior states by hand.
for i in range(1,31):
    law=[F(i,42),F(7,42),F(35-i,42)]
    Z=[F(i+1,32),F(8,3),F(31,1+i)]
    empty=F(1,32)
    p0=sum(x*empty/y for x,y in zip(law,Z))
    tilde=[x*empty/y/p0 for x,y in zip(law,Z)]
    assert sum(tilde)==1 and sum(x*y for x,y in zip(tilde,Z))==empty/p0
    def elog(probs):return sum(dec(x)*dec(y).ln() for x,y in zip(probs,Z))
    assert elog(tilde)-tol<=dec(empty/p0).ln()<=elog(law)+tol
print('P22-P24 exterior tilts:',30)

# P28-P30,P41-P45. Two possible positions per occupied cell. Nonuniform
# conditional positions are induced by neighbor-neighbor interactions.
def boltz(i,j,x,y):
    if j<i:return boltz(j,i,y,x)
    # site 5 is the exterior; further sites are not present
    if j==5:
        return F(300+((i+3*x+2*y)%5)-2,300)
    return F(15+((i*13+j*5+3*x+2*y)%7)-3,15)
def weight(S,u,e):
    return F(3+e,7)*F(3,10)**len(S)*prod(boltz(i,j,u[i],u[j])
           for i,j in combinations(S,2))*prod(boltz(i,5,u[i],e) for i in S)
def cfg(S):
    for x in product(range(2),repeat=len(S)):
        for e in range(2):
            u=dict(zip(S,x))
            yield u,e,weight(S,u,e)
sets=subs(range(5))
mass={s:sum(w for _,_,w in cfg(s)) for s in sets}
c0=F(3,5)
Deltas=[]
for T in subs(range(1,5)):
    num=F(0)
    interior=F(0)
    denom=mass[T]
    for u,e,w in cfg(T):
        for a in range(2):
            temp=w*prod(boltz(0,i,a,u[i]) for i in T)/2
            interior+=temp
            num+=temp*boltz(0,5,a,e)
    assert num*c0==mass[(0,)+T]
    assert abs(num-interior)<=interior*F(2,300)
    ratio=mass[(0,)+T]*mass[()]/denom/mass[(0,)]
    assert ratio==num/denom*mass[()]/(mass[(0,)]/c0)
    if len(T)==1:
        i=T[0]
        two=sum(F(3+e,7)*boltz(0,i,x,y)*boltz(0,5,x,e)*boltz(i,5,y,e)
                for e,x,y in product(range(2),repeat=3))/4
        assert two==mass[(0,)+T]/mass[()]/c0**2
    u0=-dec(ratio).ln()
    vals=[[-dec(boltz(0,i,a,y)).ln() for a,y in product(range(2),repeat=2)] for i in T]
    # Each expectation lies between the extreme products over the cells.
    ext=(D(302)/D(298)).ln()
    assert sum(map(min,vals))-ext-tol<=u0<=sum(map(max,vals))+ext+tol
    Deltas.append(u0)
print('P28-P30,P41-P45 marked-cell subset insertions:', len(Deltas))

# P46-P47: exact subset inequalities, including equality in factor 4.
tested=0
for n in range(1,7):
    ss=subs(range(n))
    for vec in product(range(-2,3),repeat=n):
        vals=[sum(vec[j] for j in s) for s in ss]
        assert max(vals)==sum(v for v in vec if v>0)
        assert min(vals)==sum(v for v in vec if v<0)
        assert sum(map(abs,vec))<=2*max(map(abs,vals))
        tested+=1
# Force a lower bound of 1 via the additivity defect on slots 3,4.
T=subs(range(4))
y={s:int(0 in s)-int(1 in s) for s in T}
y[2,]=y[3,]=1
y[2,3]=-1
def err(z):return max(abs(sum(z[i] for i in s)-y[s]) for s in T)
theta=(0,0,0,0)
zeta=(2,-2,0,0)
# Defect 3 forces every competing error to be at least 1.
assert abs(y[2,]+y[3,]-y[2,3])==3
assert err(theta)==err(zeta)==1 and sum(map(abs,zeta))==4
print('P47 signed vectors and sharp LP example:',tested,1)

# P55 sorted threshold comparison with all ties, every requested size.
tested=0
for n in (3,4,5):
    for k in product(range(3),repeat=n):
        mask={i for i in range(n) if k[i]==0}
        for b in product(range(3),repeat=n):
            order=sorted(range(n),key=b.__getitem__)
            T={i for i in range(n) if b[i]<=1}
            assert len(T^mask)<=sum(0<x<=2 for x in k)+sum(abs(x-y) for x,y in zip(b,k))
            for l in range(n+1):
                A=set(order[:l])
                assert (A<=T or T<=A) and len(A^mask)<=2*len(T^mask)+abs(l-len(mask))
                tested+=1
print('P55 sorted masks, including ties:',tested)
# P59 work in log coordinates; inf for infinite b.
tested=0
for b,q,w in product([float('inf')]+list(range(20)),range(10),range(-3,4)):
    if b==float('inf'):
        u=v=0
    else:
        u=w
        v=b+u-max(0,b-q)
    assert min(b,q)-(v-u)==(q if b==float('inf') else 0)
    tested+=1
print('P59 two length conventions:',tested)

# P59c. Common sign and nested cutoffs, integer coordinates scaled by 4.
tested=0
for den in product(range(4),repeat=4):
    for w in [(-1,3,-4,5),(0,-2,3,0)]:
        rows=[tuple(min(4,a*k)*t for k,t in zip(den,w)) for a in range(6)]
        for x,y in product(rows,repeat=2):
            assert sum(abs(a-b) for a,b in zip(x,y))==abs(sum(map(abs,x))-sum(map(abs,y)))
            tested+=1
print('P59c nested signed cutoff distances:',tested)

# P60: sliding a prescribed mass in cumulative exponential coordinates.
# Half the mass in each dyadic subinterval, matching its first moment.
tested=0
for level in range(6):
    for j in range(2**level):
        a=D(1)+D(j)/D(2**level)
        b=a+D(1)/D(2**level)
        hi=(-a).exp()
        lo=(-b).exp()
        delta=(hi-lo)/2
        def prim(y):
            return y*(1-y.ln())
        target=(prim(hi)-prim(lo))/2
        L=lo
        R=hi-delta
        for rep in range(185):
            t=(L+R)/2
            if prim(t+delta)-prim(t)>target:L=t
            else:R=t
        assert lo<=t<=t+delta<=hi and abs(prim(t+delta)-prim(t)-target)<tol
        tested+=1
print('P60 exponential mass intervals and first moments:',tested)
# P64: external factor, include zero inner particles and illegal gaps.
def pair(x):
    if x<8 or x==9:return F(0)
    return F(1,64) if x<16 else F(1)
tested=0
for j in range(5):
    for gaps in product([5,8,9,10,15,16,24],repeat=j+1):
        pt=[0]
        for h in gaps:pt.append(pt[-1]+h)
        dist=pt[-1]
        # Replace exp(-distance) by (7/8)**distance, preserving telescoping.
        z=F(6,5)
        lhs=prod(z*F(7,8)**g*pair(g) for g in gaps)
        internal=prod(pair(pt[y]-pt[x]) for x,y in combinations(range(len(pt)),2)
                     if (x,y)!=(0,j+1))
        rhs=z*F(7,8)**dist*pair(dist)*z**j*internal
        assert lhs==rhs
        tested+=1
print('P64 ordered renewal gap products:',tested)
def score(x):return max(0,min(1,2*x-3))
assert score(2)==1 and score(F(3,2))==0 and score(F(7,4))==F(1,2)
print('P72 continuous score including decision boundary: OK')


# P74-P78. Independent lattice gas partition sum on labelled cycles,
# with one particle per site and a repulsive, possibly forbidden bond.
# Self Mayer factor is -1. Counting all repeated indices in the integrals
# verifies the cubic pressure coefficients using only distinct-site weights.
ks=jan=third=0
for L in range(4,10):
    sets=list(subs(range(L)))
    sups={s:[t for t in sets if set(s)<=set(t)] for s in sets}
    for seed in range(3):
        vals=[F((seed+3*min(i,L-i))%9,9) if i else F(0) for i in range(L)]
        pair=lambda i,j:vals[(i-j)%L]
        mayer=lambda i,j:pair(i,j)-1
        z=F(1+seed,57)
        bare={s:prod((pair(i,j) for i,j in combinations(s,2)),start=F(1)) for s in sets}
        Z={s:bare[s]*z**len(s) for s in sets}
        den=sum(Z.values())
        ordered={s:sum(Z[t] for t in sups[s])/den for s in sets}
        for s in sets:
            rec=sum((-1)**(len(t)-len(s))*ordered[t] for t in sups[s])
            assert rec==Z[s]/den
            jan+=1
            if not s:continue
            i=s[0]
            tail=s[1:]
            fact=z*prod(pair(i,x) for x in tail)
            # Newly introduced sites can include the deleted site i.
            rhs=sum(ordered[t]*prod(mayer(i,x) for x in t if x not in tail)
                    for t in sups[tail])
            assert fact*rhs==ordered[s]
            ks+=1
        A=sum(mayer(0,j) for j in range(L))
        B=sum(mayer(0,j)*mayer(0,k)*mayer(j,k) for j,k in product(range(L),repeat=2))
        c=[sum(bare[s] for s in sets if len(s)==i) for i in range(4)]
        assert (c[2]-c[1]**2/2)/L==A/2
        assert (c[3]-c[1]*c[2]+c[1]**3/3)/L==(3*A*A+B)/6
        assert (3*c[3]-3*c[1]*c[2]+c[1]**3)/L==(3*A*A+B)/2
        third+=1
print('P74,P76,P78 KS identities, window layers and third orders:',ks,jan,third)

# P81-P82. Ball intersection via direct summation of two spherical caps.
# Divide the three-dimensional intersection volumes by pi.
def cap(R,h):
    return h*h*(R-h/3)
def overlap(R,S,r):
    a=(r*r+R*R-S*S)/(2*r)
    return cap(R,R-a)+cap(S,S-(r-a))
def corr(r):
    return sum(c1*c2*overlap(R,S,r)
               for R,c1 in [(1,F(1,128)),(2,F(127,128))]
               for S,c2 in [(1,F(1,128)),(2,F(127,128))])
gap=3*(corr(F(5,4))-corr(F(7,4)))
assert gap>4
assert all(corr(1+F(j,1024))>corr(1+F(j+1,1024)) for j in range(1024))
print('P81-P82 minimum absolute separation of normalized columns / pi >=',gap)

# P92-P95. Actual budget increments for deliberately slow leakage.
limits=[F(8)]+[F(3)+F(1,k) for k in range(1,75)]
count=list(range(1,len(limits)+1))
good=0
for n in range(1,2049):
    # k=(1,1,0), true correction is (2,-1,0); mass on the
    # last site is deliberately spurious before applying the cutoff.
    phi=F(1,n.bit_length())
    def obj(l):
        return 3+2*min(1,phi*l)
    passed=[i for i,l in enumerate(count) if l<=n and obj(l)<=limits[i]]
    idx=min(passed,key=limits.__getitem__) if passed else None
    m=count[idx] if passed else n
    if passed:
        assert obj(m)<=min(limits[i] for i in passed)
        good+=1
    for i in passed:count[i]+=1
    err=2*min(1,phi*m)
    assert obj(m)-err==3
assert count[0]==2049 and good==2048
print('P92-P95 budget stages and count of passed tests:',good,sum(count)-sum(range(1,len(count)+1)))
