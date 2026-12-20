"""Exact response bookkeeping in odd hard-exclusion rings. Standard library only."""
from fractions import Fraction as Q
from itertools import product
from functools import lru_cache
import sys
if sys.flags.optimize: raise RuntimeError('Assertions required')
def ring(L,activity,w2,w3):
    half=L//2
    ns=range(1,half+1)
    table=[]
    for a in product([0,1],repeat=L):
        if any(a[i]*a[i-1] for i in range(L)): continue
        N=sum(a)
        A=(N,)+tuple(sum(a[i]*a[(i+l)%L] for i in range(L)) for l in ns)
        table.append((a,A,activity**N*w2**A[2]*w3**A[3]))
    Z=sum(w for a,A,w in table)
    table=[(a,A,w/Z) for a,A,w in table]
    d=sum(A[0]*w for a,A,w in table)/L
    @lru_cache(None)
    def raw(idx):
        return sum(w for a,A,w in table if all(a[i] for i in idx))
    def E(*ind):
        return raw(tuple(sorted({i%L for i in ind})))
    def cov(i,j):
        ex=ey=exy=0
        for a,A,w in table:
            ex+=A[i]*w;ey+=A[j]*w;exy+=A[i]*A[j]*w
        return (exy-ex*ey)/L
    chi=cov(0,0)
    a2=[E(0,h)-d*d for h in range(L)]
    assert chi==sum(a2) and chi>0
    conv=[sum(a2[i]*a2[(h-i)%L] for i in range(L)) for h in range(L)]
    def C(i,j):return a2[(i-j)%L]
    def t3(i,j,k):
        return E(i,j,k)-d*(E(i,j)+E(i,k)+E(j,k))+2*d**3
    def t4(i,j,k,l):
        # raw fourth moment minus all lower connected partitions
        singles=d**4
        one_pair=(C(i,j)+C(i,k)+C(i,l)+C(j,k)+C(j,l)+C(k,l))*d**2
        pairs=C(i,j)*C(k,l)+C(i,k)*C(j,l)+C(i,l)*C(j,k)
        triples=d*(t3(i,j,k)+t3(i,j,l)+t3(i,k,l)+t3(j,k,l))
        return E(i,j,k,l)-singles-one_pair-pairs-triples
    B=[sum(t3(0,h,l) for l in range(L)) for h in range(half+1)]
    for h in ns: assert B[h]==cov(0,h)-2*d*chi
    cases=bad_drop_projection=bad_drop_all_equalpairs=bad_drop_image=0
    for h,l in product(ns,repeat=2):
        # left-hand side via raw, uncentered pair energies
        T=cov(h,l)-cov(h,0)*cov(l,0)/chi
        pieces=[t4(0,h,y,y+l) for y in range(L)]
        cross=conv[(h-l)%L]+conv[(h+l)%L]
        J=sum(pieces)-B[h]*B[l]/chi
        assert T==cross+J
        if h==1 or l==1:assert T==0
        bad_drop_projection+=int(T!=cross+sum(pieces))
        bad_drop_all_equalpairs+=int(T!=cross+J-sum(pieces[y] for y in range(L) if
                                            len({0,h,y,(y+l)%L})<4))
        bad_drop_image+=int(T!=conv[(h-l)%L]+J)
        cases+=1
    assert min(bad_drop_projection,bad_drop_all_equalpairs,bad_drop_image)>0
    # Include a nonzero diagonal for the kernel. Compute the pressure tangent by
    # differentiating the real pair weights and the compensated field separately.
    K=[Q(3,7)]+[Q(1+min(t,L-t),23) for t in range(1,L)]
    mass=sum(K)
    slope=(-mass*d+K[0]/2)*d+sum(K[h]*E(0,h) for h in ns)
    assert slope==-mass*d*d/2+sum(K[h]*a2[h] for h in range(L))/2
    assert slope!=sum(K[h]*a2[h] for h in range(L))/2
    print("L",L,"configs",len(table),"basis pairs",cases,
          "drop projection/repeated sites/reflected convolution",
          bad_drop_projection,bad_drop_all_equalpairs,bad_drop_image)
    return cases
total=0
for L in (7,9,11,13):
    for a,b,c in [(Q(2,3),Q(4,5),Q(3,2)),(Q(1),Q(1),Q(1)),(Q(7,3),Q(5,2),Q(2,3))]:
        total+=ring(L,a,b,c)
print(total,"fixed-density identities and 12 pressure checks passed.")
