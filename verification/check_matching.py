"""Independent finite data check for AD3–4, AD10–14. No continuum approximation."""
from fractions import Fraction as F
from itertools import product, combinations
from functools import lru_cache
from math import prod

def ring(n, z, interaction, excluded):
    # Each positive distance is strictly less than half the circumference.
    rows=[]
    for row in product((0,1),repeat=n):
        def pairs(d):
            return sum(row[i]*row[(i+d)%n] for i in range(n))
        if excluded and pairs(1): continue
        weight=z**sum(row)*interaction**pairs(2)*F(5,4)**pairs(3)
        rows.append((weight,row,tuple(pairs(h) for h in range(n))))
    Z=sum(r[0] for r in rows)
    density=sum(w*sum(r) for w,r,_ in rows)/(n*Z)
    def cov(f,g):
        u=sum(w*f(r,p) for w,r,p in rows)
        v=sum(w*g(r,p) for w,r,p in rows)
        return sum(w*f(r,p)*g(r,p) for w,r,p in rows)/Z-u*v/Z**2
    def num(r,p): return sum(r)
    def pair(h): return lambda r,p:p[h]
    def moment(*args):
        return memo(tuple(sorted(i%n for i in args)))
    @lru_cache(None)
    def memo(args):
        return sum(w*prod(r[i]-density for i in args) for w,r,p in rows)/Z
    def a(h):
        return moment(0,h)
    def b(h):
        return sum(moment(0,h,y) for y in range(n))
    def c4(h,y,l):
        return (moment(0,h,y,y+l) - a(h)*a(l)
                - a(y)*a(y+l-h)-a(y+l)*a(y-h))
    def aa(h):
        return sum(a(i)*a(h-i) for i in range(n))
    chi=sum(a(i) for i in range(n))
    assert chi==cov(num,num)/n and chi>0
    count=misses=0
    for h,l in product(range(1,(n+1)//2),repeat=2):
        schur=(cov(pair(h),pair(l))-cov(pair(h),num)*cov(num,pair(l))/cov(num,num))/n
        raw=sum(c4(h,y,l) for y in range(n))+aa(h-l)+aa(h+l)-b(h)*b(l)/chi
        assert raw==schur
        # Deliberate mutation. Dropping all cross coincidences must be detectable.
        broken=sum(c4(h,y,l) for y in range(n) if len({0,h,y,(y+l)%n})==4)+aa(h-l)+aa(h+l)-b(h)*b(l)/chi
        misses+=int(broken!=schur)
        if h==l:
            assert schur>=0
            if excluded and h==1: assert schur==0
        count+=1
    return count,misses

def projection():
    # Input: all spanning trees on up to four labelled points, including single
    # identifications between 0,h and y,y+l. Compute paths by cutting an edge.
    cases=0
    classes=set()
    for merge in [None,(0,2),(0,3),(1,2),(1,3)]:
        labels=list(range(4))
        if merge is not None:
            a,b=merge
            labels[b]=a
        nodes=set(labels)
        edges=list(combinations(sorted(nodes),2))
        for tree in combinations(edges,len(nodes)-1):
            def component(es):
                c={0}
                for _ in nodes:
                    for a,b in es:
                        if a in c or b in c: c.update([a,b])
                return c
            if component(tree)!=nodes: continue
            cols=[]
            for e in tree:
                c=component([j for j in tree if j!=e])
                x,y,u,v=(int(t in c) for t in labels)
                cols.append((y-x,v-u))
            det=lambda a,b:a[0]*b[1]-a[1]*b[0]
            assert any(det(u,v) for u,v in combinations(cols,2))
            for mask in range(2**len(cols)):
                wide=[e for i,e in enumerate(cols) if (mask>>i)&1 and e!=(0,0)]
                if not wide:
                    tag="short"
                elif any(det(u,v) for u,v in combinations(wide,2)):
                    tag="two independent"
                else:
                    a,b=wide[0]
                    tag="h" if b==0 else "l" if a==0 else "h-l" if a==b else "h+l"
                    assert all(det((a,b),x)==0 for x in wide)
                    assert any(det((a,b),x) for x in cols)
                classes.add(tag)
                cases+=1
    assert len(classes)==6
    print("AD11 exact tree projections   %d, cases =" % cases,sorted(classes))

def algebra():
    checks=0
    for chi in (F(1,13),F(1,3),F(5,3),F(9,2)):
        for i in range(100):
            w=F(i,100)/chi
            theta=w/(1-chi*w)
            chi_new=chi+chi**2*theta
            assert theta-(1+chi*theta)**2/chi_new==-1/chi
            if i:
                assert -(1+chi*theta)**2/chi_new!=-1/chi
            b=chi_new**2-chi**2
            assert b>=0
            m=chi**2
            A=-b/(m+b)
            assert (1+b/m)*(1+A)==1
            checks+=1
    print("AD10 bridge after projection and AD13 full-line multiplier   %d" % checks)

def no_smallness():
    # Short-coordinate to broad-coordinate rank-one map. Its norm does not
    # vanish, but its square does after any bounded diagonal preserving flatness.
    for n in range(2,65):
        amplitude=F(1,n)
        assert n*amplitude==1
        bounded_diagonal=[F(3*i+1,2*i+1) for i in range(n)]
        first=sum(x*amplitude for x in bounded_diagonal)
        second=first*amplitude*bounded_diagonal[0]
        assert 1<=first<2 and second<=F(2,n)
    print("AD14 synthetic rank-one test   63 sizes")

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Do not disable assertions")
    checks, mutants=0,0
    for n,z,a,hard in product([7,9],[F(2,3),F(5,2)],[F(1,3),F(2)], [False,True]):
        n1,n2=ring(n,z,a,hard)
        checks+=n1
        mutants+=n2
    assert mutants>0
    print("AD3–4 rational ring entries   %d, omitted-cross mutants detected   %d" % (checks,mutants))
    projection()
    algebra()
    no_smallness()
    print("PASS  Finite lattice and algebraic analogues only.")

