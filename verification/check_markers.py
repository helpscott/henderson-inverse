"""Check AK9a and AK10 including repeated ordinary labels and square-free marks.
Four independent calculations: formal log, block moments, proper color classes
and connected spanning subgraphs. All coefficients are exact.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import factorial, prod

# Three dependent ordinary observables on three independent coins; two point marks.
support = ({0}, {0,1}, {1,2}, {1}, {2})
bound = (2, 3, 4, 1, 1)
states = []
for i,j,k in product((0,1),repeat=3):
    states.append((2-3*i,1-3*i+j,2*j-4*k,j,k))
labels = range(len(support))
zero=(0,)*len(labels)


def partitions(n):
    if not n:
        yield ()
        return
    for p in partitions(n-1):
        yield p+((n-1,),)
        for j in range(len(p)):
            yield p[:j]+(p[j]+(n-1,),)+p[j+1:]


@lru_cache(None)
def moment(indices):
    if len(set(indices))<len(indices):
        return F(0)
    return F(sum(prod(state[j] for j in indices) for state in states),len(states))


def log_series(degree):
    # Ordinary variables have no nilpotence limit. The two marks each have degree <= 1.
    z={}
    for exponents in product((0,1),repeat=len(labels)):
        if any(exponents):
            z[exponents]=moment(tuple(j for j in labels if exponents[j]))
    power={zero:F(1)}
    result={}
    for i in range(1,degree+1):
        nxt={}
        for v,m in power.items():
            for w,n in z.items():
                a=tuple(x+y for x,y in zip(v,w))
                if max(a[-2:])<=1 and sum(a)<=degree:
                    nxt[a]=nxt.get(a,F(0))+m*n
        for a,m in nxt.items():
            result[a]=result.get(a,F(0))+F((-1)**(i-1),i)*m
        power=nxt
    return result


def connected(n,edges):
    mask=1
    while True:
        old=mask
        for x,y in edges:
            p=(1 << x)|(1 << y)
            if mask & p:
                mask |= p
        if old==mask:
            return mask == (1<<n)-1


@lru_cache(None)
def colors(n,edges):
    # Independent color classes versus inclusion-exclusion on edge subsets.
    classes=0
    for p in partitions(n):
        if all(all(x not in b or y not in b for b in p) for x,y in edges):
            classes+=(-1)**(len(p)-1)*factorial(len(p)-1)
    signs=trees=0
    for k in range(n-1,len(edges)+1):
        for e in combinations(edges,k):
            if connected(n,e):
                signs+=(-1)**k
                trees+=int(k==n-1)
    assert signs==classes and abs(signs)<=trees
    return signs,trees


def check(nmax):
    expected=log_series(nmax)
    tested=repeated=marked=nonzero=0
    for a in product(*([range(nmax+1)]*3+[(0,1)]*2)):
        n=sum(a)
        if n==0 or n>nmax:
            continue
        lab=tuple(j for j,count in enumerate(a) for _ in range(count))
        def linked(x,y):
            return bool(support[lab[x]] & support[lab[y]])
        def ok(block):
            links=tuple((i,j) for i,j in combinations(range(len(block)),2) if linked(block[i],block[j]))
            return connected(len(block),links)
        raw=colored=absolute=F(0)
        for p in partitions(n):
            k=len(p)
            wt=prod(moment(tuple(lab[i] for i in b)) for b in p)
            raw+=(-1)**(k-1)*factorial(k-1)*wt
            if not wt or not all(ok(b) for b in p):
                continue
            E=tuple((i,j) for i,j in combinations(range(k),2)
                    if any(linked(x,y) for x in p[i] for y in p[j]))
            v,_=colors(k,E)
            colored+=v*wt
            absolute+=abs(v*wt)
        edges=tuple((i,j) for i,j in combinations(range(n),2) if linked(i,j))
        _,trees=colors(n,edges)
        assert raw==colored==expected.get(a,F(0))*prod(factorial(t) for t in a)
        assert absolute <= 2**(n-1)*trees*prod(bound[i] for i in lab)
        tested+=1
        repeated+=int(max(a)>1)
        marked+=int(bool(a[-2] or a[-1]))
        nonzero+=int(raw!=0)
    print("AK9a exact multi-indices",tested,"with repeats",repeated,"with marks",marked,"nonzero",nonzero)
    print("AK10 coloring/inclusion-exclusion graph tests",colors.cache_info().currsize)
    print("PASS  Terms of total degree <= %d. No analytic convergence is asserted by this check." % nmax)


if __name__=="__main__":
    assert __debug__
    check(6)

