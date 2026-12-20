"""Finite checks associated with [Q]. Python 3.11+, stdlib only. No thermodynamic claims."""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from decimal import Decimal as D, getcontext
from math import prod
from collections import Counter

def subsets(xs):
    xs=tuple(xs)
    for r in range(len(xs)+1):yield from combinations(xs,r)

def identities(n):
    z=F(2,9)
    allsites=tuple(range(n))
    dist=lambda i,j:min((i-j)%n,(j-i)%n)
    phi=lambda i,j:F(0) if i==j else F(n+dist(i,j),2*n)
    b=lambda i:2 if i%n==0 else -1 if i%n in (1,n-1) else 0
    def W0(i):return sum(b(k)*b(k-i) for k in allsites)
    wt=[W0(i) for i in allsites]
    W=lambda i:wt[i%n]
    assert sum(wt)==0
    alpha=F(14,15)
    @lru_cache(None)
    def mic(X):
        return z**len(X)*prod(phi(i,j) for i,j in combinations(X,2))
    def ew(X):return sum(W(i-j) for i,j in combinations(X,2))
    def A(y,X):return sum(W(y-i) for i in X)
    def hh(y,X):return sum(b(y-i) for i in X)
    rows=[(M,mic(M),mic(M)*alpha**ew(M)) for M in subsets(allsites)]
    fm=sum(p for _,p,_ in rows)
    Z=sum(p for _,_,p in rows)
    assert sum(p*ew(M) for M,_,p in rows)/Z <= sum(p*ew(M) for M,p,_ in rows)/fm
    assert sum(p*A(0,M) for M,_,p in rows)==0
    for M,_,p in rows:
        assert 2*ew(M)+len(M)*W(0)==sum(hh(i,M)**2 for i in allsites)
    @lru_cache(None)
    def raw(X):return sum(p for M,_,p in rows if set(X)<=set(M))/Z
    @lru_cache(None)
    def baseX(X):
        return [(M,p*mic(X)*prod(phi(i,j) for i in X for j in M)/Z)
                for M,_,p in rows if not set(X).intersection(M)]
    def field(y,M):return 1 if y is None else A(y,M)
    @lru_cache(None)
    def S(X,y):return sum(p*field(y,M) for M,p in baseX(X))
    @lru_cache(None)
    def R(X,Y,y):
        union=tuple(sorted(X+Y))
        def term(M):
            exp=ew(Y)+sum(A(i,M) for i in Y)
            return alpha**exp*field(y,M+Y)-field(y,M)
        return sum(p*term(M) for M,p in baseX(union))
    count=adj=nz=0
    for X in subsets(allsites):
        if not X:continue
        assert raw(X)==sum(p*alpha**(ew(X)+sum(A(i,M) for i in X)) for M,p in baseX(X))
        x=X[0];X1=X[1:]
        for y in [None,x,(x+2)%n]:
            right=F(0);wo=F(0)
            for Y in subsets(i for i in allsites if i not in X1):
                w=prod((phi(x,i)-1 for i in Y),start=F(1))
                s=S(tuple(sorted(X1+Y)),y)
                right+=w*(s+R(X1,Y,y))
                wo+=w*s
                adj+=1
            scale=z*prod(phi(x,i) for i in X1)
            assert S(X,y)==scale*right
            nz+=int(S(X,y)!=scale*wo)
            count+=1
    return len(rows),count,adj,nz

def lin(A,b):
    n=len(b);M=[r[:]+[v] for r,v in zip(A,b)]
    for j in range(n):
        a=max(range(j,n),key=lambda i:abs(M[i][j]))
        M[j],M[a]=M[a],M[j]
        p=M[j][j]
        assert abs(p)>D('1e-30')
        M[j]=[u/p for u in M[j]]
        for i in range(n):
            if i!=j:
                q=M[i][j]
                M[i]=[a-q*b for a,b in zip(M[i],M[j])]
    return [r[n] for r in M]

def matching():
    getcontext().prec=76
    n=16
    hist=Counter()
    for M in subsets(range(n)):
        cnt=[0]*9
        cnt[0]=len(M)
        for i,j in combinations(M,2):cnt[min(j-i,n-j+i)]+=1
        hist[tuple(cnt)]+=1
    assert sum(hist.values())==65536
    z=D('0.13')
    def eval_v(v,der=True):
        den=D(0)
        ex=[D(0)]*6
        corr=[[D(0)]*6 for _ in range(6)]
        mC=[D(0)]*6
        for m,k in hist.items():
            H=sum(x*y for x,y in zip(v,m[1:]))
            w=D(k)*z**m[0]*(-H).exp()
            x=m[1:4]+(m[0],0,H)
            den+=w
            for i in range(6):
                ex[i]+=w*x[i]
                if der:
                    mC[i]+=w*m[i+1]
                    for j in range(6):corr[i][j]+=w*x[i]*m[j+1]
        mu=[x/den for x in ex]
        rhs=mu[:]
        rhs[4]=den.ln()
        J=[[(mu[i]*mC[j]-corr[i][j])/den for j in range(6)] for i in range(6)]
        for j in range(6):
            J[4][j]=-mC[j]/den
            J[5][j]+=mC[j]/den
        return rhs,J
    ref=[D('0.4')*(-D('0.32')*i).exp() for i in range(1,9)]
    target,_=eval_v(ref,False)
    # Autocorrelation of values (-1,2,-1) at -4,0,4 on a 16-cycle.
    W=[0,0,0,-4,0,0,0,2]
    v=[a+D('0.00001')*w for a,w in zip(ref,W)]
    for j in range(11):
        res,J=eval_v(v)
        gap=[x-y for x,y in zip(target,res)]
        if max(map(abs,gap))<D('1e-54'):break
        inc=lin(J,gap)
        for i in range(6):v[i]+=inc[i]
    assert max(map(abs,gap))<D('1e-54')
    assert abs(v[-1]-ref[-1])>D('1e-5')
    assert max(abs(x-y) for x,y in zip(v,ref))<D('.05')
    print('Q53,Q54 16-site matching: states, distinct count rows, Newton updates:',sum(hist.values()),len(hist),j)
    print('three pair bins, density, log partition, signed energy: max absolute residual < 1e-54; changed last shell > 1e-5')

if __name__=='__main__':
    print('Q31,Q38,Q46 exact checks: states, recursions, subsets, failures without residual:',*map(sum,zip(*(identities(n) for n in (5,6)))))
    matching()
    print('finite checks only; no asymptotic or continuum validation')
