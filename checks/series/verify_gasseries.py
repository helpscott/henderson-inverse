"""Finite rational tests of G84--G105. Python 3.11+. Independent of all prior code.
A site has at most one point, so phi(0) is set to zero; coincidences on the
integrated sites must be removed. Series are in number density per site.
"""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from math import prod
from collections import Counter

N=5
K=N+2
Z=(F(0),)*(K+1)
I=(F(1),)+Z[1:]
R=(F(0),F(1))+Z[2:]
def add(*X):
    return tuple(sum(col,F(0)) for col in zip(*X)) if X else Z
def scale(a,x):
    return Z if not a else tuple(a*b for b in x)
def diff(x,y): return tuple(a-b for a,b in zip(x,y))
def mul(x,y):
    if not x[0] and x==Z or not y[0] and y==Z:return Z
    v=list(Z)
    for k,a in enumerate(x):
        if a:
            for l,b in enumerate(y[:K+1-k]):
                if b:v[k+l]+=a*b
    return tuple(v)
def product(it):
    x=I
    for y in it:
        x=mul(x,y)
        if x==Z:return Z
    return x
def inv(x):
    assert x[0]==1
    b=list(I)
    for j in range(1,K+1):
        b[j]=-sum(x[i]*b[j-i] for i in range(1,j+1))
    return tuple(b)
def ln(x):
    assert x[0]==1
    b=list(Z)
    for j in range(1,K+1):
        b[j]=x[j]-sum(F(i,j)*b[i]*x[j-i] for i in range(1,j))
    return tuple(b)
def exp(x):
    assert x[0]==0
    b=list(I)
    for j in range(1,K+1):
        b[j]=sum(F(i,j)*x[i]*b[j-i] for i in range(1,j+1))
    return tuple(b)
def upto(x,j):return tuple(x[:j+1])+Z[j+1:]
def setat(x,j,a):return x[:j]+(a,)+x[j+1:]
def cycle(g):
    n=len(g)
    sites=tuple(range(n))
    assert g[0]==0 and all(g[i]==g[-i] for i in sites)
    sets=[X for k in range(n+1) for X in combinations(sites,k)]
    def distance(i,j):return (i-j)%n
    def prod0(X):return prod((g[i-j] for i,j in combinations(X,2)),start=F(1))
    # This calculation only uses the normalized KS recursion with g prescribed.
    H={X:scale(prod0(X),I) for X in sets}
    D=I
    cavity=[I for _ in sites]
    phi=[scale(a,I) for a in g]
    nks=0
    for j in range(1,N+1):
        f=[diff(a,I) for a in phi]
        @lru_cache(None)
        def B(x,X):
            free=tuple(u for u in sites if u not in X)
            q=Z
            for l in range(1,min(j,len(free))+1):
                for U in combinations(free,l):
                    y=mul(product(f[x-u] for u in U),H[tuple(sorted(X+U))])
                    q=add(q,Z[:l]+y[:K+1-l])
            return upto(q,j)
        D=add(I,B(0,()))
        d=inv(D)
        for y in sites:
            cavity[y]=upto(mul(d,add(I,B(0,(y,)))),j)
            phi[y]=upto(scale(g[y],inv(cavity[y])),j)
        for X in sets:
            if 2<=len(X)<=N+1-j:
                x,U=X[0],X[1:]
                pre=product(phi[x-u] for u in U)
                raw=mul(mul(pre,d),add(H[U],B(x,U)))
                H[X]=upto(raw,j)
                nks+=1
                if len(X)==2:assert H[X]==scale(g[X[0]-X[1]],I)
    s=[upto(ln(x),N) for x in cavity]
    logD=upto(ln(D),N)
    # Independent grand canonical enumeration by occupied subsets, not KS.
    def exact_forward(phi):
        weights={X:product(phi[i-j] for i,j in combinations(X,2)) for X in sets}
        A=[Z]*(n+1)
        for X,a in weights.items():A[len(X)]=add(A[len(X)],a)
        # [sum_{X} (|X|/n-r) z^{|X|} weight(X)] = 0 is triangular in z.
        z=R
        for j in range(2,N+2):
            term=I; res=Z
            for m in range(0,min(j,n)+1):
                res=add(res,mul(diff(scale(F(m,n),I),R),mul(term,A[m])))
                term=mul(term,z)
            z=setat(z,j,-res[j])
        zp=[I]
        for j in range(n):zp.append(mul(zp[-1],z))
        weights={X:mul(w,zp[len(X)]) for X,w in weights.items()}
        den=add(*weights.values())
        num=add(*(w for X,w in weights.items() if 0 in X))
        assert upto(diff(num,mul(R,den)),N+1)==Z
        zrat=z[1:]+(F(0),)
        qq=mul(mul(zrat,zrat),inv(den))
        Y=[]
        for y in sites:
            cv=add(*(mul(w,product(mul(phi[-i],phi[y-i]) for i in X))
                     for X,w in weights.items() if y not in X and 0 not in X))
            Y.append(upto(mul(qq,cv),N))
        return Y,upto(inv(zrat),N),den,weights
    y1,d1,Z1,A=exact_forward(phi)
    assert y1==cavity and d1==D
    for y in sites[1:]:
        pair=add(*(w for X,w in A.items() if 0 in X and y in X))
        assert pair==scale(g[y],mul(mul(R,R),Z1)),(n,y,pair)
    press=scale(F(1,n),ln(Z1))
    assert press[1]==1
    for j in range(2,N+2):
        target=-F(j-1,j)*logD[j-1]-F(j-2,2*j)*sum(g[i]*s[i][j-2] for i in sites)
        assert press[j]==target,(j,press[j],target)
    def conv(f,b):
        return [sum(f[i]*b[y-i] for i in sites) for y in sites]
    h=[x-1 for x in g]
    a=conv(h,h)
    b=conv(h,a)
    for y in sites:
        fifth=sum(h[i]*h[y-i]*h[j]*h[y-j]*h[i-j] for i in sites for j in sites)/2
        assert s[y][1]==a[y] and s[y][2]==-b[y]+fifth
    # Independently take formal IBI steps, adjusting activity by enumeration.
    cur=[Z]*n
    main=a
    leads=0
    for j in range(N):
        for y in sites:
            err=diff(cur[y],s[y])
            assert all(u==0 for u in err[:j+1])
            assert err[j+1]==-main[y],(n,y,j,err[j+1],main[y])
            if main[y]:leads+=1
        main=[-2*u for u in conv(h,[g[i]*main[i] for i in sites])]
        if j+1<N:
            it=[scale(g[i],exp(scale(-1,cur[i]))) for i in sites]
            cur=[upto(ln(a),N) for a in exact_forward(it)[0]]
    return Counter(positions=n,cavity_coefficients=n*N,pressure_terms=N,
                   second_order=n,IBI_leading_coefficients=n*N,
                   IBI_nonzero=leads,correlation_layers=nks,
                   actual_pair_terms=(n-1)*(N+1))

def shoulder():
    # h(x) = -(1_{|x|<1}+1_{|x|<2})/2. Intersect two intervals at x=3/2.
    x=F(3,2)
    boxes=[(max(-i,x-j),min(i,x+j)) for i in (1,2) for j in (1,2)]
    def pos(y):return max(F(0),y)
    def area(I,J,t):
        # area in two intervals u in I, v in J with u-v <= t
        a,b=I; c,d=J
        t=t-a+d
        return (pos(t)**2-pos(t-(b-a))**2-pos(t-(d-c))**2+pos(t-(b-a)-(d-c))**2)/2
    a=sum(v-u for u,v in boxes)/4
    B=-sum((area(i,j,r)-area(i,j,-r)) for i in boxes for j in boxes for r in (1,2))/64
    assert 0<-B<a*a/2
    # Validation independent of the area formula. Split each box into half-units;
    # a strip |u-v|<r on each square covers it, half of it, or none of it.
    def grid(I):return range(int(2*I[0]),int(2*I[1]))
    total=sum((2 if abs(u-v)<2*r else 1 if abs(u-v)==2*r else 0)
             for i in boxes for j in boxes for r in (1,2) for u in grid(i) for v in grid(j))
    assert -B==F(total,512)
    print('G100 at x=3/2 (d=1): a, HNC and PY second-order errors:',a,-B,-(B+a*a/2))

if __name__=='__main__':
    s=Counter()
    for n in (5,6,7,8):
        for q in (0,1):
            g=[F(0) if not i or (q==0 and min(i,n-i)==1)
               else F(7+min(i,n-i)*q,8+min(i,n-i)%3) for i in range(n)]
            s+=cycle(g)
    print('G84-G105 exact finite rings: 8, degree:',N)
    for key,val in sorted(s.items()):print(key,val)
    shoulder()
    print('Finite-order identities only. No convergence or radius test.')
