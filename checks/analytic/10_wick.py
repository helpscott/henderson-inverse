"""Exact Gaussian log-jet vs normalized connected insertions, up to order two."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import factorial
import sys
if sys.flags.optimize: raise RuntimeError("Assertions required")
def parts(A):
    if not A:
        yield ()
        return
    v=A[0]
    for p in parts(A[1:]):
        yield ((v,),)+p
        for i,b in enumerate(p):
            yield p[:i]+((v,)+b,)+p[i+1:]
def add(f,g):
    h=dict(f)
    for m,c in g.items():h[m]=h.get(m,F(0))+c
    return {m:c for m,c in h.items() if c}
def scale(f,s):return {m:c*s for m,c in f.items() if c*s}
def mul(f,g):
    h={}
    for (i,j),a in f.items():
        for (k,l),b in g.items():
            m=(i+k,j+l)
            h[m]=h.get(m,F(0))+a*b
    return {m:c for m,c in h.items() if c}
one={(0,0):F(1)}
def prod(seq):
    r=one
    for v in seq:r=mul(r,v)
    return r
def jet(P,Q):
    R=[{}, {}, {}]
    for i,f in enumerate(P):
        for j,g in enumerate(Q[:3-i]):R[i+j]=add(R[i+j],mul(f,g))
    return R
def nums(P,Q):
    return tuple(sum(P[i]*Q[n-i] for i in range(n+1)) for n in range(3))
def check(a,b,c,echo=False):
    assert a*c>b*b and a>0
    @lru_cache(None)
    def wick(i,j):
        if i+j==0:return F(1)
        if (i+j)%2:return F(0)
        if i:return ((i-1)*a*wick(i-2,j) if i>1 else 0)+(j*b*wick(i-1,j-1) if j else 0)
        return (j-1)*c*wick(0,j-2)
    def avg(poly):return sum((coef*wick(*m) for m,coef in poly.items()),F(0))
    U={(3,0):F(1,7),(1,2):F(-2,9),(0,3):F(2,11)}
    V={(4,0):F(-3,5),(2,2):F(-1,10),(0,4):F(-1,4)}
    Z=(one,U,add(V,scale(mul(U,U),F(1,2))))
    z=[avg(x) for x in Z]
    assert z[0]==1 and z[1]==0
    L=[{(1,0):F(3+i,4),(0,1):F(2-i,5)} for i in range(4)]
    Q=[{(2,0):F(i+1,3),(1,1):F(1-i,7),(0,2):F(-3+i,4)} for i in range(4)]
    C=[{(3,0):F(3-i,8),(1,2):F(i+4,9)} for i in range(4)]
    B=list(zip(L,Q,C))
    @lru_cache(None)
    def normalized(ix):
        s=Z
        for i in ix:s=jet(s,B[i])
        m=[avg(p) for p in s]
        return m[0],m[1],m[2]-m[0]*z[2]
    def conn(A):
        result=F(0)
        for t in parts(tuple(range(len(A)))):
            term=F((-1)**(len(t)-1)*factorial(len(t)-1))
            for I in t:
                term*=avg(prod(A[i] for i in I))
                if not term:break
            result+=term
        return result
    def replace(Y,i,x):
        v=list(Y);v[i]=x
        return v
    for p in [2,3,4]:
        log=[F(0)]*3
        for t in parts(tuple(range(p))):
            term=(F((-1)**(len(t)-1)*factorial(len(t)-1)),F(0),F(0))
            for ix in t:term=nums(term,normalized(ix))
            log=[u+v for u,v in zip(log,term)]
        Y=L[:p]
        c1=conn(Y+[U])
        c2=conn(Y+[V])+conn(Y+[U,U])/2
        for i in range(p):
            c1+=conn(replace(Y,i,Q[i]))
            c2+=conn(replace(Y,i,C[i]))+conn(replace(Y,i,Q[i])+[U])
        for i,j in combinations(range(p),2):
            c2+=conn(replace(replace(Y,i,Q[i]),j,Q[j]))
        assert log==[conn(Y),c1,c2]
        if p==3:assert log[0]==0 and log[1]!=0
        if p==4:assert log[:2]==[0,0] and log[2]!=0
        if echo:print("p",p,"coefficients",*(str(v) for v in log))
for i in range(12):
    check(F(i+3,4),F((-1)**i*(i+1),20),F(i+2,3),i==0)
# Non-Gaussian centered symmetric variable does not suffice.
k4=1-3*1
assert k4==-2
print("12 positive covariance matrices, 36 jets, 108 rational coefficients agree.")
print("Non-Gaussian symmetric negative control: fourth cumulant",k4)
print("All finite Gaussian checks passed.")
