"""Rational tests of D: independent finite constructions without using project modules."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from math import factorial,prod
from collections import Counter

def parts(xs):
    if not xs:
        yield ()
        return
    a=xs[0]
    for split in parts(xs[1:]):
        yield ((a,),)+split
        for i in range(len(split)):
            yield split[:i]+((a,)+split[i],)+split[i+1:]

def cumulant(variables,moment):
    return sum((-1)**(len(p)-1)*factorial(len(p)-1)*prod(moment(tuple(sorted(b))) for b in p) for p in parts(tuple(variables)))

def check_response(n):
    D=range(2,n//2+1)
    w=[]
    for x in product(range(2),repeat=n):
        if any(x[j]*x[j-1] for j in range(n)): continue
        cnt=[sum(x)]+[sum(x[j]*x[(j+h)%n] for j in range(n)) for h in D]
        ww=prod((k+2)**a for k,a in enumerate(cnt))
        w.append((ww,x,cnt))
    z=sum(v for v,_,_ in w)
    @lru_cache(None)
    def m(b):return F(sum(v*prod(x[i] for i in b) for v,x,_ in w),z)
    @lru_cache(None)
    def c(b):return cumulant(b,m)
    def ker(*r):
        s=[(i-r[0])%n for i in r]
        return c(tuple(sorted(s)))
    a2=[ker(0,i) for i in range(n)]
    chi=sum(a2)
    def cov(i,j):
        return F(sum(v*p[i]*p[j] for v,_,p in w),z)-F(sum(v*p[i] for v,_,p in w)*sum(v*p[j] for v,_,p in w),z*z)
    assert cov(0,0)==n*chi
    B3={h:sum(ker(0,h,y) for y in range(n)) for h in D}
    for h,l in product(D,D):
        j4=sum(ker(0,h,y,y+l) for y in range(n))
        contraction=sum(a2[y]*a2[(y+l-h)%n]+a2[(y+l)%n]*a2[(y-h)%n] for y in range(n))
        actual=(cov(h-1,l-1)-cov(0,l-1)*cov(0,h-1)/cov(0,0))/n
        rhs=j4+contraction-B3[h]*B3[l]/chi
        assert rhs==actual,(n,h,l,actual,rhs)
    print("D8–D9", n, "cyclic sites,", len(w),"states,",len(D)**2, "matrix entries")

for n in (7,9,11,13):check_response(n)

closed=0
for k in range(1,17):
    for n in range(1,20):
        for j in range(1,13):
            w=F(k,20)
            chi=F(n,21)
            B=F(j,25)
            C=F(k+j,n)
            theta=w/(1-chi*w)
            assert theta*B*C-((1+chi*theta)**2*B*C)/(chi*(1+chi*theta))==-B*C/chi
            H=chi**2*theta
            assert H**2+2*chi*H==(1/(1/chi-w))**2-chi**2
            closed+=1
print("D21–D25 rational bridge and square cancellations:",closed)

# Test product cumulants on a nonindependent finite law, including repeated factors.
atoms=[(3,(1,2,-1,1,0,3)),(2,(-1,3,1,1,4,2)),(5,(1,0,5,-2,-1,0)),(7,(3,1,2,-2,2,-3))]
@lru_cache(None)
def mom(idx):
    return F(sum(w*prod(x[t] for t in idx) for w,x in atoms),17)
@lru_cache(None)
def cum(idx):
    return cumulant(idx,mom)
def linked(P,Q):
    sets=P+Q
    s={0}
    while True:
        t=set(s)
        for block in sets:
            if s.intersection(block):t.update(block)
        if s==t:return len(s)==sum(map(len,P))
        s=t
cases=0
for n in [4,5,6]:
    parts_n=list(parts(tuple(range(n))))
    for P in parts_n:
        if max(map(len,P))>2:continue
        for offset in range(3):
            nums=tuple((2*i+offset)%6 for i in range(n))
            def group_mom(gs):return mom(tuple(sorted(nums[b] for i in gs for b in P[i])))
            left=cumulant(tuple(range(len(P))),group_mom)
            right=sum(prod(cum(tuple(sorted(nums[i] for i in q))) for q in Q) for Q in parts_n if linked(P,Q))
            assert left==right
            cases+=1
print("D36 connected product partitions:",cases)

# D34 factorization for the last operator.  Small rational matrices.
def add(a,b,f=1):return [[u+f*v for u,v in zip(A,B)] for A,B in zip(a,b)]
def mul(a,b):return [[sum(u*v for u,v in zip(A,B)) for B in zip(*b)] for A in a]
I=[[1,0],[0,1]]
for j in range(10,210):
    e=F(1,j)
    P=[[e,e],[1,e]]
    A=add(I,P);T=add(I,P,-1)
    B=mul(P,P)
    assert mul(A,T)==add(I,B,-1)==mul(T,A)
    assert max(sum(abs(x) for x in row) for row in B)<=4*e
print("D34 200 rational two-block tests OK")

# D53--D67. Empty-boundary CONTINUUM models on a union of short
# intervals [2i,2i+l_i). HC length 1. Every pair of points in different
# intervals has exactly the same weight for a fixed separation of indices:
# on ||h|-2k|<1/3 its Boltzmann factor is b_k. Everywhere else outside
# the hard core take it to be 1. Integrals over one interval give its
# actual length, also when two missing variables land in the same cell.
from itertools import combinations
D_edges=((0,2),(0,3),(1,2),(1,3))
bits=list(product((0,1),repeat=4))
sgn=[(-1)**sum(t) for t in bits]
def bit_sums(edgefun):
    return sum(sign*prod(edgefun(i,a[h],a[k]) for i,(h,k) in enumerate(D_edges))
                for sign,a in zip(sgn,bits))
def mask(state,a,b):
    if state==0:return 1
    if state==1:return int(not (a and b))
    return int(a==b==0)
for tag in product(range(3),repeat=4):
    H=bit_sums(lambda i,a,b:mask(tag[i],a,b))
    assert abs(H)<=1
    if H:assert (tag[0] and tag[3]) or (tag[1] and tag[2])
print('D64 all 81 binary constraint graphs on two pairs')

def pair_scores(B,z,seed):
    n=len(B);ids=range(n);one=F(1)
    assert B[0]==0
    length=[F(2+(3*i+seed)%6,42) for i in ids]
    assert max(length)<F(1,3)
    r=[min(one,b) for b in B]
    q=[1/max(one,b) for b in B]
    u=[p*d for p,d in zip(r,q)]
    J=[1-a for a in u]
    @lru_cache(None)
    def f(i,j):
        return F((3*i*j+seed+(i+j)*(seed+1))%17-8,7)
    def a(i):return F((9*i+seed*2)%11-5,3)
    # State weights by direct ordered position integration (no factorial).
    states={}
    for s in range(n+1):
        for sub in combinations(ids,s):
            wt=prod((z*length[i] for i in sub),start=one)
            wt*=prod(B[abs(i-j)] for i,j in combinations(sub,2))
            if wt: states[frozenset(sub)]=wt
    Z=sum(states.values())
    @lru_cache(None)
    def ext(k,i,W):
        return prod(((r,q,u)[k][abs(i-j)] for j in W),start=one)
    def EV(W,ss):
        return prod(ext(k,i,W) for k,i in ss)
    @lru_cache(None)
    def E(ss):
        return sum(c*EV(W,ss) for W,c in states.items())/Z
    def expmix(t):return E(tuple(sorted(t)))
    # Directly square the random sum by the subsets of actual particles.
    terms=[F(0)]*3
    eZ=eZS=eS=eS2=F(0)
    g=[F((i*7+3*seed)%19-9,4) for i in ids]
    eY=eYS=eYY=eYG=eG=eGG=F(0)
    for W,wt in states.items():
        mass=wt/Z
        S=sum(f(i,j) for i,j in combinations(sorted(W),2))-sum(map(a,W))
        eS+=mass*S;eS2+=mass*S*S
        G=sum(g[i] for i in W)
        Y=sum(g[i]*ext(1,i,W-{i}) for i in W)/z-sum(g[i]*length[i]*ext(0,i,W) for i in ids)
        eY+=mass*Y;eYS+=mass*Y*S;eYY+=mass*Y*Y
        eYG+=mass*Y*G;eG+=mass*G;eGG+=mass*G*G
        d={}
        d[frozenset()]=sum(f(i,j)*length[i]*length[j]*r[abs(i-j)]*
            ext(0,i,W)*ext(0,j,W) for i,j in product(ids,repeat=2))/2
        for i in W:
            R=W-{i}
            d[frozenset([i])]=-sum(f(i,j)*length[j]*r[abs(i-j)]*
                ext(1,i,R)*ext(0,j,R) for j in ids)/z
        for i,j in combinations(sorted(W),2):
            R=W-{i,j}
            d[frozenset([i,j])]=f(i,j)*q[abs(i-j)]*ext(1,i,R)*ext(1,j,R)/z**2
        V=sum(d.values())
        eZ+=mass*V;eZS+=mass*V*S
        for A,t in d.items():
            for BB,vv in d.items():terms[len(A & BB)]+=mass*t*vv
    assert eZ==0
    I=I0=I1=I2=prodZS=F(0);lower=one
    for i,j in product(ids,repeat=2):
        d=abs(i-j)
        if r[d]==0:continue
        b=f(i,j)**2*length[i]*length[j]
        I+=r[d]*b
        empty=expmix([(0,i),(0,j)])
        lower=min(lower,empty)
        prodZS+=r[d]*b*empty/2
        I2+=u[d]*b*expmix([(2,i),(2,j)])/(2*z*z)
        for k in ids:
            h=abs(i-k);e=abs(j-k)
            if r[h]==0:continue
            H=1-(q[d]+q[h])*r[e]+q[d]*q[h]*u[e]
            assert abs(H)<=J[d]*J[h]+J[e]
            I1+=(f(i,j)*f(i,k)*length[i]*length[j]*length[k]*r[d]*r[h]*
                expmix([(2,i),(0,j),(0,k)])*H/z)
        for k,l in product(ids,repeat=2):
            e=abs(k-l)
            if r[e]==0:continue
            inds=(i,j,k,l)
            c=tuple(abs(inds[m]-inds[nn]) for m,nn in D_edges)
            H=bit_sums(lambda t,a,b: (one,r[c[t]],u[c[t]])[a+b])
            assert abs(H)<=J[c[0]]*J[c[3]]+J[c[1]]*J[c[2]]
            I0+=(f(i,j)*f(k,l)*prod(length[t] for t in inds)*r[d]*r[e]*
                 expmix([(0,t) for t in inds])*H/4)
    assert [I0,I1,I2]==terms and eZS==prodZS
    # Use the tighter row integral and exact mean vacancy on this
    # domain. These only strengthen the estimate used for (D54).
    L=max(sum(length[j]*J[abs(i-j)] for j in ids) for i in ids)
    C=L*L/2+2*L/z+one/(2*z*z)
    assert abs(I0)<=I*L*L/2 and abs(I1)<=I*2*L/z and I2<=I/(2*z*z)
    assert eS2-eS**2>=lower**2*I/(4*C)>0
    assert eY==0
    rates=[expmix([(0,i)]) for i in ids]
    avg=[sum(wt*ext(0,i,W)*sum(f(i,j) for j in W) for W,wt in states.items())/Z/rates[i] for i in ids]
    U=sum(length[i]*g[i]**2*expmix([(2,i)]) for i in ids)/z
    V=sum(length[i]*length[j]*g[i]*g[j]*(1-2*r[abs(i-j)]+u[abs(i-j)])*
          expmix([(0,i),(0,j)]) for i,j in product(ids,repeat=2))
    assert eYY==U+V
    assert eYS==sum(length[i]*g[i]*rates[i]*(avg[i]-a(i)) for i in ids)
    assert eYG==sum(length[i]*g[i]**2*rates[i] for i in ids)
    X=sum(length[i]*g[i]**2 for i in ids)
    A=sum(length[i]*(a(i)-avg[i])**2 for i in ids)
    assert eYY<=(1/z+L)*X
    assert eGG-eG**2>=min(rates)**2*X/(1/z+L)
    assert eS2-eS**2>=min(rates)**2*A/(1/z+L)
    return len(states),tuple(int(x!=0) for x in terms)

nc=ns=0;overlap=[0]*3
for factors in [(0,1,1,1),(0,F(1,2),F(3,2),0),(0,F(7,4),0,F(2,3),F(5,4)),
                (0,F(11,5),F(1,7),F(3,4),F(5,6),F(5,2))]:
    for j,z in enumerate([F(1,3),F(1),F(7,4)]):
        size,ov=pair_scores(tuple(map(F,factors)),z,nc+1)
        nc+=1;ns+=size
        for i in range(3):overlap[i]+=ov[i]
assert min(overlap)>0
print('D54, D58-D66, D68-D71 exact continuum cases, states, nonzero overlap counts:',nc,ns,overlap)
print("Finite algebra checks only. No assertion of infinite-dimensional invertibility.")
