"""Independent finite checks for note Z. Python 3.11+, standard library."""
from fractions import Fraction as Q
from math import isqrt, pi, sin, cos, sqrt
from itertools import product

def atan_bounds(x):
    s = sum((-1)**j * x**(2*j+1)/(2*j+1) for j in range(18))
    return s, s+x**37/37

a,b=atan_bounds(Q(1,5))
c,d=atan_bounds(Q(1,239))
lo_pi,hi_pi=16*a-4*d,16*b-4*c
assert Q('3.141592653589793238462')<lo_pi<hi_pi<Q('3.141592653589793238463')
def cube_down(n):
    if not n:
        return 0
    x=1<<((n.bit_length()+2)//3)
    while True:
        t=(2*x+n//x**2)//3
        if t>=x:
            assert x**3<=n<(x+1)**3
            return x
        x=t

# m=r/3.  Integral in Z10.  y=i/N, y^(r+2)/(1+y^6)^(1+r/3)
# = i^(r+2)*N^(4+r) / (N^6+i^6)^(1+r/3).
# Enclose each value using integer cube roots. Convention 0^0=1.
N=2**18
U=2**50
def moment(r,twice=0):
    n=N**6
    sl=sh=0
    for i in range(N):
        a=cube_down(((n+i**6)**(3+r))*U**3)
        b=cube_down(((n+(i+1)**6)**(3+r))*U**3)+1
        sl+= ((i**(r+2)*N**(4+r))*U**2)//b
        sh+= (((i+1)**(r+2)*N**(4+r))*U**2+a-1)//a
    t=r+twice
    j=cube_down(2**(3*50+t))
    return Q(12*j*sl,N*U**2)/hi_pi,Q(12*(j+1)*sh,N*U**2)/lo_pi
ranges=[]
for r,k,lower,upper in [(4,0,'.5797','.5799'),(2,0,'.7131','.7133'),(-2,0,'2.3190','2.3194'),(8,4,'1.12','1.13')]:
    x,y=moment(r,k)
    assert Q(lower)<x<=y<Q(upper)
    ranges.append((Q(lower),Q(upper)))
    print("Z10 r/3 =",r,"/3  extra 2^(",k,"/3)  approx interval", f"{float(x):.10f}",f"{float(y):.10f}")

m,A,B=ranges[:3]
T=Q('0.7613'),Q('0.7616')
assert T[0]**2<m[0] and T[1]**2>m[1]
assert B[0]>A[1]/T[0]**2
assert (1+m[0]*T[0])**2>Q('1.13')**3
for t,a,b in product(T,A,B):
    assert a<t and b*t>1
    # derivative of P Q at 1
    assert (a-t)*b + a*(b-1/t)>0
    for w in (Q('0.74'),Q('0.77')):
        y=(w*a+(1-w)*t)*(w*b+(1-w)/t)
        assert (y-Q(3,2))*(w-Q('.75'))>0
print("Z21 certified bracket 0.74 < w < 0.77 at all interval corners")

# Check derivative signs on the angular inequality and the scalar touch numerically.
for j in range(1,2501):
    z=pi*j/2501
    assert z*z*cos(z)-2*z*sin(z)+2*(1-cos(z))<0
def H(x):
    return sin(pi*x)**2/(pi*pi*x) if x else 0.
for i in range(220,271):
    x=i/1000.
    lam=(sin(2*pi*x)/pi-H(x))/x
    assert 0<lam<1
    for j in range(1001):
        if i!=j:
            y=j/1000.
            assert H(x)-lam*x>H(y)-lam*y
print("Z63–Z64 derivative and 51000 strict discrete comparisons OK")

# Exact identity on coefficients for the Rudin-Shapiro pair.
p=q=[1]
for j in range(11):
    n=len(p)
    assert sum(e*e for e in p+q)==2*n
    for d in range(1,n):
        assert sum(p[i]*p[i-d]+q[i]*q[i-d] for i in range(d,n))==0
    p,q=p+q,p+[-e for e in q]
print("Z30 all integer autocorrelations checked through N=1024")

# D functions with matched averages and forcing. Dq(0)=Dp(0)=1 by construction.
for n in [10,50,200]:
    share=Q(1,n**3)
    c1=Q(1,n**2)
    c2=(1-share)/(1-share/c1)
    def Dp(t):
        return share/(c1-t)+(1-share)/(c2-t)
    def g(t):
        return 1-1/Dp(t)
    for j in range(128):
        t=Q(j,128)*c1
        assert Dp(t)-Dp(0)==1/(1-g(t))-1
    assert g(0)==0 and 0<g(Q(127,128)*c1)<1
print("Z52 exactly matched 384 rational responses in auxiliary examples")


# Exact interval certificate for the tilted quartic. Uses only Z10 bounds.
class I:
    def __init__(self, x, y=None):
        if isinstance(x,I):
            self.l,self.h=x.l,x.h
        else:
            self.l=Q(x)
            self.h=self.l if y is None else Q(y)
        assert self.l<=self.h
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,other):
        o=I(other)
        return I(self.l+o.l,self.h+o.h)
    __radd__=__add__
    def __sub__(self,other):return self+(-I(other))
    def __rsub__(self,other):return I(other)+(-self)
    def __mul__(self,other):
        o=I(other)
        f=[a*b for a in [self.l,self.h] for b in [o.l,o.h]]
        return I(min(f),max(f))
    __rmul__=__mul__
    def inv(self):
        assert self.l*self.h>0
        return I(1/self.h,1/self.l)
    def __truediv__(self,other):return self*I(other).inv()
    def __rtruediv__(self,other):return I(other)*self.inv()
    def __pow__(self,n):
        assert isinstance(n,int) and n>=0 and self.l>=0
        return I(self.l**n,self.h**n)
    def __repr__(self):
        return f'[{float(self.l):.8f}, {float(self.h):.8f}]'
    def check(self,a,b):
        assert Q(a)<self.l and self.h<Q(b),(self,a,b)
def angular(r,p,v,j):
    assert 0<r.l<=r.h<=Q(11,200) and j<=3
    c=v
    s=I(0)
    for i in range(8):
        k=2*i
        if k>=j:
            cc=c
            for l in range(j):
                cc*=k-l
            s+=cc*r**(k-j)
        c*= (k-p)**2/((k+1)*(k+2))
    # For i>=8 ratio of successive differentiated terms is < 1/100.
    return s+I(0,2*c.h*16**j*r.h**(16-j))
def chart(R):
    p=Q(4,3)
    v=I('.5797','.5799')
    v2=I('.7131','.7133')
    q=angular(R,p,v,0)
    M=angular(R,p,v,1)/p
    Mp=angular(R,p,v,2)/p
    Mpp=angular(R,p,v,3)/p
    N=q-R*M
    Np=M/3-R*Mp
    B=3*Mp
    Bp=3*Mpp
    A=angular(R,Q(2,3),v2,0)
    Ap=angular(R,Q(2,3),v2,1)
    Y=I('.8727')-Q('.275')*R+I('-.001','.001')
    def C(y):return y**4-2*M*y**3+2*R*y-q
    Cy=4*Y**3-6*M*Y**2+2*R
    assert Cy.l>0 and C(I(Y.l)).h<0<C(I(Y.h)).l, (Cy, C(I(Y.l)), C(I(Y.h)))
    Yp=(2*Mp*Y**3-2*Y+p*M)/Cy
    a=(Y**3-R)/(Y-M)
    ap=(3*Y**2*Yp-1-a*(Yp-Mp))/(Y-M)
    b=1/N
    drive=R-a*M
    Eprime=1+R*Np/N-a*Mp+drive*Np/(2*N)
    def P(w):return w*(A-Y**2)+Y**2
    def Qw(w):return w*(B-1/Y**2)+1/Y**2
    def crit(w):return (w*A+(1-w)*Y**2)*(w*B+(1-w)/Y**2)-Q(3,2)
    W=I('.73','.78')
    cp=(A-Y**2)*Qw(W)+P(W)*(B-1/Y**2)
    assert cp.l>0 and crit(I(W.l)).h<0<crit(I(W.h)).l,(cp,crit(I(W.l)),crit(I(W.h)))

    pr=W*Ap+(1-W)*2*Y*Yp
    qr=W*Bp-(1-W)*2*Yp/Y**3
    Wp=-(pr*Qw(W)+P(W)*qr)/cp
    diff=a-P(W)
    slope=ap-pr-(A-Y**2)*Wp
    mean=W*(M-Y)+Y
    return dict(Cy=Cy,Cw=cp,Y=Y,W=W,Mp=Mp,a=a,b=b,N=N,drive=drive,Eprime=Eprime,M=M,mean=mean,P=P(W),diff=diff,slope=slope)
def tilted():
    u0=Q('.03')
    u1=Q('.055')
    x=chart(I(u0))
    y=chart(I(u1))
    print('tilted quartic endpoint gaps:', x['diff'],y['diff'])
    x["diff"].check(".003",".02")
    y["diff"].check("-.02","-.005")
    t=25
    charts=[chart(I(u0+(u1-u0)*j/t,u0+(u1-u0)*(j+1)/t)) for j in range(t)]
    S={k:I(min(c[k].l for c in charts),max(c[k].h for c in charts)) for k in x}
    for key,lo,hi in [("Cy","2.43","2.56"),("Cw",".62",".66"),("Y",".856",".866"),
        ("a",".70",".74"),("b","1.72","1.73"),("N",".578",".581"),("drive",".012",".026"),
        ("Eprime",".42",".46"),("M",".023",".043"),("Mp","0",".79"),("P",".71",".73"),
        ("mean",".20",".27"),("slope","-1.01","-.85")]:
        S[key].check(lo,hi)
    print("tilted quartic", t, "rational cells covering [3/100,11/200]",S)
tilted()



# Z83, Z84. A rational finite law and an exact reciprocal-moment comparison.
for i in range(1,101):
    vals=(Q(3,i+5),Q(5,i+3),Q(11,2*i+1))
    weights=(Q(1,5),Q(1,2),Q(3,10))
    m,u,v=[sum(w*x**k for w,x in zip(weights,vals)) for k in (1,2,3)]
    tw=[w*x/m for w,x in zip(weights,vals)]
    assert sum(tw)==1
    a=sum(w*x for w,x in zip(tw,vals))
    variance=sum(w*(x-a)**2 for w,x in zip(tw,vals))
    assert variance/a**2==m*v/u**2-1>0
    assert v>(u/(m*m))**2*m**3   # Y is the constant m
print('Z83-84 exact variance identities for 100 rational laws')

# Z89. All sign strings through N=8. Measure the change on flipping a single bit
# and the mean; this tests count factors, not high probability estimates.
def square_coefs(w):
    n=len(w)
    c=list(w[::-1])+[0]+list(w)
    return [sum(c[i]*c[j-i] for i in range(min(j,2*n)+1) if j-i<=2*n)
            for j in range(4*n+1)]  # 4 n^2 times true coefficient
for n in range(1,9):
    perms={w:square_coefs(w) for w in product((-1,1),repeat=n)}
    for w,c in perms.items():
        assert c[2*n]==2*n and c==c[::-1]
        for i in range(n):
            d=perms[w[:i]+(-w[i],)+w[i+1:]]
            assert max(abs(x-y) for x,y in zip(c,d))<=8
    for k in range(1,2*n+1):
        assert sum(c[k+2*n] for c in perms.values())==(1<<n)*int(k%2==0)
print('Z89 integer Fourier and sign-flip formulas for all 510 sign strings up to N=8')

# Z97, Z99, Z103. Triangular derivative and the hard-rod Maxwell slope.
from math import log
def f0(r):
    return 1+r*log(r/(1-r))-r
def f1(r):
    return log(r/(1-r))+r/(1-r)
def f2(r):
    return 1/(r*(1-r)**2)
def tangent(k):
    l=.08
    h=.66
    t=-3
    for i in range(20):
        def avg(x):
            return f0(x)-k*x**2/2-t*x
        dl=f1(l)-k*l-t
        dh=f1(h)-k*h-t
        dt=(avg(h)-avg(l))/(h-l)
        l+=(dt-dl)/(f2(l)-k)
        h+=(dt-dh)/(f2(h)-k)
        t+=dt
    assert 0<l<1/3<h<1 and min(f2(l),f2(h))>k
    assert max(abs(f1(x)-k*x-t) for x in (l,h))<1e-11
    assert abs(avg(h)-avg(l))<1e-11
    return l,h,t
for i in range(-8,9):
    k=8+i*.01
    l,h,t=tangent(k)
    diff=(tangent(k+1e-5)[2]-tangent(k-1e-5)[2])/2e-5
    assert abs(diff+(l+h)/2)<1e-8
print('Z103 numerical equal-slope checks at 17 lambda values near eight')
for m in range(3,40):
    # For zero soft potential theta=d/(1-d), B=d.  Leading quadratic coefficient.
    d=Q(1,3)
    def ratio(n):
        first=1/d+n/(d*(1-d))
        second=-1/d**2-n*(1-2*d)/(d**2*(1-d)**2)
        return first-d*(second+first**2)
    assert ratio(m+2)-2*ratio(m+1)+ratio(m)==-2*d/(d*(1-d))**2
print('Z97 quadratic leading term checked in the free hard-rod case')


# Exact checks for the two contact functionals (Z118)-(Z119).
# In the Tonks gas the jump is d*(d/(1-d))**m.
# Differentiate formal power series by 3rd order truncated multiplication,
# with an independent rational recurrence for the principal term.
def mul3(x,y):
    return [sum(x[i]*y[n-i] for i in range(n+1)) for n in range(4)]
ncontact=0
for d in (Q(1,9),Q(1,5),Q(1,3),Q(4,7),Q(5,6)):
    th=[d/(1-d)]+[1/(1-d)**(i+1) for i in range(1,4)]
    H=[d,Q(1),Q(0),Q(0)]
    L=[];T=[]
    for m in range(30):
        L.append(6*H[3]/H[0])
        T.append((H[1]-2*d*H[2])/H[0])
        H=mul3(H,th)
    x=1/(d*(1-d))
    for k in range(27):
        assert L[k+3]-3*L[k+2]+3*L[k+1]-L[k]==6*x**3
        assert T[k+2]-2*T[k+1]+T[k]==-2*d*x*x
        ncontact+=1
print('Z118-119 two contact jump polynomials, exact finite differences:',ncontact)
# Limiting variance of the mixed pair: the triangular box identity for
# stationary Bernoulli lattice processes with a random density. Lattice
# diagonal d(1-d) replaces continuum diagonal d, so keep it explicit.
nv=0
for p in [Q(1,7),Q(1,2),Q(5,8)]:
    for q in [Q(1,9),Q(2,5),Q(9,10)]:
        for w in [Q(1,8),Q(1,3),Q(4,5)]:
            d=w*p+(1-w)*q
            M=w*p*p+(1-w)*q*q
            for N in [1,2,3,7,32,256]:
                theory=(w*p*(1-p)+(1-w)*q*(1-q))/N+w*(1-w)*(p-q)**2
                triangular=d*(1-d)/N+Q(2,N**2)*sum((N-j)*(M-d*d) for j in range(1,N))
                assert triangular==theory
                nv+=1
print('Z116 triangular counting check with the lattice diagonal:',nv)
nc=0
for k in range(1,17):
    v=Q(1,4**k)
    for a in (-Q(1,3),-Q(1,9),Q(0),Q(2,9),Q(1,3)):
        for n in (k,k+1,2*k+11):
            assert min(range(1,n+1),key=lambda i:abs(v*(1+a)-Q(1,4**i)))==k
            nc+=1
print('Z117 nearest positive values with relative errors up to 1/3:',nc)

# Z130.  Keep a prefix of the even step function. At one partially
# kept cell test both sides of the cutoff against the closed formula.
nprefix=0
for M in (1,2,3):
    for digits in product((-1,0,1,2), repeat=4):
        widths=(Q(2,3),Q(9,7),Q(4,5),Q(11,4))
        y=[Q(d*M,2) for d in digits]
        avail=Q(2*M)
        kept=[]
        for h,v in zip(widths,y):
            take=h if not v else min(h,avail/(2*abs(v)))
            kept.append(take)
            avail-=2*abs(v)*take
        for i,h in enumerate(widths):
            for end in (Q(0),h/3,kept[i],(h+kept[i])/2,h):
                inc=widths[:i]+(end,)
                err=sum(2*abs(a)*max(Q(0),t-x) for a,t,x in zip(y,inc,kept))
                mass=sum(2*abs(a)*t for a,t in zip(y,inc))
                assert err==max(0,mass-2*M)
                nprefix+=1
print('Z130 rational prefix identities:',nprefix)
# Z133-139. A compact discrete spatial profile with the prescribed main
# heights and nonzero tails. This checks triangle and floor bounds, not
# the construction of the smooth Fourier cutoff.
namp=0
for N in range(1,9):
    for signs in product((-1,1),repeat=N):
        # c1=1; main term 4. A sum of tail bounds below 2.
        loc={i:signs[abs(i)-1] for i in range(-N,N+1) if i}
        def value(k):return Q(4) if k==0 else Q(1,3**abs(k))
        for i in range(1,N+1):
            height=sum(Q(e,2*N)*value(i-k) for k,e in loc.items())
            assert abs(height)>=Q(1,N)
            namp+=1
print('Z133-134 signed finite translation inequalities:',namp)
nbudget=0
for C_B in (1,4,17,315):
    for C_L in (1,2,23,146):
        for l in (Q(1,7),Q(2,3),Q(1)):
            c1=Q(1,8)
            Gamma=64*(C_L+5+Q(C_B,4))/(l*c1)
            for N in (1,7,64,131071):
                for i in (1,8,21,47,101,503):
                    tau=Q(1,2**i)
                    exact=Gamma*c1/(32*N*tau)
                    if exact<2:continue
                    R=int(exact)
                    assert Gamma*c1/(N*R)>=32*tau
                    mass=N*R*l*tau
                    assert mass>=Gamma*c1*l/64
                    mass-=Q(C_B,4)  # deleted set in (Z135)
                    assert mass>C_L+4
                    mass-=2         # local-in-measure errors
                    assert mass>C_L+2
                    mass-=C_L       # subtract low tail in (Z139)
                    assert 3*mass>6 and Q(28,3)>8
                    nbudget+=1
print('Z135-139 rational scale, rounding, deletion and separation checks:',nbudget)

# Z144-Z145. Pair rectangular cells with their reflected partners, then
# check L1 loss and caps after each complete shell, in several dimensions.
nclip=0; ngate=0
for d in (1,2,3):
    for M in (1,5,8):
        for budget in (Q(3,17),Q(1),Q(9,4),Q(11)):
            rem=budget
            err=Q(0);total=Q(0)
            for j in range(4):
                R=2**j; cap=Q(M,(2*R)**d)
                for box in product(range(-R,R),repeat=d):
                    if box[0]<0:continue
                    if j and all(-R//2<=k<R//2 for k in box):continue
                    raw=Q((sum((i+3)*a for i,a in enumerate(box)))%13-6,17)
                    r=[Q(0),Q(1,32),Q(1,8),Q(1,2),Q(1)][sum(box)%5]
                    v=min(1,7*r)*min(cap,max(-cap,raw))
                    if not r:assert v==0
                    used=min(rem,2*abs(v))
                    z=used/2*(1 if v>0 else -1)
                    assert abs(z)<=abs(v)<=cap and z*v>=0
                    rem-=used
                    total+=2*abs(v)
                    err+=2*abs(v-z)
                    nclip+=1
                    if nclip%11==0:
                        for truth in [cap,-cap,Q(0),cap/3]:
                            assert abs(z-truth)<=max(abs(v-truth),abs(truth))
                            ngate+=1
                assert err==max(0,total-budget)
print('Z144-149 reflection-pair checks and absolute-error contractions:',nclip,ngate)
# Z150. On a finite torus use translations uniformly and a proper subset
# of observed first endpoints. The second endpoint is NOT restricted.
npairs=0
for shape in ((7,),(4,5),(3,3,3)):
    grid=list(product(*(range(p) for p in shape)))
    V=len(grid)
    window={x for x in grid if (sum(x)+x[0])%5 in (0,1)}
    def addt(x,t):return tuple((a+b)%p for a,b,p in zip(x,t,shape))
    def subt(x,y):return tuple((a-b)%p for a,b,p in zip(x,y,shape))
    def loss(h):return sum((min(i,p-i)+1)**2 for i,p in zip(h,shape))
    for seed in range(15):
        sites={x for x in grid if sum((j+1)*(u+1)**2 for j,u in enumerate(x))%7<=1+seed%5}
        vals=sum(loss(subt(x,y)) for t in grid for x in sites for y in sites
                 if x!=y and addt(x,t) in window)
        left=Q(vals,2*len(window)*V)
        right=sum(Q(sum(addt(x,h) in sites for x in sites)*loss(h),2*V)
                  for h in grid if any(h))
        assert left==right
        npairs+=1
print('Z150 translated first-endpoint restrictions, 1D/2D/3D finite tori:',npairs)

# Z146a. Discrete translations in disjoint unit intervals. Compute the
# probability of a retained edge by integrating unused sites, not by a
# union bound. The scaled counting measure of the offset set is <= 1.
nret=0; nmatch=0; nzero=0
nodes=(0,4,9,13,20,29)
for res in (4,8,12):
    for off in ({4*res,-4*res,9*res,-9*res},
                {s*(4*res+k) for s in (-1,1) for k in range(res//2)},
                {s*(b*res+1) for s in (-1,1) for b in (4,5)}):
        assert len(off)<=res and off=={-x for x in off}
        for i in nodes:
            for j in nodes:
                if i>=j:continue
                for x,y in product(range(res),repeat=2):
                    a=i*res+x;b=j*res+y
                    if b-a not in off:continue
                    prob=Q(1,8)
                    for u in nodes:
                        if u in (i,j):continue
                        prob*=sum(Q(7,8)**(int(u*res+k-a in off)+int(u*res+k-b in off))
                                  for k in range(res))/res
                    assert Q(3,32)<=prob<=Q(1,8)
                    nret+=1
# All graphs obtained by proposals on six specified possible edges.
# Average over all sign configurations for each one. Check conditional
# two-point changes, zero marginal drift and the signed-energy factor.
edges=[(0,1),(0,3),(1,3),(1,2),(2,4),(0,4)]
values=[2,-5,7,0,-3,-1]
for mask in product(range(2),repeat=len(edges)):
    deg=[sum(mask[k] for k,p in enumerate(edges) if a in p) for a in range(5)]
    kept=[k for k,(i,j) in enumerate(edges) if mask[k] and deg[i]==deg[j]==1]
    for alpha in (Q(1,2),Q(2,17)):
        mass=Q(0);energy=Q(0);means=[Q(0)]*5
        pairs={(i,j):Q(0) for i in range(5) for j in range(i+1,5)}
        inc={p:Q(0) for p in pairs}
        for k in kept:
            inc[edges[k]]=alpha*((values[k]>0)-(values[k]<0))/4
        for s in product((-1,1),repeat=5):
            pr=Q(1,32)
            for k in kept:
                i,j=edges[k]
                pr*=1+4*inc[i,j]*s[i]*s[j]
            assert pr>=0
            mass+=pr
            for i in range(5):means[i]+=pr*s[i]
            for i,j in pairs:
                if s[i]==s[j]==1:pairs[i,j]+=pr
            energy+=pr*sum(v for (i,j),v in zip(edges,values) if s[i]==s[j]==1)
        assert mass==1 and not any(means)
        for p in pairs:
            assert pairs[p]-Q(1,4)==inc[p]
            if not inc[p]:nzero+=1
        assert energy-Q(sum(values),4)==alpha*sum(abs(values[k]) for k in kept)/4
        nmatch+=1
print("Z146a-b retained endpoints, signed laws, unchanged pair marginals:",nret,nmatch,nzero)

# Z154-Z155. Labelled constant-count samples in a box made of AP equal
# cells. A piecewise constant gate is used as an exactly integrable
# test of the normalizations. Cross-block trials use independent copies.
from math import factorial, prod
nlayers=0;nmarg=0
for AP in (4,5,6):
    for n in range(1,5):
        for unit in (Q(1),Q(1,2),Q(2)):
            a=AP*unit
            gate=lambda i,j: (Q(0),Q(1,3),Q(2,3),Q(1),Q(3,5),Q(1,2))[abs(i-j)]
            def wt(xs):return prod((gate(x,y) for i,x in enumerate(xs) for y in xs[i+1:]),start=Q(1))
            rows=[(xs,wt(xs)) for xs in product(range(AP),repeat=n)]
            Z=unit**n*sum(v for xs,v in rows)
            assert Z>0
            c0=Q(9,10)*Z
            d1=n*a**(n-1)/c0
            d2=n*(n-1)*a**(n-2)/c0 if n>=2 else Q(0)
            h1=[Q(0)]*AP;h2=[[Q(0)]*AP for i in range(AP)]
            for xs,w in rows:
                # Poisson density ratio after cancelling exp(V) on both sides.
                assert factorial(n)*w/Z<=factorial(n)/c0
                prob=w*unit**n/Z
                if not prob:continue
                for j,x in enumerate(xs):
                    h1[x]+=prob/unit
                    for l,y in enumerate(xs):
                        if j!=l:h2[x][y]+=prob/unit**2
            assert unit*sum(h1)==n and unit**2*sum(map(sum,h2))==n*(n-1)
            for i,j in product(range(AP),repeat=2):
                assert h1[i]<=d1 and h1[i]*h1[j]<=d1*d1
                assert h2[i][j]<=d2*gate(i,j)
                nmarg+=1
            nlayers+=1
print("Z154-155 constant-count laws, first and ordered pair density bounds:",nlayers,nmarg)

# Z166-Z177. Continuous unit rods, three non-overlapping soft steps
# at 1, 5/4, 3/2 ending at 7/4. Only consecutive particles interact.
# p = 4 log 2 (ordinary pressure), v = j log 2 on step j.
# All gap probabilities are rational. Compute contributions from the
# endpoint primitives, keeping the coefficient of log 2 separate.
nrods=0
def power2(k):return Q(2)**k
for exps in product((-4,-1,0,1,2,5,9),repeat=3):
    jumps=tuple(exps)+(0,)
    A=Q(0);a_h=Q(0);first=Q(0);sec=Q(0)
    gap=[];abs_mayer=Q(2);mr=Q(0)
    for ii,jj in enumerate(jumps):
        lo=4+ii
        e0=power2(-lo-jj)
        e1=power2(-lo-1-jj) if ii<3 else Q(0)
        gap.append(e0-e1)
        A+=e0-e1
        a_h+=Q(lo,4)*e0-Q(lo+1,4)*e1
        # primitive for integral of -exp(-p h-v) log(exp(-p h-v))
        # with p removed. The constant is 1 and the log(2)
        # coefficient includes the field-free energy of this step.
        first+=e0-e1
        sec+=(lo+jj)*e0-(lo+1+jj)*e1
        boltz=power2(-jj)
        if ii<3:
            abs_mayer+=abs(boltz-1)/2
            mr+=abs(1/boltz-1)*boltz/2
        # The thresholded inverse in (Z171) has coefficient min(j,1).
        assert max(boltz,Q(1,2))==power2(-min(jj,1))
        assert min(jj,1)+max(0,jj-1)==jj
    probs=[p/A for p in gap]
    assert sum(probs)==1 and min(probs)>0 and abs_mayer==2+mr
    signed=sum(w*j for w,j in zip(probs,jumps))
    absolute=sum(w*abs(j) for w,j in zip(probs,jumps))
    assert (absolute+signed)/2==sum(w*max(j,0) for w,j in zip(probs,jumps))
    assert (absolute-signed)/2==sum(w*max(-j,0) for w,j in zip(probs,jumps))
    # (I+1)/rho + log(z) - e/rho = p/rho.
    # Coefficients of 1 and log(2), with the field cancelled.
    assert first/A==1 and sec/A-signed==4*a_h/A
    nrods+=1
print("Z166-177 continuous hard-rod step energies, clipped logarithm and pressure checks:",nrods)

# Z178-Z191. Finite, translation invariant grand canonical gases.
# No anonymous infinities: a forbidden pair is never present. A separate
# sum with its edge removed records the resulting cavity weight.
from itertools import combinations as unordered_edges
bond_laws,site_pairs,inv_trials,unblocked=0,0,0,0
def bond_check(n,activity,edges):
    global bond_laws,site_pairs,inv_trials,unblocked
    length=len(edges)
    def dist(i,j):
        return min((i-j)%n,(j-i)%n)
    def weight(i,j):
        return edges[dist(i,j)-1]
    Z=n1=total=Q(0)
    corr=[Q(0) for _ in range(n)]
    removed=[Q(0) for _ in range(n)]
    for state in range(1<<n):
        pts=[i for i in range(n) if (state>>i)&1]
        wt=activity**len(pts)
        for i,j in unordered_edges(pts,2):
            wt*=weight(i,j)
        Z+=wt
        n1+=wt*len(pts)
        if wt:
            total+=2*wt*sum(abs(1/weight(i,j)-1) for i,j in unordered_edges(pts,2))
        if 0 not in pts:continue
        for j in pts:
            if not j:continue
            corr[j]+=wt
            other=activity**len(pts)
            for t,l in unordered_edges(pts,2):
                if not (t==0 and l==j):
                    other*=weight(t,l)
            removed[j]+=other
    rho=n1/(n*Z)
    a=rho**2
    D=Q(0)
    for j in range(1,n):
        k=corr[j]/Z
        W=weight(0,j)
        raw=removed[j]/Z
        assert k==W*raw
        site_pairs+=1
        if W==0:
            assert not k and raw>0
            unblocked+=1
            continue
        # Any positive local threshold works in the two scalar transforms.
        pk=max(k,a*Q(1,2)**dist(0,j))
        y=raw
        E=y/pk
        floor=min(Q(1),E)/2
        assert k>0 and E>0
        D+=abs(y-k)
        x=(a+y)/(a+k)
        assert max(floor,((a+k)*x-a)/pk)==E
        assert max(floor,(k+(y-k))/pk)==E
        assert max(E-1,0)<=abs(y-k)/pk
        for u in [Q(-5),Q(-1),Q(0),Q(1,2**20),Q(1,2),Q(1),Q(3),Q(2**20)]:
            g=u*y-k
            for t in (Q(0),Q(1,4),Q(3,4),Q(1)):
                # Read out a floored inverse at a perturbed rational input.
                v=t*g+(1-t)*(y-k)
                r1=max(floor,(k+v)/pk)
                assert max(r1/E,E/r1)-1<=abs(v-(y-k))/(pk*floor)
                # Rational relative bound implies a log Lipschitz bound
                # using 1+C(s-1) <= s^C for s,C >= 1.
                xp=max(x*Q(1,2**30),t*u+(1-t)*x)
                r2=max(floor,((a+k)*xp-a)/pk)
                assert max(r2/E,E/r2)-1<=(1+a/(pk*floor))*(max(xp/x,x/xp)-1)
                back=(a+pk*r2)/(a+k)
                assert max(back/x,x/back)<=max(r2/E,E/r2)
                inv_trials+=1
    assert total==D*(Z*n)
    bond_laws+=1
for n0 in [6,7,8,9]:
    for b0 in [Q(0),Q(1,2**25),Q(1),Q(4)]:
        for b1 in [Q(1,4),Q(1),Q(2**6)]:
            for act0 in [Q(1,7),Q(1),Q(3,2)]:
                bond_check(n0,act0,(b0,b1,Q(1,2),Q(2)))
print("Z178-188 finite Gibbs laws, ordered distances, forbidden removals, inverse checks:",bond_laws,site_pairs,unblocked,inv_trials)
def global_measure_metric(x,y,vol):
    e=[abs(c-t) for c,t in zip(x,y)]
    return min(d+sum(w for w,z in zip(vol,e) if z>d) for d in [Q(0)]+e)
nm=0
pts=list(product((Q(-1),Q(0),Q(1,3)),repeat=3))
for vol in [(Q(1,10**7),Q(1000),Q(1)),(Q(1,3),Q(1,2),Q(1,7))]:
    d0={(i,j):global_measure_metric(x,y,vol) for i,x in enumerate(pts) for j,y in enumerate(pts)}
    for i,j,k0 in product(range(len(pts)),repeat=3):
        assert d0[i,k0]<=d0[i,j]+d0[j,k0]
        nm+=1
print("Z189-191 rational triangle checks:",nm)



# Z198a: test the linear algebra for explicit piecewise linear tents.
# This finite model uses K(x)=1+x, J(x,l)=x+2*l+1_{l<x+1}
# on [1,6] x [1,6], with a genuine jump against some point rows.
# Polynomial pieces are integrated symbolically using rational moments.
def tent_moment(c,s,a,b,j):
    val=Q(0)
    for l0,l1,d,e in [(c-s,c,Q(1,1)/s,1-c/s),(c,c+s,-Q(1,1)/s,1+c/s)]:
        l=max(a,l0); r=min(b,l1)
        if r>l:
            val+=d*(r**(j+2)-l**(j+2))/(j+2)+e*(r**(j+1)-l**(j+1))/(j+1)
    return val
def moment_model(terms,x1,x2,j=0):
    return sum(h*tent_moment(c,s,Q(x1),Q(x2),j) for h,c,s in terms)
def test_point(f,x):
    x=Q(x)
    v=sum(h*max(0,1-abs(c-x)/s) for h,c,s in f)
    return -(1+x)*v+x*moment_model(f,1,6)+2*moment_model(f,1,6,1)+moment_model(f,1,min(x+1,6))
def test_bin(f,u):
    u=Q(u)
    # integral_1^u 1_{l<x+1} dx = (u-1) on l<=2,
    # u+1-l on 2<l<u+1, zero otherwise.
    diag=-moment_model(f,1,u)-moment_model(f,1,u,1)
    cont=(u*u-1)/2*moment_model(f,1,6)+2*(u-1)*moment_model(f,1,6,1)
    jump=(u-1)*moment_model(f,1,2)+(u+1)*moment_model(f,2,u+1)-moment_model(f,2,u+1,1)
    return diag+cont+jump
def detrat(rows):
    r=[list(w) for w in rows]
    s=Q(1)
    for i in range(len(r)):
        k=next((k for k in range(i,len(r)) if r[k][i]),None)
        if k is None:return Q(0)
        if k!=i:s=-s;r[k],r[i]=r[i],r[k]
        p=r[i][i];s*=p
        for k in range(i+1,len(r)):
            rat=r[k][i]/p
            for j in range(i+1,len(r)):r[k][j]-=rat*r[i][j]
    return s
nmin=0
for Pts,Bins in [((1,2,3,4),(2,3,4)),((1,3),(2,3,4,5)),((Q(3,2),2,Q(5,2)),(Q(5,2),3,Q(7,2)))]:
    esign=Q(1)
    for p in Pts+Bins:esign*=-(1+p)
    errors=[]
    for j in [12,15,20,30,40]:
        s=Q(1,2**j)
        terms=[[(Q(1),Q(p),s)] for p in Pts]
        terms+=[[(1/s,u-2*s,s),(-1/s,u+2*s,s)] for u in Bins]
        R=[[test_point(f,x) for f in terms] for x in Pts]+[[test_bin(f,x) for f in terms] for x in Bins]
        rr=detrat(R)/esign
        assert rr>0
        errors.append(abs(1-rr))
        nmin+=1
    assert all(u>v for u,v in zip(errors,errors[1:])) and errors[-1]<Q(1,10**8)
    assert max(abs(row[len(Pts)+i]) for i in range(len(Bins)) for row in R[:len(Pts)])>Q(1,2)
print("Z198a discontinuous-kernel atom/bin determinant checks:",nmin)

# Z210: binary prefix identity over a finite-depth combinatorial model.
# Each new 1 changes only later components. Exact comparisons are allowed.
def mock_answers(bits,dim):
    x=[Q(1,j+2) for j in range(dim)]
    ct=0
    for k,b in enumerate(bits,1):
        if b:
            ct+=1
            for j in range(k,dim):
                x[j]+=Q(2*ct-1,(2**k)*(j+1))
    return x
npr=0
families={}
for bits in product((0,1),repeat=10):
    x=mock_answers(bits,10)
    for j in range(1,len(bits)+1):
        key=(bits[:j],j)
        if key in families:assert families[key]==x[:j]
        families[key]=x[:j]
        npr+=1
print("Z210 finite prefixes with simultaneous pointwise identity:",npr)



# Z211-Z222. Exact, path-dependent point/bin transcripts. For a fixed path
# choose a polynomial change of k *after* the queries. This is a finite toy
# model of the transcript argument and makes no Gibbs/surjectivity claim.
from functools import lru_cache
from itertools import combinations
from math import prod
def adaptive_trace(fun,primitive,bits):
    x=Q(7,4)
    trace=[]
    coords={Q(1)}
    for i,b in enumerate(bits,1):
        val=fun(x) if (i+b)%2 else primitive(x)-primitive(Q(1))
        trace.append((x,val))
        coords.add(x)
        # The switch depends on the exact numerator, including ties.
        x=1+Q(1+(val.numerator*i+b+val.denominator)%31,32)
    return trace,coords

na=0
for bits in product((0,1),repeat=7):
    # constant/affine function on [1,2]
    f=lambda x:1+2*x
    F=lambda x:x+x*x
    t,roots=adaptive_trace(f,F,bits)
    a=sorted(roots)
    weight=Q(1,16*len(a))
    def G(x):return weight*prod((x-r)**2 for r in a)
    def Gprime(x):
        return weight*sum(2*(x-r)*prod((x-s)**2 for s in a if s!=r) for r in a)
    alt,rr=adaptive_trace(lambda x:f(x)+Gprime(x),lambda x:F(x)+G(x),bits)
    assert t==alt and rr==roots and Gprime(Q(2))>0
    assert 2*len(a)*weight<Q(1)
    na+=len(t)
print("Z222 equal adaptive exact point/bin reads in polynomial toy model:",na)

# Z228 discrete finite partition check. The hard pair factors are relaxed
# from zero to 2^-H. All other pair weights are <= 1, activity <= 2.
# Use 0 <= log Z_H-log Z_inf <= (Z_H-Z_inf)/Z_inf.
nb=0
for l in range(4,10):
    E=list(combinations(range(l),2))
    for dist in [1,2]:
        forbidden=[(i,j) for i,j in E if min(j-i,l+i-j)<=dist]
        other=[e for e in E if e not in forbidden]
        for z in (Q(1,2),Q(1),Q(2)):
            weights={}
            for xi in product((0,1),repeat=l):
                nf=sum(xi[i]*xi[j] for i,j in forbidden)
                ns=sum(xi[i]*xi[j] for i,j in other)
                weights[nf]=weights.get(nf,0)+z**sum(xi)*Q(3,4)**ns
            old=sum(weights.values())
            for H in (1,2,5,10,25):
                w=Q(1,2**H)
                new=sum(b*w**a for a,b in weights.items())
                diff=(new-weights[0])/weights[0]
                assert 0<diff<=len(forbidden)*z*z*w and new<old
                nb+=1
                old=new
print("Z228 rational finite hard-pair relaxation checks:",nb)

# Rational enclosures: log(x) by range reduction and the odd power series
# in (x-1)/(x+1). Retain 24 terms and enclose the remainder geometrically.
@lru_cache(None)
def zsmalllog(x):
    assert Q(1)<=x<=Q(2)
    z=(x-1)/(x+1)
    lo=2*sum(z**(2*k+1)/(2*k+1) for k in range(24))
    return lo,lo+2*z**49/(49*(1-z*z))
@lru_cache(None)
def zlog(x):
    x=Q(x)
    assert x>0
    n=x.numerator.bit_length()-x.denominator.bit_length()
    x=x*Q(2)**(-n)
    if x<1:x*=2;n-=1
    l,h=zsmalllog(x);a,b=zsmalllog(Q(2))
    l+=n*(a if n>=0 else b)
    h+=n*(b if n>=0 else a)
    q=2**70
    return Q((l*q)//1,q),Q((h*q)//1+1,q)
def zent(items):
    items=list(items)
    return tuple(sum((x*zlog(x/y)[i] for x,y in items if x>0),Q(0)) for i in [0,1])
def zomic(y):return y[1]-y[0]
def zcheckoverlap(A,B):
    assert max(A[0],B[0])<=min(A[1],B[1])
    assert max(zomic(A),zomic(B))<Q(1,2**58)

# Z241-Z245: three cells with four states (empty, x, y, both).
# Conditional Gibbs model includes intercell attraction and random marks.
# Alter isolated cells only, preserving singles, and allow a forbidden pair.
def zmarked(a,eps):
    states=list(product(range(4),repeat=3))
    n=(0,1,1,2)
    edges=list(combinations(range(3),2))
    graph=list(product((0,1),repeat=3))
    hard=(Q(1),Q(1),Q(1),a)
    def cross(s):
        return Q(2)**sum(n[s[i]]*n[s[j]] for i,j in edges)
    def prob(s,g):
        value=Q(1)
        for (i,j),bit in zip(edges,g):
            u,v=n[s[i]],n[s[j]]
            r=Q(2)**(-u*u-v*v-u*v)
            value*=1-r if bit else r
        return value
    rho={s:prod(hard[t] for t in s)*cross(s) for s in states}
    norm=sum(rho.values())
    K=[hard[j]*Q(2)**(-2*n[j]**2) for j in range(4)]
    K=[k/sum(K) for k in K]
    K1=[k+eps*sgn for k,sgn in zip(K,[1,-1,-1,1])]
    assert min(K1)>0
    P,Qm,R={}, {}, {}
    mean_c=Q(0)
    for g in graph:
        iso=[i for i in range(3) if not any(i in e and b for e,b in zip(edges,g))]
        P_g={}
        for s in states:
            a_g=prob(s,g)
            P[s,g]=rho[s]*a_g/norm
            R[s,g]=a_g/64
            key=tuple(s[i] for i in range(3) if i not in iso)
            P_g[key]=P_g.get(key,0)+P[s,g]
            mean_c+=len(iso)*P[s,g]
        for s in states:
            key=tuple(s[i] for i in range(3) if i not in iso)
            assert P[s,g]==P_g[key]*prod(K[s[i]] for i in iso)
            Qm[s,g]=P_g[key]*prod(K1[s[i]] for i in iso)
            if Qm[s,g]:assert R[s,g]>0
    assert sum(P.values())==sum(Qm.values())==1
    for i in range(3):
        for k in (1,2):
            assert sum((Qm[s,g]-P[s,g]) for s,g in P if s[i] in (k,3))==0
    for i,j in edges:
        assert sum((Qm[s,g]-P[s,g])*n[s[i]]*n[s[j]] for s,g in P)==0
    assert sum((Qm[s,g]-P[s,g])*s.count(3) for s,g in P)==mean_c*eps
    if not a:assert any(Qm[x]>0==P[x] for x in P)
    A=zent((P[x],R[x]) for x in P)
    B=zent((Qm[x],R[x]) for x in P)
    C=zent((x,Q(1,4)) for x in K)
    D=zent((x,Q(1,4)) for x in K1)
    # Each altered isolated site touches two unmarked edges. Each changes
    # expected squared count by 2 eps, giving a +4 eps log 2 correction.
    lhs=(B[0]-A[1],B[1]-A[0])
    rhs=tuple(mean_c*(D[i]-C[1-i]+4*eps*zlog(2)[i]) for i in [0,1])
    zcheckoverlap(lhs,rhs)
    # If the sign or coefficient of the correction is lost, this must fail.
    assert lhs[0]>mean_c*(D[1]-C[0]+3*eps*zlog(2)[1])
    # The marginal divergence cannot exceed that of the marked law.
    mu=zent((sum(Qm[s,g] for g in graph),Q(1,64)) for s in states)
    assert mu[1]<B[0]
    return len(P)
nz=sum(zmarked(a,b) for a in (Q(0),Q(1,1024),Q(1,2),Q(1)) for b in (Q(1,1000),Q(1,50)))
print("Z241-Z245 joint microstates and marks, rational entropy intervals:",nz)


# Z248-Z252. Integrate over every proposal graph before measuring entropy.
# Point positions split into a very small bin and its complement.
def zmatches(l,eps):
    mu=(Q(1,2),eps,Q(1,2)-eps)
    states=list(product(range(3),repeat=l))
    E=list(combinations(range(l),2))
    B={e:Q(1+idx%2,32) for idx,e in enumerate(E)}
    assert all(sum(B[e] for e in E if i in e)<=Q(1,4) for i in range(l))
    G={};shift={}
    for idx,e in enumerate(E):
        i,j=e
        u=1 if i%2==0 else 2
        v=1 if j%3==1 else 2
        delta=B[e]*min(mu[u],mu[v])/5
        def d(k,a):
            return int(k==a)-int(k==0)
        shift[e]=delta
        G[e]={(a,b):delta*d(a,u)*d(b,v)/(mu[a]*mu[b]) for a,b in product(range(3),repeat=2)}
        assert min(G[e].values())>=-B[e]/2
    pp={}
    for g in product((0,1),repeat=len(E)):
        paths=[e for e,b in zip(E,g) if b]
        mat=tuple(e for e in paths if all(e==f or not set(e)&set(f) for f in paths))
        w=prod(B[e] if bit else 1-B[e] for e,bit in zip(E,g))
        pp[mat]=pp.get(mat,0)+w
    assert sum(pp.values())==1
    th={e:sum(p for mat,p in pp.items() if e in mat)/B[e] for e in E}
    assert min(th.values())>=Q(1,2) and max(th.values())<=1
    old={s:prod(mu[j] for j in s) for s in states}
    new={};mixed=Q(0)
    for s in states:
        ge={e:G[e][s[e[0]],s[e[1]]] for e in E}
        rat=Q(0)
        for mat,p in pp.items():
            val=prod(1+ge[e]/B[e] for e in mat)
            mixed+=old[s]*val*p*zlog(val)[0]
            rat+=p*val
        assert 0<=rat<=prod(1+max(t,0) for t in ge.values())
        new[s]=old[s]*rat
    assert sum(new.values())==sum(old.values())==1
    rhs=Q(0)
    for e in E:
        i,j=e
        for x,y in product(range(3),repeat=2):
            w=sum(p for s,p in new.items() if s[i]==x and s[j]==y)
            assert w==mu[x]*mu[y]*(1+th[e]*G[e][x,y])
            rhs+=w*zlog(1+max(0,G[e][x,y]))[0]
        for a in [1,2]:
            assert sum(new[s] for s in states if s[i]==a)==mu[a]
    entropy=zent((new[s],old[s]) for s in states)
    assert 0<entropy[0]<=entropy[1]<rhs
    assert entropy[1]<mixed
    return len(states),2**len(E),len(pp)
ress=[zmatches(l,Q(1,2**h)) for l in [3,4,5] for h in [4,8,15,30]]
print("Z248-Z252 states, proposal graphs, distinct matchings:",*(sum(x[j] for x in ress) for j in range(3)))




# Z264-Z269. Finite occupancy analogue. The reference is independent
# Poisson(1), conditioned site by site to stay within the toy state space.
# The relative entropy surcharge is exactly log(1+sum_{j>cap}1/j!)
# per emptied site of the *output*. Exact rational energy comparisons.
def zdelete(nsites,K,repulse,attract):
    states=list(product(range(K+1),repeat=nsites))
    ref={s:Q(1,prod(factorial(a) for a in s)) for s in states}
    tref=sum(ref.values())
    ref={s:r/tref for s,r in ref.items()}
    def energy(s):
        return repulse*sum(v*(v-1)//2 for v in s)-attract*sum(x*y for x,y in zip(s,s[1:]))
    # z=2, beta V=integer times log(2).
    wt={s:ref[s]*Q(2)**(sum(s)-energy(s)) for s in states}
    Z=sum(wt.values())
    law={s:w/Z for s,w in wt.items()}
    d0=zent((p,ref[s]) for s,p in law.items())
    for cap in range(1,K):
        law2={};ref2={};dp=Q(0)
        for s,p in law.items():
            u=tuple(v if v<=cap else 0 for v in s)
            law2[u]=law2.get(u,0)+p
            ref2[u]=ref2.get(u,0)+ref[s]
            # A nonnegative core can be discarded; all soft energy removed
            # is bounded by the rows attached to a deleted site.
            bound=sum(v*attract*sum(s[j] for j in range(nsites) if abs(i-j)==1)
                      for i,v in enumerate(s) if v>cap)
            assert energy(u)-energy(s)<=bound
            dp+=p*(sum(s)-sum(u)+energy(u)-energy(s))
        a=1+sum(Q(1,factorial(j)) for j in range(cap+1,K+1))
        assert all(ref2[u]==ref[u]*a**u.count(0) for u in ref2)
        d1=zent((p,ref[u]) for u,p in law2.items())
        assert d1[1]<d0[0]+nsites*zlog(a)[0]
        zcap=sum(wt[s] for s in law2)
        # Entropy plus change in field-energy cost upper bounds log Z gap.
        charge=dp*zlog(2)[int(dp<0)]+d1[0]-d0[1]
        assert 0<zlog(Z/zcap)[1]<=charge
    return len(states)*(K-1)
zd=sum(zdelete(3,k,r,a) for k in (3,4,5) for r,a in ((2,1),(3,1),(3,2)))
print("Z264-Z269 clipped finite Gibbs configurations and entropy bounds:",zd)

# Z271-Z272. Perturbation on [1,2] from the second derivative of
# t^3(1-t)^3, t=x-1. This finite C2 bump checks the two moment constraints.
# Test the exterior-pair convention separately with rational bond factors.
coeff=[0,0,0,1,-3,3,-1]
for p in (0,1):
    assert sum(Q(j*(j-1)*coeff[j],j-1+p) for j in range(2,len(coeff)))==0
def zpair(h):
    return Q(0) if h<1 else (Q(1)+h*(2-h)/4 if h<2 else Q(1))
nc=0
for n in range(6):
    for gap in product((Q(3,4),Q(1),Q(9,8),Q(5,4),Q(2)),repeat=n+1):
        pts=[Q(0)]
        for d0 in gap:pts.append(pts[-1]+d0)
        full=prod(zpair(h) for h in gap)
        internal=prod(zpair(v-u) for u,v in combinations(pts,2)
                      if u!=pts[0] or v!=pts[-1])
        assert full==zpair(pts[-1])*internal
        if not n and pts[-1]==Q(9,8):assert full!=internal
        nc+=1
print("Z271-Z272 moment identities and finite gap lists:",2,nc)

# Z275. Finite prefix extended constantly. The eventual selected index is
# the first one that survives the full prefix and its error is small.
nh=0
for seq in product((Q(0),Q(1,4),Q(1,2)),repeat=7):
    j=0
    for l in range(len(seq)):
        while any(abs(seq[j]-x)>Q(1,4) for x in seq[j:l+1]):j+=1
    jj=next(i for i in range(len(seq)) if all(abs(seq[i]-x)<=Q(1,4) for x in seq[i:]))
    assert j==jj and abs(seq[j]-seq[-1])<Q(1,2)
    nh+=1
print("Z275 eventually constant rational observation streams:",nh)

# Z280-Z284. Unit hard rods on a discretized line; for each width <=1
# the ordered anchored pair count is 0 or 1. Follow with a two-step
# adaptive toy channel calculation of the history total variation bound.
nanch=0
for bits in product((0,1),repeat=12):
    x=[Q(i-4,2) for i,b in enumerate(bits) if b]
    if any(b-a<1 for a,b in zip(x,x[1:])):continue
    for width,b in product((Q(1,2),Q(1)),range(-8,9)):
        h=Q(b,2)
        count=sum(0<=a<1 and a!=c and h<=c-a<h+width for a in x for c in x)
        assert count in (0,1)
        nanch+=1
def ztv(p,q):return sum(abs(x-y) for x,y in zip(p,q))/2
def zbern(p):return (1-p,p)
nchan=0
for p,q,a,b,c,d0 in product((Q(0),Q(1,4),Q(2,3),Q(1)),repeat=6):
    X=[u*w for u,v in zip(zbern(p),(a,b)) for w in zbern(v)]
    Y=[u*w for u,v in zip(zbern(q),(c,d0)) for w in zbern(v)]
    assert ztv(X,Y)<=abs(p-q)+(1-p)*abs(a-c)+p*abs(b-d0)
    nchan+=1
for dim,m in product(range(1,9),range(1,18)):
    assert Q(2**((2*m+1)*dim+2*m+2*m*dim),2**((4*dim+4)*m))==Q(2)**(dim-2*m)
print("Z280-Z284 counts, history-kernel inequalities and exponents:",nanch,nchan,8*17)




# Z288. On a finite lattice compare all ordered pairs of directed edges
# in an occupied configuration with the independent Bernoulli site law.
# Shared vertices, including reversed edges, are counted exactly.
def zedge_tests():
    size=7
    p=Q(2,5)
    states=[tuple(i for i,b in enumerate(s) if b) for s in product((0,1),repeat=size)]
    prob=[p**len(x)*(1-p)**(size-len(x)) for x in states]
    assert sum(prob)==1
    outcomes=[0,0,0]
    n=0
    for a0,a1 in combinations(range(size+1),2):
        for shifts in ((1,),(-1,1),(-1,-2,1,3),(1,2,3),(-3,3)):
            edges=[(u,u+h) for u in range(a0,a1) for h in shifts if 0<=u+h<size]
            counts=[sum(u in x and v in x for u,v in edges) for x in states]
            parts=[0,0,0]
            for e1,e2 in product(edges,repeat=2):
                t=len(set(e1+e2))-2
                parts[t]+=1
                outcomes[t]+=1
            U=a1-a0
            V=len(shifts)
            assert parts[0]<=2*U*V and parts[1]<=4*U*V**2 and parts[2]<=U**2*V**2
            assert sum(r*x for r,x in zip(prob,counts))==len(edges)*p*p
            assert sum(r*x*x for r,x in zip(prob,counts))==sum(q*p**(2+i) for i,q in enumerate(parts))
            n+=1
    assert min(outcomes)>0
    return n,outcomes
print("Z288 site laws and directed edge pairs by vertex count:",zedge_tests())

# Z291-Z292, Z299-Z301. Exact finite histograms with labels + and -.
# Compare record-wise and bin-wise replacement; independently recompute
# the mass of empty bins, the centered second moment and the mixture gap.
def zraw_histogram(R,pi1,shared):
    yplus=(1,0,3)
    yminus=(0,2,1)
    d=len(yplus)
    width=1 if shared else d
    n=width*R
    means=[pi1*a+(1-pi1)*b for a,b in zip(yplus,yminus)]
    def counts(w):
        return [sum(yplus[b] if w[i*width+(0 if shared else b)] else yminus[b]
                    for i in range(R)) for b in range(d)]
    def dev(w):
        return sum(abs(Q(z,R)-mu) for z,mu in zip(counts(w),means))/d
    law={w:pi1**sum(w)*(1-pi1)**(n-sum(w)) for w in product((0,1),repeat=n)}
    ds={w:dev(w) for w in law}
    mean=sum(law[w]*ds[w] for w in law)
    var=sum(law[w]*(ds[w]-mean)**2 for w in law)
    missing=sum(law[w]*sum(mu for mu,x in zip(means,counts(w)) if not x)/d for w in law)
    assert missing==(means[0]*(1-pi1)**R+means[1]*pi1**R)/d<=mean
    assert mean>=pi1**R*sum(abs(x-y) for x,y in zip(yplus,means))/d
    rhs=Q(0)
    for w in law:
        for bit in range(n):
            v=w[:bit]+(1-w[bit],)+w[bit+1:]
            prob=pi1 if v[bit] else 1-pi1
            h=abs(ds[w]-ds[v])
            budget=(sum(yplus)+sum(yminus)) if shared else (yplus[bit%d]+yminus[bit%d])
            assert h<=Q(budget,d*R)
            rhs+=law[w]*prob*h*h
    assert var<=rhs/2
    if not shared:
        assert var<=4*sum(pi1*a*a+(1-pi1)*b*b for a,b in zip(yplus,yminus))/(R*d*d)
    return len(law)*n
zc=sum(zraw_histogram(r,p0,sh) for r,p0,sh in
       product((1,2,3),(Q(1,5),Q(1,2),Q(4,5)),(False,True)))
for j in range(1,51):
    a=Q(j,100)
    assert zlog(1-a)[0]>=-2*a
print("Z291-Z301 replacement comparisons and empty-bin log bounds:",zc,50)


print("Finite checks only. The infinite-volume steps need independent proof review.")
