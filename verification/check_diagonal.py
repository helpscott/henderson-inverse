"""Z1's scalar calculations. The last test is a replay invariant, not a Gibbs simulation."""
from fractions import Fraction as F
from flint import arb, ctx
ctx.prec=190

def A(a,b=1):
    return arb(a)/b

def cosine(b):
    return ((b+1)/2).gamma()/(arb.pi().sqrt()*((b+2)/2).gamma())

def shape():
    m,ca,cb=(cosine(A(i,3)) for i in (4,2,-2))
    at1=arb(2)**A(4,3)*cosine(A(8,3))
    assert A(5797,10000)<m<A(5799,10000)
    assert A(7131,10000)<ca<A(7133,10000)
    assert A(23190,10000)<cb<A(23194,10000)
    assert A(112,100)<at1<A(113,100)<(1+m**A(3,2))**A(2,3)
    t=m.sqrt()
    P=lambda x:t+x*(ca-t)
    Q=lambda x:1/t+x*(cb-1/t)
    dPQ=lambda x:(ca-t)*Q(x)+(cb-1/t)*P(x)
    assert min(dPQ(0),dPQ(1))>0
    lo,hi=A(74,100),A(77,100)
    assert P(lo)*Q(lo)<A(3,2)<P(hi)*Q(hi)
    for _ in range(106):
        x=(lo+hi)/2
        if P(x)*Q(x)<A(3,2):
            lo=x
        else:
            assert P(x)*Q(x)>A(3,2)
            hi=x
    w=lo.union(hi)
    z=1/P(w).sqrt()
    mean=(1-w)*z*m**A(1,4)
    assert w>A(73,100) and w<A(78,100) and 0<mean<1
    assert (Q(w)/z**2/12-A(1,8)).contains(0)
    print("AZ2–7 Beta integrals, strict endpoint gap, monotonicity")
    print("         w, z, mean =",*(q.str(17,radius=False) for q in (w,z,mean)))

def harmonic():
    # Derivative of H(x) from differentiating the Fourier integral formula.
    P=arb.pi()
    def deriv(x):
        v=P*x
        return ((2*v).sin()*v-v.sin()**2)/v**2
    assert deriv(A(1,3))>0>deriv(A(2,5))
    assert 0<deriv(A(27,100))<deriv(A(22,100))<1
    lo,hi=A(1,3),A(2,5)
    for _ in range(105):
        x=(lo+hi)/2
        if deriv(x)>0: lo=x
        else:
            assert deriv(x)<0
            hi=x
    tau=lo.union(hi)
    assert ((P*tau).tan()-2*P*tau).contains(0)
    assert A(31,100)<tau<A(42,100)
    print("AR10 tilt root",tau.str(16,radius=False))

def symbols():
    # Verify the sum of squares as a polynomial identity using all shifts,
    # not by sampling the unit circle. g(x)=x/[M-(M-1)x] has g'(1)=M.
    p=q=[1]
    checked=0
    for _ in range(11):
        p,q=p+q,p+[-b for b in q]
        n=len(p)
        for j in range(n):
            a=sum(p[r]*p[r+j]+q[r]*q[r+j] for r in range(n-j))
            assert a==(2*n if j==0 else 0)
            checked+=1
        if n<16: continue
        # Exact mean-value estimate at all spectral peak centres, AZ14.
        M=29
        g=lambda x:x/(M-(M-1)*x)
        x=F(999,1000)
        eta=F(1,100*n)
        lower=F(M)/(M-(M-1)*(x-eta))**2
        assert x+eta < 1 and lower>26
        weighted=sum(s*g(x+s*eta) for s in p)
        assert weighted>=sum(p)*g(x)+n*eta*lower
    print("AZ14 exact Rudin–Shapiro polynomial shifts  %d" % checked)

def stages():
    # Rational oracle intervals. Each later choice obeys the earlier radii.
    # Verify the full 3/8 budget including a bound for every unmade choice.
    count=0
    for j in range(1,201):
        radius=F(1,7**j)
        running=radius/4
        for i in range(j+1,j+37):
            cost=radius*F(1,2**(i-j+3))
            running+=cost
            assert running+cost==radius*F(3,8)
            assert running+cost<radius/2
            count+=1
    # A separate finite toy oracle checks adaptive record replay, with
    # integer responses rounded at each requested scale.
    ans={}
    def run(t,x):
        key=1
        path=[]
        for a in range(t):
            key=1+(key+3*a)%31
            if key not in ans: ans[key]=int(x*2**key+F(1,2))
            val=ans[key]
            assert abs(x-F(val,2**key))<F(1,2**key)
            path.append((key,val))
            key=val
        return path
    paths=[]
    for j in range(1,31):
        x=F(1,3)+F(1,2**(40+j))
        path=run(2*j,x)
        paths.append(path)
    assert all(run(len(path),F(1,3))==path for path in paths)
    print("AZ23 / III.4 rational margin estimates  %d, adaptive toy paths  %d" % (count,len(paths)))

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Do not disable assertions")
    shape()
    harmonic()
    symbols()
    stages()
    print("PASS  Scalar checks, 190-bit Arb and exact rationals only.")

