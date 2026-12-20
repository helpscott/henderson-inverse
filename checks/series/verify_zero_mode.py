"""Continuum hard rods on a circle with a uniform attraction.

This is a cross-check of coefficients, centering and projection. The
interaction is the zero Fourier mode alone on this circle. It is NOT the
full-space potential of theorem K1. All reported numerical tests are finite.
Only the Python 3.11+ standard library is used. No Monte Carlo sampling.
"""
from decimal import Decimal as D, Context, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
from math import factorial

assert __debug__, "Do not disable assertions"
DOWN=Context(prec=54,rounding=ROUND_FLOOR,Emin=-5000000,Emax=5000000)
UP=Context(prec=54,rounding=ROUND_CEILING,Emin=-5000000,Emax=5000000)
def div(n,d=1):
    return Ball(DOWN.divide(D(n),D(d)),UP.divide(D(n),D(d)))
def ball(x):
    if isinstance(x,Ball): return x
    if isinstance(x,F):return div(x.numerator,x.denominator)
    return Ball(D(x),D(x))
class Ball:
    __slots__=('lo','hi')
    def __init__(self,lo,hi):
        assert lo<=hi and hi.is_finite() and lo.is_finite()
        self.lo,self.hi=lo,hi
    def __neg__(self):return Ball(self.hi.copy_negate(),self.lo.copy_negate())
    def __add__(self,y):
        y=ball(y)
        return Ball(DOWN.add(self.lo,y.lo),UP.add(self.hi,y.hi))
    __radd__=__add__
    def __sub__(self,y):return self+(-ball(y))
    def __rsub__(self,y):return ball(y)+(-self)
    def __mul__(self,y):
        y=ball(y)
        if self.lo>=0 and y.lo>=0:
            return Ball(DOWN.multiply(self.lo,y.lo),UP.multiply(self.hi,y.hi))
        pairs=((self.lo,y.lo),(self.lo,y.hi),(self.hi,y.lo),(self.hi,y.hi))
        return Ball(min(DOWN.multiply(a,b) for a,b in pairs),max(UP.multiply(a,b) for a,b in pairs))
    __rmul__=__mul__
    def __truediv__(self,y):
        y=ball(y)
        assert y.lo>0
        return self*Ball(DOWN.divide(D(1),y.hi),UP.divide(D(1),y.lo))
    def __rtruediv__(self,y):return ball(y)/self
    def __pow__(self,k):
        assert isinstance(k,int)
        if k<0:return 1/self**(-k)
        a=ball(1);b=self
        while k:
            if k&1:a=a*b
            k//=2
            if k:b=b*b
        return a
    def size(self):return max(self.lo.copy_abs(),self.hi.copy_abs())
    def width(self):return UP.subtract(self.hi,self.lo)
    def show(self, places=9):
        assert self.width()<D('1e-30')
        # Require both interval endpoints to print the same value.
        x,y=(format(z,'.'+str(places)+'f') for z in (self.lo,self.hi))
        if D(x)==0 and D(y)==0:return '0'
        assert x==y,(x,y)
        return x

def expq(q):
    q=F(q)
    if q<0:return 1/expq(-q)
    mul=1
    while q>F(1,8):q/=2;mul*=2
    # Degree 40 Taylor polynomial, first neglected term times 2 is an upper bound.
    t=F(1);s=F(1)
    for i in range(1,41):t=t*q/i;s+=t
    hi=s+2*t*q/41
    return Ball(ball(s).lo,ball(hi).hi)**mul

a,b=F(1,2),F(1)
density=F(1,3)
p=density/(1-density)
chi=density*(1-density)**2
ea,eb=expq(-p*a),expq(-p*b)
cova=(1-ea)+ea*(density*a/(1-density)**2)-2*density*a
covb=(1-eb)+eb*(density*b/(1-density)**2)-2*density*b
# At fixed density subtract projection of the free-gap length from the marks.
T=density*((1-ea)-(1-ea)*(1-eb)-ea*eb*(a*b*p**2))

def micro_mark_counts(L,n):
    # For n>=2 the probability a specified free part exceeds x is
    # (1-x/(L-n))**(n-1)_+, by translating a simplex.
    if n<2:return ball(0),ball(0),ball(0)
    def empty(x):return ball(max(F(0),1-x/(L-n)))**(n-1)
    ra,rb,rab=empty(a),empty(b),empty(a+b)
    A=n*(1-ra); B=n*(1-rb)
    AB=A+n*(n-1)*(1-ra-rb+rab)
    return A,B,AB

def ensemble(L,ws):
    # scale base=exp(1/(2L)). For d=1/3, w divisible by 3,
    # exponent in base units is L*n + w*n*n - (2*w//3)*L*n.
    base=expq(F(1,2*L))
    # Each column is an unnormalised integral. n=0 contributes 1 to Z.
    sums={w:[ball(1)]+[ball(0) for _ in range(7)] for w in ws}
    fact=ball(1)
    for n in range(1,L):
        fact=fact*(2*n)
        coeff=ball(L)*ball(L-n)**(n-1)/fact
        A,B,AB=micro_mark_counts(L,n)
        for w in ws:
            assert w%3==0
            weight=coeff*base**(L*n+w*n*n-(2*w//3)*L*n)
            row=sums[w]
            for k,val in enumerate((1,n,n*n,A,B,n*A,n*B,AB)):
                row[k]=row[k]+weight*val
    # Validate the weighting independently, using direct factorials and a
    # Taylor bound on each state's exponent instead of powers of a common base.
    if L<=32:
        for w in ws:
            z=ball(1)
            for n in range(1,L):
                field=p-w*density+F(w,2*L)
                coeff=F(L*(L-n)**(n-1),factorial(n))*p**n
                z+=ball(coeff)*expq(field*n+F(w*n*(n-1),2*L))
            assert (z-sums[w][0]).lo<=0<=(z-sums[w][0]).hi
    out={}
    for w in ws:
        Z,N,NN,A,B,NA,NB,AB=sums[w]
        N,NN,A,B,NA,NB,AB=(z/Z for z in (N,NN,A,B,NA,NB,AB))
        d=N/L
        X=(NN-N*N)/L
        ca=(NA-N*A)/L
        cb=(NB-N*B)/L
        cab=(AB-A*B)/L
        ia=2*a*d
        ib=2*b*d
        B3a=ca-ia*X
        B3b=cb-ib*X
        J=cab-ia*cb-ib*ca+ia*ib*X
        proj=J-B3a*B3b/X
        plain=cab-ca*cb/X
        assert (proj-plain).lo<=0<=(proj-plain).hi
        # exp(L*w*d^2/2)*Z(w)/Z(0) should approach (1-chi*w)^(-1/2).
        # Squaring avoids a square root and avoids calling exp/log on floats.
        det=Z**2/sums[0][0]**2*expq(L*w*density**2)*(1-w*chi)
        out[w]=(d,X,B3a,B3b,J,proj,det)
    return out

def theory(w):
    x=ball(chi/(1-chi*w))
    return (ball(density),x,x*cova,x*covb,T+x*cova*covb,T,ball(1))

if __name__=='__main__':
    # Verifies the canonical fixed-n moments at n=2 and L=3 by elementary lengths.
    A,B,AB=micro_mark_counts(3,2)
    for res,target in ((A,1),(B,2),(AB,2)):
        assert res.lo<=D(target)<=res.hi
    print('Hard-rod circle with uniform attractive coupling only')
    print('L w density susceptibility B3a B3b centered-pair covariance projected response determinant ratio')
    last={}
    for L in (24,48,96,192,384,768,1536,3072,6144,12288,24576):
        data=ensemble(L,(0,3,6))
        for w,d in data.items():
            print(L,w,*(v.show() for v in d))
            target=theory(w)
            errs=[(x-y).size() for x,y in zip(d,target)]
            assert all(x.width()<D('1e-30') for x in d)
            if w and L>=192:
                assert all(s<r for s,r in zip(errs,last[w])),(L,w,errs,last[w])
            last[w]=errs
    for w in (0,3,6):
        print('limit',w,*(v.show() for v in theory(w)))
        print('end absolute errors',w,*(format(v,'.3E') for v in last[w]))
    # Check that numerical evidence separates projected and unprojected formulas.
    delta=data[6][4]-data[0][4]
    expected=theory(6)[4]-theory(0)[4]
    assert delta.lo>0 and (delta-expected).size()<expected.lo/D(40)
    assert (data[6][5]-data[0][5]).size()<expected.lo/D(50)
    assert (data[6][1]-theory(6)[1]).size()<D('.01')
    assert max(last[6])<D('.01')
    print('Interval checks passed. No infinite-volume rate or uniform spatial estimate is certified.')
