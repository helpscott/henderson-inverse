"""Check constants in the proposed additional one-dimensional asymptotic.
These operations do not establish the Gibbs limit. Standard Python for the
rational method, python-flint==0.9.0 for the optional 2nd method.
"""
import sys
from math import factorial,comb
from fractions import Fraction as Q
from decimal import Decimal as D,localcontext
assert __debug__
chi=Q(1,8)
norm1=Q(2,3)
def conv0(p):
    # f'' = -1/4 sum_{r=-2}^2 (-1)^r binom(4,r+2) delta_r.
    raw=sum((-1)**(p+j)*comb(4*p,2*p-j)*j**(2*p-1) for j in range(1,2*p+1))
    return Q(raw,4**p*factorial(2*p-1))
def between(q,digits):
    z=10**digits
    low=q.numerator*z//q.denominator
    with localcontext() as c:
        c.prec=digits+6
        return D(low)/z,D(low+1)/z
def rational(N=40):
    assert conv0(1)==Q(1,2) and conv0(2)==Q(1,6) and conv0(3)==Q(23,320)
    q=chi*norm1
    approx=sum(chi*(-chi)**j*conv0(j+2) for j in range(N))
    rem=chi*Q(1,6)*q**N/(1-q)
    lo,hi=approx-rem,approx+rem
    c_lo,c_hi=Q(5,8)-hi/4,Q(5,8)-lo/4
    assert Q(1,52)<lo<hi<Q(1,48)
    assert Q(3,5)<c_lo<c_hi<Q(5,8)
    assert Q('0.62005726321764875237635788630373')<c_lo
    assert c_hi<Q('0.62005726321764875237635788630374')
    print('Exact rational kernel powers f^p(0) for p=1,...,6:',', '.join(str(conv0(i)) for i in range(1,7)))
    print('Signed convolution series, N',N,'|V-V_N| <=',rem)
    print('V in',between(lo,34)[0],between(hi,34)[1])
    print('c in',between(c_lo,34)[0],between(c_hi,34)[1])
    # rho^0(t)=s/(1+s), d/dt=s/(1+s)*d/ds
    s=Q(1); r=s/(1+s)
    d1=s/(1+s)**3
    d2=s*(1-2*s)/(1+s)**5
    assert d1==chi and d2==-Q(1,32)
    assert (d1-d2)/4==Q(5,128) and d2/2==-Q(1,64)
    assert (d1-d2)/4/(r*d1)==Q(5,8)
    assert d2/2/(r*d1)==-Q(1,4)
    for a,sgn in [(Q(3,5),1),(Q(5,8),-1)]:
        assert min(sgn*(c_lo-a)/16,sgn*(c_hi-a)/16)>0
    print('Slope and two endpoint signs checked exactly.')
    return lo,hi
def fourier(rlo,rhi):
    from flint import arb,ctx
    ctx.prec=200
    P=44; N=20; K=250000
    assert P>2*(N+1)
    pi=arb.pi()
    # For k == r mod P, fhat(2 pi k/P) = d[r]/k^2.  The k=0 term is zero.
    d=[(P/pi)**2*(pi*r/P).sin()**4 for r in range(P)]
    s=arb(0)
    for k in range(1,K+1):
        y=d[k%P]/(k*k)
        s+=y*y/(8+y)
    v=2*s/P
    # The periodization is exact in the first N powers. Bound BOTH geometric tails.
    alias=2*arb(1)/48*(arb(1)/12)**N/(1-arb(1)/12)
    tail=arb(P)**3/(12*pi**4*K**3)
    cert=(v-alias).union(v+alias+tail)
    assert cert.rad()<arb('3e-15')
    for bound in (rlo,rhi):
        assert arb(bound.numerator)/bound.denominator in cert
    print('Fourier periodic check, P',P,'K',K,'radius <3e-15:',cert.lower().str(19),cert.upper().str(19))
    c=arb(5)/8-cert/4
    print('Independent enclosure for c:',c.lower().str(19),c.upper().str(19))
    print('The two enclosures are consistent. This checks the proposed formula only.')
if __name__=='__main__':
    lo,hi=rational()
    if '--no-arb' not in sys.argv:fourier(lo,hi)
