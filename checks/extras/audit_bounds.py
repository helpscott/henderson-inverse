"""Rational checks of the estimates in assessment-zh.md. These are not tests
of infinite-time halting or of the infinite-volume convergence theorem.
"""
from fractions import Fraction as Q
from math import factorial
assert __debug__
def e_upper(x,N):
    assert 0<x<N+2
    return sum(x**j/factorial(j) for j in range(N+1))+x**(N+1)/factorial(N+1)/(1-x/(N+2))
gamma=Q(1,16)
B=Q(7,100)
assert gamma*e_upper(3*gamma/2,8)<B
assert e_upper(Q(2),16)<8
assert e_upper(Q(3,2),16)<5
assert e_upper(Q(1,2),10)<2
assert (1-gamma)*Q(3,2)+3*gamma==Q(51,32)
def calc(m,d):
    V=m**3
    h=Q(1,2**m)
    length=(2**m//d)*h
    amp=Q(m,16)
    assert d>=20 and d<=m and 4*(2+amp)<=m
    assert 0<length<=Q(1,20)<Q(1,8)
    assert (length/h).denominator==1 and (amp/h).denominator==1
    # exp(-d) <= 2^(-d) <= m^(-4) for both choices.
    assert 2**d>=m**4
    gap0=m*((4+2*m*B)/V+B**2*m*(m+2)/(2*V)+(V+1+B+B**2)*h)
    gap=gap0+m*B**2*amp*length/2**d
    major=gap0+B**2/(16*20*m*m)
    assert gap<=major<Q(12,1000)
    # Fixed K=[9/8,11/8] has length 1/4; sup norm rounding error <=2h.
    lo=length*amp-h/2
    hi=8*amp*length/2**d+h/2
    return major,lo,hi
ms=list(range(32,1025))+[2048,4096,16384,65536]
prev=Q(12,1000)
for m in ms:
    d=4*(m-1).bit_length()
    m0,u0,r0=calc(m,m)
    m1,u1,r1=calc(m,d)
    assert m0==m1 and m1<prev
    assert u0>=Q(1,16)-(Q(m,16)+Q(1,2))/2**m
    prev=m1
    if m in (32,64,256,1024,4096,16384,65536):
        print(f'm={m:5d} d={d:2d} common m*gap upper {float(m1):.12g} '
              f'original lower {float(u0):.12g} wider lower {float(u1):.12g} '
              f'weighted wider upper {float(r1):.12g} (decimals rounded)')
print(len(ms),'exact stages with two widths each. The proof covers all m>=32.')
# Explicit constants for the coded renewal family. M2,M3 in [1/8,1/4],
# mu3-mu2=1/4 by translation. Unit amplitude upper bounds, then scale by eps.
R=Q(3,2)
rho=Q(2,5)
eps=Q(1,2**12)
bmax=Q(3,4)*eps/(Q(1,8)*Q(1,4))
amax=(eps+bmax/4)*8
fmax=2*(eps+bmax/4)
Lmax=R*(rho+5)
hmax=(1+rho*2+Lmax)*fmax
assert bmax==24*eps and amax==56*eps and fmax==14*eps
assert max(amax,bmax,eps*5/rho,hmax)<Q(1,2)
print('eps',eps,'A <=',amax,'B <=',bmax,'||f||_1 <=',fmax,'||h||_1 <=',hmax)
print('Affine calibration identities with exact interval moments treated symbolically:')
# A*M2=(M+B*M3), B*M3=(mu2*M-m)/(mu3-mu2), mu3-mu2=1/4.
# Check sign and cancellation at the extreme first moments; exact for every M,m by linearity.
for s in (Q(1),R):
    for mu2 in (R,Q(7,4)):
        M,m=eps,s*eps
        C=4*(mu2*M-m)
        D=M+C
        assert M-D+C==0 and m-D*mu2+C*(mu2+Q(1,4))==0
        assert C>=0 and D>=0
print('Bounds and coefficient checks passed. No simulation of undecidability.')
