"""Verify supplementary finite identities in I and compare two arithmetic paths.
The floating primitive is a negative control. No input files are required.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial, log, fsum
assert __debug__, "Do not disable assertions."

# With a plain integer zero the fallback in max can change the result type.
def primitive(x,R):
    return (R*R-max(R-x,0)**2)/(2*R)
def tent(R,T):
    pts = [Q(i,4)*R for i in range(2,7)]
    y = [primitive(p,T) for p in pts]
    return -sum(c*(v-u) for c,u,v in zip([1,-1,-1,1],y,y[1:]))/R
def rectified(x,R):
    return (R*R-max(R-x,Q(0))**2)/(2*R)
def tent_exact(R,T):
    p=[Q(i,4)*R for i in range(2,7)]
    y=[rectified(x,T) for x in p]
    assert all(isinstance(v,Q) for v in y)
    return -sum(c*(v-u) for c,u,v in zip([1,-1,-1,1],y,y[1:]))/R
def direct(R,T):
    # A piecewise-linear function is integrated by its endpoint trapezoids.
    acc=Q(0)
    for i,c in zip([2,3,4,5],[1,-1,-1,1]):
        left=Q(i*R,4)
        right=min(Q(T), Q((i+1)*R,4))
        if right>left:
            acc-=c*((1-left/T)+(1-right/T))*(right-left)/(2*R)
    return acc
def integrals():
    got=Counter()
    for j,a,b in product([4,5,7],range(1,39),range(1,39)):
        R,T=j**(a+1),j**(b+1)
        for i in range(2,7):
            x=Q(i,4)*R
            p=primitive(x,T)
            got['primitive '+type(p).__name__]+=1
            got['rounded primitives']+=int(Q(p)!=rectified(x,T))
        val=tent(R,T)
        got['old result '+type(val).__name__]+=1
        ref=Q(-1,16) if a==b else Q(0)
        assert Q(val)==tent_exact(R,T)==direct(R,T)==ref
        got['verified exact results']+=1
    assert got['old result float']==2223 and got['old result Fraction']==2109
    assert got['rounded primitives']==1806 and got['verified exact results']==4332
    for s in sorted(got):print(s,got[s])
    t=5**39
    assert Q(primitive(Q(3,2)*t,t))-Q(t,2)==Q(-109668387501,2)
    print('T=5**39, x=3T/2, computed primitive minus T/2 =',Q(-109668387501,2))
def channel_bound():
    assert sum(Q(2**i,factorial(i)) for i in range(6))>Q(50,7)
    # e < 11/4 using geometric tail beyond 1/3!.
    assert sum(Q(1,factorial(i)) for i in range(4))+Q(1,24)/(1-Q(1,5))<Q(11,4)
    assert Q(11,4)**2*Q(5,4)<10
    assert 1+Q(3,4)+Q(3,4)**2/2>2
    B=Q(101,100)
    r=Q(7,100)
    assert 1+2*Q(1,3*2**16)<B and Q(17,8)*B<Q(11,5)
    den=1-(2+B/2)*r
    upper=(1+Q(45,11)*r*B)/den**2
    assert den>0 and upper<Q(19,10)
    print('pair ratio rational upper bound',upper,'=',format(float(upper),'.12g'),'with target > 2')
def tent_masses():
    # Integrate the allowed part of the tent by elementary polynomial antiderivatives.
    for R in range(4,8193):
        m=Q(2,R**2)*(Q(R*R,2)-R+Q(1,2))
        s=Q(2,R**4)*(Q(R**3,3)-R*R+R-Q(1,3))
        assert m==(1-Q(1,R))**2
        assert s==Q(2,3*R)*(1-Q(1,R))**3
    print('triangle: 8189 exact allowed L1 and squared-L2 checks')
def norm_defect():
    samples=0
    for i,j in product(range(-32,33),repeat=2):
        w,z=Q(i,11),Q(j,13)
        assert 0<=abs(w)+abs(z-w)-abs(z)<=2*min(abs(w),abs(z-w))
        samples+=1
    print('scalar norm defect inequalities:',samples)
def localized():
    # K has states empty, x, y, xy. M=r*(1,-1,-1,1).
    # Check total variation, first marginals, chi-squared scaling; KL via float.
    count=0
    for num in range(1,151):
        r=Q(num,150)
        K=[u/(3+r) for u in (1,1,1,r)]
        M=[r,-r,-r,r]
        assert sum(M)==0 and M[1]+M[3]==M[2]+M[3]==0
        assert sum(map(abs,M))==4*r
        assert max(abs(t/k) for t,k in zip(M,K))<=4
        chi=sum(t*t/k for t,k in zip(M,K))
        assert chi<=16*r
        for i in range(3,13):
            for s in (-1,1):
                t=Q(s,2**i)
                Q1=[k+t*m for k,m in zip(K,M)]
                assert sum(Q1)==1 and min(Q1)>0
                D=fsum(float(q)*log(float(q/k)) for q,k in zip(Q1,K))
                assert -1e-14<=D<=float(t*t*chi)+1e-14
                count+=1
    print('finite localized perturbations:',count,'(exact chi-square, floating-point KL)')
def soft():
    ncase=0
    for n in range(1,34):
        for d in [1,2,3,4,6]:
            v=2**((n+1)*d)
            h=Q(1,2**(n*d))
            eps=Q(1,2**n*v)
            tau=(eps*h/n)**2
            assert 4**n*tau==h*h/(n*n*v*v)
            assert n*n*4**n*tau==h*h/(v*v)
            for j in range(41):
                rb=h*j/40
                assert rb/(rb+h/n)**2<=Q(n,4)/h
                ncase+=1
    print('mesh and weighted-denominator inequalities:',ncase)
    for n,i,j in product(range(1,21),range(-15,16),range(-10,11)):
        a=Q(i,8)
        b=a+Q(j,10*n)
        assert max(0,abs(b)-Q(1,n))<=abs(a)
    print('soft threshold inequalities: 13020')
if __name__=='__main__':
    integrals()
    channel_bound()
    tent_masses()
    norm_defect()
    localized()
    soft()
    print('Finite verification only. All assertions passed.')
