"""Finite analogues of the spectral calculations. Python 3 standard library.
All tests are finite identities, not tests of convergence or of Gibbs existence.
"""
from fractions import Fraction as F
from math import pi, cos, sin
from cmath import exp
from itertools import product
from operator import mul
from functools import reduce


def phase(x):
    return exp(2j*pi*x)


def prod(xs):
    return reduce(mul,xs,1)


def fft_direct(p,j,N):
    return sum(float(v)*phase(i*j/N) for i,v in p.items())


def check_random_frequency():
    # The law of the shared random frequency is deliberately not a point mass.
    # Average first over each pair of angles, then over each pair of frequencies.
    N=41
    spectral={2:F(3,11),3:F(8,11),7:F(5,17),8:F(8,17),9:F(4,17)}
    keys=[(2,3),(7,8,9)]
    window={2:F(1,2),3:F(3,4),7:F(1,2),8:F(1),9:F(1,3)}
    dos=[{i:spectral[i]*window[i] for i in group} for group in keys]
    p=[sum(group.values()) for group in dos]
    laws=[{i:u/sum(group.values()) for i,u in group.items()} for group in dos]
    amp=[float(z)**0.5 for z in p]
    rho=5
    worst=0
    def val(phi):
        return rho+2*sum(a*cos(2*pi*t) for a,t in zip(amp,phi))
    angles=list(product(range(7),repeat=2))
    for h in range(-N,N+1):
        exact=rho**2 + 2*sum(fft_direct(group,h,N).real for group in dos)
        avg=0.
        for freqs in product(*keys):
            coef=float(prod(laws[j][k] for j,k in enumerate(freqs)))
            tmp=0.
            for th in angles:
                base=[u/7 for u in th]
                tmp+=val(base)*val([x+k*h/N for x,k in zip(base,freqs)])
            avg+=coef*tmp/len(angles)
        worst=max(worst,abs(exact-avg))
    assert worst<1.e-11
    print("random frequency covariance, 83 displacements, 6 frequency pairs, 49 angles:",format(worst,'.3g'))


def check_resonance():
    # Integer rows are deliberately resonant. A single common angle is necessary.
    a,b=F(5,13),F(4,9)
    def v(theta):
        return 3+2*float(a)*cos(2*pi*theta)+2*float(b)*cos(4*pi*theta)
    M=37
    N=29
    worst=0
    for k in range(1,12):
        for h in range(N):
            u=k*h/N
            observed=sum(v(q/M)*v(q/M+u) for q in range(M))/M
            target=9+2*float(a*a)*cos(2*pi*u)+2*float(b*b)*cos(4*pi*u)
            worst=max(worst,abs(observed-target))
    joint=sum(cos(2*pi*q/M)**2*cos(4*pi*q/M) for q in range(M))/M
    independent=sum(cos(2*pi*q/M)**2*cos(2*pi*j/M) for q,j in product(range(M),repeat=2))/M**2
    assert worst<1.e-11 and abs(joint-0.25)<1.e-12 and abs(independent)<1.e-12
    print("319 resonant covariance values, roundoff:",format(worst,'.3g'))
    print("resonant vs independent third mixed moment:",round(joint,6),round(abs(independent),6))


def check_shift():
    worst=0
    tests=0
    for N in [41,53,71]:
        # Nonzero mass can be allocated to multiple source bins for each destination.
        source=[0,1,2,3,4,7,8,9]
        target=[0,0,2,2,2,8,8,8]
        weights=[F(1+(i*5)%9,43) for i in source]
        for seed in range(1,13):
            w=[F(((seed*min(i,N-i)+2)%13)-6,N) for i in range(N)]
            W=[sum(float(b)*cos(2*pi*k*i/N) for i,b in enumerate(w)) for k in range(N)]
            delta=[sum(float(p)*(cos(2*pi*y*h/N)-cos(2*pi*x*h/N))
                          for x,y,p in zip(source,target,weights)) for h in range(N)]
            direct=sum(float(x)*y for x,y in zip(w,delta))
            calc=sum(float(p)*(W[y]-W[x]) for p,x,y in zip(weights,source,target))
            # Atom zero is excluded from the modulus. Its location was not moved.
            bound=sum(float(p)*max(W[t%N]-W[x] for t in range(x-2,x+3))
                      for p,x in zip(weights,source) if x!=0)
            assert direct <= bound + 1.e-11
            worst=max(worst,abs(direct-calc))
            tests+=1
    assert worst<1.e-11
    print("frequency transfer identity and one-sided bound:",tests,"roundoff:",format(worst,'.3g'))


def check_window():
    def sinc(z):
        return sin(z)/z if z else 1
    def antideriv_real(w,t):
        if not w:
            return t*(1-t/2)
        return (1-t)*sin(w*t)/w - cos(w*t)/w**2
    worst=0
    checks=0
    for L in [1,4,23,50]:
        for xi in [0, .13, .3, 7*pi,11.3]:
            for y in [0, .13, 1.25, 4*pi]:
                x=(xi-y)*L
                integ=2*(antideriv_real(x,1)-antideriv_real(x,0))
                worst=max(worst,abs(integ-sinc(x/2)**2))
                checks+=1
    assert worst < 2.e-12
    print("continuous triangular window Fourier identities:",checks,"roundoff:",format(worst,'.3g'))


def check_finite_peaks():
    # A small illustrative detection grid, not the superexponential theoretical grid.
    centers=[F(-3,4),F(-3,8),F(0),F(3,8),F(3,4)]
    mass=[F(1,10),F(2,10),F(3,10),F(2,10),F(1,10)]
    def sinc(x):
        return sin(x)/x if x else 1.
    for L in [1024,2048,4096]:
        def val(x):
            return sum(a*sinc((x-y)*L/2)**2 for y,a in zip(centers,mass))
        center_hits=[]
        for i in range(-2*L,2*L+1):
            z=i/(2*L)
            if val(z)>.025:
                matches=[q for q in centers if abs(z-q)<L**-.5]
                assert len(matches)==1
                center_hits.append(matches[0])
        assert set(center_hits)==set(centers)
    print("finite peak separation with zero and related frequencies: passed on 3 toy grids")



def check_matrix_lift():
    # Rational boxes with exact harmonics and spurious near-relations at low precision.
    from itertools import combinations
    tests=0
    shifts=0
    bad=0
    for r in [2,3,4]:
        for indices in combinations(range(1,9),r):
            for u in [F(2,9),F(3,7),F(4,5)]:
                peaks=[i*u for i in indices]
                for k in range(-2,3):
                    width=F(1,2**18)
                    centers=[p+width*F(k*(-1)**q,3) for q,p in enumerate(peaks)]
                    # polytope O for a rank-one matrix A
                    left=max((v-width)/i for i,v in zip(indices,centers))
                    right=min((v+width)/i for i,v in zip(indices,centers))
                    assert left<=u<=right
                    witness=(left+right)/2
                    for j in range(1,r):
                        i0,ij=indices[0],indices[j]
                        assert abs(ij*peaks[0]-i0*peaks[j])<=2*(ij+i0)*width<u
                        assert ij*peaks[0]==i0*peaks[j]
                        assert abs(ij*witness-peaks[j])<=2*width
                    # Shift bound for W(x)=x^2/(1+x^2). Only residual mass contributes.
                    def freq(t):
                        return t*t/(1+t*t)
                    small=F(1,4096)
                    err=sum(freq(p)-freq(p) + small*(freq(p)-freq(p+width/6)) for p in peaks)
                    assert abs(err)<=r*small
                    shifts+=r
                    tests+=1
                # Every true boxed relation must fail on a clearly different final frequency.
                width=F(1,2**15)
                broken=list(peaks)
                broken[-1]+=u/10
                left=max((v-width)/i for i,v in zip(indices,broken))
                right=min((v+width)/i for i,v in zip(indices,broken))
                assert left>right
                bad+=1
    print("rational interval matrix tests:",tests,"lifted coordinates:",shifts,"infeasible boxes:",bad)
    # A nonzero relation can be as close as desired if the resolution hypothesis is dropped.
    for j in range(1,61):
        r=F(1,2**(j+1))
        q=[F(1),F(2)+r/2]
        assert abs(2*q[0]-q[1])<r and q[0]*2!=q[1]
    print("near but false integer relations verified: 60")



if __name__=='__main__':
    check_random_frequency()
    check_resonance()
    check_shift()
    check_window()
    check_finite_peaks()
    check_matrix_lift()
    print("PASS. Finite checks only.")
