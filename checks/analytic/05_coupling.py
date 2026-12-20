"""Independent checks of AC4, AC6 and of the finite hard-rod constant mode.
Enumeration is over labelled half edges. The continuous hard-rod integrals
use the simplex volume, not an estimator from a trajectory.
"""
from sys import flags
from math import factorial
from flint import arb,ctx
if flags.optimize:
    raise SystemExit("Rerun with assertions enabled.")
ctx.prec=192

def generate(ends,matching):
    if not ends:
        yield matching
        return
    a=ends[0]
    for j,b in enumerate(ends[1:],1):
        matching[a],matching[b]=b,a
        yield from generate(ends[1:j]+ends[j+1:],matching)

def count(m,path):
    # Pairs (0,1),(2,3),... are the fixed action bonds.
    # If path=True, the last two tokens are the observed endpoints.
    n=2*m+2*int(path)
    c=0
    total=0
    for mate in generate(tuple(range(n)),[None]*n):
        total+=1
        if path:
            value=mate[2*m]
            used=0
            while value<2*m:
                used+=1
                value=mate[value^1]
            assert value==2*m+1
            c+=int(used==m)
        else:
            value=mate[1]
            used=1
            while value!=0:
                used+=1
                value=mate[value^1]
            c+=int(used==m)
    target=2**m*factorial(m) if path else 2**(m-1)*factorial(m-1)
    assert c==target
    return c,total

def zero_mode(L,g):
    # Unit rods on a circle. Delta exponent keeps the exact diagonal.
    d=arb(1)/3
    p=d/(1-d)
    t=p+p.log()
    chi=d*(1-d)**2
    Z=arb(1)
    M1=arb(0)
    M2=arb(0)
    for n in range(1,L):
        term=L*arb(L-n)**(n-1)/arb.fac_ui(n)
        term*= (t*n+g*(arb(n*n)/(2*L)-d*n)).exp()
        Z+=term
        M1+=term*n
        M2+=term*n*n
    scaled=Z.log()-L*(p-g*d*d/2)
    D=-(1-chi*g).log()/2
    resp=(M2/Z-(M1/Z)**2)/L
    return scaled-D,resp-chi/(1-chi*g)

if __name__=="__main__":
    for m in range(1,8):
        print("m =",m,"cycle (connected,total) =",count(m,False),"; path =",count(m,True) if m<=6 else "not enumerated")
    for g in (1,4,6):
        last=None
        for L in (96,384,1536,6144,24576):
            a,b=zero_mode(L,g)
            assert a.is_finite() and b.is_finite()
            if last is not None:
                assert abs(a)<abs(last[0]) and abs(b)<abs(last[1])
            print("g =",g,"L = %5d"%L,"logZ - bulk - D =",a.str(13),"; susceptibility - prediction =",b.str(13))
            last=a,b
        assert abs(a)<arb("0.002") and abs(b)<arb("0.01")
    print("All finite coupling checks passed.")
