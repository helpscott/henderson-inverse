"""Exact finite tests of conditional factorization with shared inputs.
Only integer or rational arithmetic is used. There is no continuum limit here.
"""
from fractions import Fraction as Q
from itertools import product
from sys import flags
if flags.optimize:
    raise SystemExit("Rerun with assertions enabled.")

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def mul(a,b):
    # 1, u, v, uv with u^2=v^2=0
    x,y,z,t=a
    e,f,g,h=b
    return (x*e,x*f+y*e,x*g+z*e,x*h+y*g+z*f+t*e)

def inv(a):
    x,y,z,t=a
    return Q(1,x),-Q(y,x*x),-Q(z,x*x),Q(2*y*z-x*t,x**3)

def scaled(a,c):
    return tuple(x*c for x in a)

def sum4(items):
    out=(0,0,0,0)
    for item in items:out=add(out,item)
    return out

def prod(items):
    p=1
    for x in items:p*=x
    return p

def vec4(v,a,b):
    return (v,v*a,v*b,v*a*b)

def conditional_ring(m,L0):
    # Macro i owns X_{i*L0},...,X_{i*L0+L0-1}.
    # N_h uses TWO independent variables and crosses a macro cut.
    n=m*L0
    size=2**n
    base=[]
    pert=[]
    alltilt=[]
    marks=[]
    cells=[]
    for w in range(size):
        x=[(w>>i)&1 for i in range(n)]
        z=[x[i]+2*x[(i+1)%n] for i in range(n)]
        obs=[int(k==1 or k==3 or (k==2 and j%2)) for j,k in enumerate(z)]
        h=[(2+i%3)**obs[i] for i in range(n)]
        # The reference law has intra-block and inter-block dependence.
        B=prod(2+x[i]+x[(i+2)%n]*x[i]+obs[i]*obs[(i+1)%n] for i in range(n))
        F=prod(3-obs[i]*obs[(i+3)%n]+(i%2)*obs[i] for i in range(n))
        a=obs[L0-1]
        b=obs[2*L0-1]
        base.append(B)
        pert.append(B*F)
        alltilt.append(prod(h))
        cells.append(h)
        marks.append((a,b))
    Z0=sum(base)
    Z1=sum(pert)
    full=sum4(vec4(pert[w]*alltilt[w],*marks[w]) for w in range(size))
    real_target=scaled(full,Q(1,Z1))
    # Use the full zero-perturbation marginal on EACH single macro.
    bits=[(2**L0-1)<<(j*L0) for j in range(m)]
    marg=[]
    for b in bits:
        bins={}
        for w,B in enumerate(base):
            bins[w&b]=bins.get(w&b,0)+B
        marg.append({pin:Q(v,Z0) for pin,v in bins.items()})
    badself=badboundary=conditional=0
    for mask in range(1<<m):
        acts=[i for i in range(m) if mask>>i&1]
        E=sum(bits[i] for i in acts)
        inner=[i for i in range(n) if E>>i&1 and E>>((i+1)%n)&1]
        outside=[i for i in range(n) if i not in inner]
        cond={}
        bad_field={}
        for w in range(size):
            pin=w&E
            part=pert[w]*prod(cells[w][i] for i in outside)
            row=vec4(part,*marks[w])
            cond[pin]=add(cond.get(pin,(0,0,0,0)),row)
            lmb=prod(cells[w][i] for i in inner)
            if pin in bad_field:assert lmb==bad_field[pin]
            bad_field[pin]=lmb
        total=sum4(cond.values())
        Zp=scaled(total,Q(1,Z1))
        norm=inv(total)
        pre=(0,)*4
        wrongref=(0,)*4
        for pin,row in cond.items():
            p0=prod(marg[i][pin&bits[i]] for i in acts)
            density=p0*2**(L0*len(acts))
            # This is the exponential of the difference of conditional
            # and unconditional micro logs, relative to the independent law.
            relative=scaled(mul(row,norm),2**(L0*len(acts)))
            residual=scaled(relative,Q(1)/density)
            pre=add(pre,scaled(residual,p0*bad_field[pin]))
            wrongref=add(wrongref,scaled(relative,p0*bad_field[pin]))
            conditional+=1
        assert all(isinstance(v,Q) for v in mul(Zp,pre))
        assert mul(Zp,pre)==real_target,(mask,mul(Zp,pre),real_target,density)
        badself+=int(mul(Zp,wrongref)!=real_target)
        # Omitting the last cell of an active block without adding its field
        # back to the ordinary input must usually change the result.
        missed={i for i in outside if i//L0 in acts}
        wrong=sum4(vec4(pert[w]*prod(cells[w][i] for i in range(n) if i not in missed),*marks[w]) for w in range(size))
        badboundary+=int(wrong!=full)
    assert badself>=2**m-2 and badboundary==2**m-2
    print("FR13-FR16: %d macro blocks x %d independent binary cells; masks %d, conditional layers %d, four coefficients exact"%(m,L0,2**m,conditional))
    print("  reference double count detected on",badself,"masks; dropped boundary field detected on",badboundary)

def mark_warning():
    # U is uniform over m sites. The next strip shifts its output by 0 or m/2.
    # With two conditionally independent copies of that strip but common U,
    # the normalized product grows linearly; a single copy cannot hit both sites.
    for m in (4,8,16,32,128,1024):
        joint=duplicate=0
        for u in range(m):
            for a,b in product((0,m//2),repeat=2):
                x=(u+a)%m
                y=(u+b)%m
                joint+=(x==0 and x==m//2)
                duplicate+=(x==0 and y==m//2)
        assert joint==0
        assert Q(m*m*duplicate,4*m)==Q(m,2)
    print("FR8.1: shared-uniform negative control gives m/2, while one joint mark gives zero (m=4..1024)")

def budget():
    # Symbolic exponent inequalities when D tends to infinity, followed by R.
    cutoff,power,rho=4,2,12
    assert 1-cutoff+power<0
    assert 1-power<0
    assert 1-rho < -2*cutoff and 1-2*rho < -2*cutoff
    assert 3-21*Q(1,5)<-1
    for n in range(5,15):
        for mask in range(1<<n):
            bad={i for i in range(n) if mask>>i&1}
            active={i for i in range(n) if any((i+j)%n in bad for j in range(-2,3))}
            assert len(active)<=5*len(bad)
            for i in range(n):
                if i not in active or (i+1)%n not in active:
                    assert all((i+j)%n not in bad for j in (-1,0,1))
    print("FR5-FR7: 32736 circular bad-source patterns; all boundary and power budgets passed")

if __name__=="__main__":
    conditional_ring(4,2)
    conditional_ring(3,3)
    conditional_ring(5,2)
    mark_warning()
    budget()
    print("All finite conditional tests passed.")
