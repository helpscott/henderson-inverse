"""A whole continuum stage of (43), m=2. Free and periodic. No spatial quadrature.

Rod centers live in an interval of length 8. A unit exclusion means n<=8
almost surely, so the nominal count cap 8**4 does not alter the sum. On
allowed displacements the table has four free bins of width 1/4. The A bound
is 4*max(abs(q))<=2. At forbidden displacements assign zero: replacing those
entries by zero changes no statistical term and never increases the penalty.
All 5**4 * 17 distinct pair/field candidates are evaluated at 65 digits.
An independent positive decomposition checks each of the eight count sectors
of every potential. The grid integrals are exact formulas, numerically evaluated.
"""
from decimal import Decimal as D, localcontext
from itertools import product
from math import factorial, comb

BINS=tuple(range(4,9))  # lower endpoints in quarters
N=range(1,9)
def data(contact):
    # Infinite-volume renewal law f(x) = z exp(-x-v(x)), pressure parameter 1.
    # The inverse is passed only rho and four integrals of the ordered k.
    mass=[]
    mean=[]
    for j,u in zip(BINS,contact+(0,)):
        a=D(j)/4
        b=a+D(".25")
        left=(-a-D(u)/4).exp()
        right=(-b-D(u)/4).exp() if j<8 else D(0)
        mass.append(left-right)
        mean.append((a+1)*left-(b+1)*right)
    z=1/sum(mass)
    rho=1/(z*sum(mean))
    # k>=rho*f, so r=1 for all x>=1 for these test inputs. On [1,2), k=rho*f.
    assert z*(-D(max(0,max(contact)))/4).exp()>rho
    return z.ln(),rho,tuple(rho*z*x for x in mass[:4])

def sectors(steps,periodic):
    # Gap weight is sum_j jump_j * indicator{gap >= j/4}.
    # Use convolution in the sum of the lower endpoints. A slack simplex
    # integral contributes (8-sum endpoints)_+**n / n!.
    a=list(steps)+[D(1)]
    diff=[u-v for u,v in zip(a,[D(0)]+a)]
    poly={0:D(1)}
    values=[]
    for n in N:
        den=D(factorial(n)*4**n)
        if not periodic:
            values.append(sum(v*(32-k)**n for k,v in poly.items())/den)
        nxt={}
        for k,v in poly.items():
            for j,c in zip(BINS,diff):
                if k+j<32:
                    nxt[k+j]=nxt.get(k+j,D(0))+v*c
        poly=nxt
        if periodic:
            # Ring integral: there are n directed gaps; anchor factor 8/n.
            values.append(sum(v*32*(32-k)**(n-1) for k,v in poly.items())/den)
    return values

def positive_cells(periodic):
    # Independent enumeration by *counts* of gaps in the five disjoint bins.
    # All but the final gap bin have width one quarter. Inclusion-exclusion
    # on this width uses integers, before multiplying in Boltzmann factors.
    grouped=[[] for n in N]
    for x in product(range(8),repeat=5):
        n=sum(x)+1-int(periodic)
        if n<1 or n>8: continue
        slack=32-sum(i*j for i,j in zip(BINS,x))
        if slack<=0: continue
        w=sum(x[:4])
        power=n-int(periodic)
        vol=sum((-1)**k*comb(w,k)*(slack-k)**power for k in range(w+1) if slack>k)
        assert vol>=0
        mult=factorial(sum(x))
        for i in x: mult//=factorial(i)
        coeff=D(vol*mult*(32 if periodic else 1))/(factorial(n)*4**n)
        grouped[n-1].append((x[:4],coeff))
    return grouped

def second_eval(q,grouped,exp4):
    return [sum(c*exp4[-sum(i*j for i,j in zip(x,q))] for x,c in layer)
            for layer in grouped]

def build_table(periodic):
    exp4={j:(D(j)/4).exp() for j in range(-64,65)}
    cells=positive_cells(periodic)
    table=[]
    for q in product(range(-2,3),repeat=4):
        z=sectors([exp4[-i] for i in q],periodic)
        check=second_eval(q,cells,exp4)
        assert all(abs(u-v)<D('1e-54') and u>=0 for u,v in zip(z,check))
        if not any(q):
            assert all(abs(u-D(8*(8-n)**(n-1) if periodic else (9-n)**n)/factorial(n))<D("1e-57") for n,u in zip(N,z))
        A=D(max(map(abs,q)))
        norm2=sum(i*i for i in q)*D(1)/32  # two orientations, width 1/4
        for t in range(-8,9):
            pressure=(1+sum(x*exp4[n*t] for n,x in zip(N,z))).ln()/8-1
            table.append((q,D(t)/4,pressure,A+norm2))
    return table

def invert(table,rho,k,penalty):
    candidates=[]
    for q,y,p,reg in table:
        energy=sum(j*x for j,x in zip(q,k))/4
        score=p-y*rho+energy+penalty*reg
        candidates.append((score,y,q))
    candidates.sort()
    assert candidates[1][0]-candidates[0][0]>D("1e-16")
    score,y,q=candidates[0]
    return score,y,q,candidates[1][0]-score

def show(q):
    return "(" + ",".join(f"{float(j/4):+.2f}" for j in q) + ")"

def check(periodic):
    with localcontext() as context:
        context.prec=65
        table=build_table(periodic)
        assert len(table)==10625
        print("Periodic" if periodic else "Free","continuum stage m=2, interval length 8: 10625 pair/field candidates.")
        print("5000 sector integrals agree with independent positive decompositions.")
        for contact in ((0,0,0,0),(2,-1,1,-2),(-1,1,0,-1)):
            t,rho,k=data(contact)
            print(f"Input q={show(contact)}, t={t:.7f}, rho={rho:.7f}")
            for penalty in (D(0),D("0.001")):
                score,y,q,gap=invert(table,rho,k,penalty)
                print(f"  lambda={penalty:.3f} recovered q={show(q)}, y={y:.2f}, F+penalty={score:.9f}, next gap={gap:.3E}")

if __name__=="__main__":
    check(False)
    check(True)
