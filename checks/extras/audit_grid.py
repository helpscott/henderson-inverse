"""Independent alternative partition sums and full-grid check for the 64-page kit.
Run with Python 3.12, numpy 2.3.5, python-flint 0.9.0, and original grid.csv.
No code from either submitted program is imported.  See assessment-zh.md.
"""
import csv, itertools, math, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
from flint import arb, ctx

assert __debug__
ctx.prec=224
S=10**16
POTS=list(itertools.product(range(-2,3),repeat=4))
CAND=[(*u,t) for u in POTS for t in range(-8,9)]
EXP={i:(arb(i)/4).exp() for i in range(-80,81)}
CSV=Path(sys.argv[1] if len(sys.argv)>1 else 'grid.csv')
with CSV.open() as stream:
    DATA=list(csv.reader(stream))[1:]
assert len(DATA)==625

def to_int(a):
    b=a*S
    z=int((b+arb(1)/2).floor().unique_fmpz())
    assert abs(b-z)<1 and abs(z)<10*S
    return z

def observed(u):
    # Integrate the exponential measure using boundary fluxes at quarter-grid knots.
    levels=[EXP[4-j] for j in u]+[EXP[4]]
    jump=[levels[0]]+[y-x for x,y in zip(levels,levels[1:])]
    def B(p):
        x=(-p/4).exp()
        return [x**j for j in range(4,9)]
    def H(p):
        return sum(c*b for c,b in zip(jump,B(p)))-p
    lo,hi=arb(1)/4,arb(4)
    assert H(lo)>0 and H(hi)<0
    for _ in range(112):
        m=(lo+hi)/2
        test=H(m)
        if test>0: lo=m
        else:
            assert test<0
            hi=m
    p=lo.union(hi)
    b=B(p)
    # -d/dp [sum jump*exp(-p*s)/p] at the root.
    rho=p/(1+sum(arb(4+i)*c*x/4 for i,(c,x) in enumerate(zip(jump,b))))
    # Check b_2 vanishes for 1<=|h|<4, the entire relevant window.
    assert (arb(1)/2-4*max(arb(0),hi-1)).exp()>rho
    return [rho]+[rho*levels[i]*(b[i]-b[i+1])/p for i in range(4)]

def coeffs(u):
    # All nearest gaps, including the entire tail, are cut into quarter units.
    # Integer dynamic program for (sum_{j>=4} x^j y^{v_j})^g mod x^33.
    state={(0,0):1}
    bfree=[arb(8)]  # n=1
    bper=[arb(8)]   # n=1 only the circular gap 8 occurs
    for g in range(1,8):
        out=defaultdict(int)
        for (k,j),c in state.items():
            for h in range(4,33-k):
                out[k+h,j+(u[h-4] if h<8 else 0)]+=c
        state=out
        # Integrate out [0,1)^g residuals in quarter coordinates.
        for periodic in [False,True]:
            n=g if periodic else g+1
            if periodic and n==1: continue
            degree=n-1 if periodic else n
            num=defaultdict(int)
            kernel={s:sum((-1)**j*math.comb(g,j)*max(0,32-s-j)**degree
                           for j in range(g+1)) for s in range(4*g,33)}
            assert min(kernel.values())>=0
            for (k,j),c in state.items():
                num[j]+=c*kernel[k]*(32 if periodic else 1)
            # Check total available ordered volume at zero energy.
            assert sum(num.values())==4**n*(8*(8-n)**(n-1) if periodic else (9-n)**n)
            val=sum(c*EXP[-j] for j,c in num.items())/(4**n*math.factorial(n))
            (bper if periodic else bfree).append(val)
    assert len(bfree)==8 and len(bper)==7
    return bfree,bper

def pressure(c,t):
    return (1+sum(v*EXP[n*t] for n,v in enumerate(c,1))).log()/8-1

def main():
    obs=[observed(u) for u in POTS]
    for row,d,u in zip(DATA,obs,POTS):
        assert tuple(int(4*float(x)) for x in row[:5])==(*u,4)
        assert all(abs(a-arb(b))<arb(1)/2000000 for a,b in zip(d,row[5:10]))
    sets=[coeffs(u) for u in POTS]
    print('Independent 224-bit full-grid audit. Units for scores = 1/(4*10^16).')
    # 4S times score. 20 units per score is a strict conservative error.
    # Worst possible sum of absolute terms is below (4+8+8)*10*S+S.
    assert 201*S < 2**63 and 4*S%32000==0
    obs_i=np.array([[to_int(a) for a in d] for d in obs],dtype=np.int64)
    lin=np.array([[-t,*u] for *u,t in CAND],dtype=np.int64)
    pen=[(32*max(map(abs,u))+sum(a*a for a in u))*(4*S//32000) for *u,t in CAND]
    assert min(pen)>=0 and max(pen)<S
    pen=np.array(pen,dtype=np.int64)
    tot=0
    for bd in [0,1]:
        ps=[pressure(v[bd],t) for v in sets for t in range(-8,9)]
        mat=obs_i@lin.T + 4*np.array([to_int(a) for a in ps],dtype=np.int64)
        for lam in [0,1]:
            matches=0
            smallest=10**40
            narrow=0
            for j,row in enumerate(DATA):
                v=mat[j]+lam*pen
                tot+=len(v)
                offset=10+6*(2*bd+lam)
                i=int(np.argmin(v))
                assert all(abs(4*arb(x)-q)<arb(1)/10**7 for x,q in zip(row[offset:offset+5],CAND[i]))
                matches+=int(CAND[i]==(*POTS[j],4))
                d=v-v[i]
                d[i]=2**62
                smallest=min(smallest,int(d.min())-40)
                assert d.min()>40
                floor=int(row[offset+5])
                # Test every non-winning entry against the CSV gap, not just the runner-up.
                for h in np.flatnonzero(d<=40+floor*(4*S//10**10)):
                    h=int(h)
                    narrow+=1
                    delta=ps[h]-ps[i]+sum(a*int(b) for a,b in zip(obs[j],lin[h]-lin[i]))/4
                    delta+=arb(int(pen[h]-pen[i]))*lam/(4*S)
                    assert delta*10**10>floor
            assert matches==[0,0,625,600][2*bd+lam]
            print('periodic',bd,'lambda',lam/1000,'matches',matches,'min gap >',smallest,'/(4*10^16)','extra balls',narrow)
    assert tot==26562500
    print('All',tot,'scores, 2500 winners, and 2500 individual CSV gap bounds verified.')
if __name__=='__main__': main()
