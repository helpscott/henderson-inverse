"""Exhaust every generating profile in the m=2 continuum table, field fixed at 1
in the forward calculation and *not* handed to the inverse. Distinct profiles
are enumerated once each. These are deterministic tests, not random samples.
Run next to check_continuum.py using Python with assertions enabled.
"""
from bisect import bisect
from collections import Counter
from decimal import Decimal as D, localcontext
from itertools import product
from check_continuum import build_table, BINS

def observations(q,factors):
    z=factors[4]
    weight=[factors[-v] for v in q]+[D(1)]
    jumps=[u-v for u,v in zip(weight,[D(0)]+weight)]
    # z sum d_j exp(-p a_j)/p is decreasing, even with signed jumps.
    def residual(p):
        u=(-p/4).exp()
        return z*u**4*sum(c*u**i for i,c in enumerate(jumps))-p
    a,b=D(".25"),D(4)
    assert residual(a)>0>residual(b)
    for _ in range(114):
        p=(a+b)/2
        if residual(p)>0: a=p
        else: b=p
    p=(a+b)/2
    u=(-p/4).exp()
    mean=z*sum(c*u**j*(1+p*j/4) for c,j in zip(jumps,BINS))/(p*p)
    rho=1/mean
    # On [1,4], the first renewal term is sufficient for the data core b_2.
    assert z*min(weight)*(-4*max(p-1,D(0))).exp()>rho
    k=[rho*z*weight[j-4]*(u**j-u**(j+1))/p for j in range(4,8)]
    return rho,k,p

def compress(table):
    # For each q, p(y,q)-y*rho is minimized by locating the two
    # consecutive secant slopes bracketing rho on the field grid.
    profiles={}
    for q,t,p,pen in table:
        if q not in profiles:
            profiles[q]=([],[],pen)
        ts,ps,_=profiles[q]
        ts.append(t)
        ps.append(p)
    out=[]
    for q,(ts,ps,pen) in profiles.items():
        slopes=[(b-a)*4 for a,b in zip(ps,ps[1:])]
        assert all(a<b for a,b in zip(slopes,slopes[1:]))
        out.append((q,ts,ps,slopes,pen))
    assert len(out)==625
    return out

def winners(views,rho,k,brute=False):
    best=[[],[]]
    for q,ts,ps,slopes,reg in views:
        j=bisect(slopes,rho)
        energy=sum(i*x for i,x in zip(q,k))/4
        # Include the nearest competitor for the runner-up gap.
        if brute:
            chosen=range(len(ts))
        else:
            neighbors=[r for r in (j-1,j+1) if 0<=r<len(ts)]
            chosen=(j,min(neighbors,key=lambda i:ps[i]-ts[i]*rho))
        for r in chosen:
            score=ps[r]-ts[r]*rho+energy
            best[0].append((score,q,ts[r]))
            best[1].append((score+reg/1000,q,ts[r]))
    result=[]
    for x in best:
        x.sort()
        assert x[0][0]<x[1][0]
        result.append((x[0][1],x[0][2],x[1][0]-x[0][0]))
    return result

def main():
    with localcontext() as context:
        context.prec=46
        factors={j:(D(j)/4).exp() for j in range(-2,5)}
        d={q:observations(q,factors) for q in product(range(-2,3),repeat=4)}
        print("All 625 grid profiles generated at field 1; field not supplied to inverse.")
        ps=[t[-1] for t in d.values()]
        print(f"Renewal parameter range: [{min(ps):.6f}, {max(ps):.6f}]")
        for periodic in (False,True):
            with localcontext() as extra:
                extra.prec=65
                views=compress(build_table(periodic))
            report=[Counter(),Counter()]
            gaps=[D(1),D(1)]
            for i,(truth,(rho,k,_)) in enumerate(d.items()):
                win=winners(views,rho,k)
                if i%125==0 or i==624:
                    assert win==winners(views,rho,k,True)
                for j,(out,y,gap) in enumerate(win):
                    report[j]['all']+=int(out==truth and y==1)
                    report[j]['pair']+=int(out==truth)
                    report[j]['field']+=int(y==1)
                    report[j]['pair error in quarters']+=sum(abs(a-b) for a,b in zip(out,truth))
                    report[j]['field error']+=abs(y-1)
                    gaps[j]=min(gaps[j],gap)
            for j,R in enumerate(report):
                assert gaps[j]>D("1e-20")
                print("periodic" if periodic else "free",f"lambda={j/1000:.3f}:",
                      f"exact pair+field {R['all']}/625, pair {R['pair']}, field {R['field']};",
                      f"pair L1 mean {R['pair error in quarters']/5000:.6f},",
                      f"field MAE {R['field error']/625:.6f}, min gap {gaps[j]:.3E}")

if __name__=="__main__":
    main()
