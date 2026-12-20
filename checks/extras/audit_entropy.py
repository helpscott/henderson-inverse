"""Enclose true four-site maximum entropies by feasible primal and dual witnesses.
Requires python-flint 0.9.0. No stopping claim about the infinite system.
"""
from flint import arb as R, arb_mat, ctx
from itertools import combinations
assert __debug__
ctx.prec=288
pairs=[(1<<a)+(1<<b) for a,b in combinations(range(4),2)]
feat=[[i.bit_count()]+[int((i&b)==b) for b in pairs] for i in range(16)]
theta=[R(i)/100 for i in (41,-90,55,-25,-70,30,-120)]
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def calc(t):
    w=[dot(t,x).exp() for x in feat]
    z=sum(w)
    p=[a/z for a in w]
    return z,p,[dot(p,u) for u in zip(*feat)]
z0,p0,obs=calc(theta)
H0=z0.log()-dot(obs,theta)
def maxent(targ):
    # Newton only finds a candidate.  No reliance on its numerical convergence rate.
    t=[a.mid() for a in theta]
    for j in range(10):
        z,p,m=calc(t)
        e=[x-y for x,y in zip(targ,m)]
        if all(abs(r)<R("1e-42") for r in e): break
        B=arb_mat([[sum(v*x[a]*x[b] for x,v in zip(feat,p))-m[a]*m[b]
                   for a in range(7)] for b in range(7)])
        step=B.solve(arb_mat([[r] for r in e]))
        t=[(a+step[i,0]).mid() for i,a in enumerate(t)]
    # Force feasibility *exactly* at the level of the expressions.
    # Two-site corrections each influence exactly one pair and the count by 2.
    for x,d in zip(pairs,e[1:]):
        p[x]+=d
    p[1]+=e[0]-2*sum(e[1:])
    p[0]+=-e[0]+sum(e[1:])
    assert all(x>0 for x in p) and 1 in sum(p)
    assert all(0 in dot(p,u)-v for u,v in zip(zip(*feat),targ))
    primal=-sum(x*x.log() for x in p)
    dual=z.log()-dot(targ,t)
    cert=primal.union(dual)
    assert cert.rad()<R('1e-67')
    return cert
def maxbox(v):
    # The maximum witness must dominate every competing interval.
    i=max(range(len(v)),key=lambda j:float(v[j]))
    assert all(x<v[i] for j,x in enumerate(v) if i!=j)
    return v[i],i+1
for scale in (100,1000,10000,100000):
    h=R(1)/scale
    widths=[]
    errors=[]
    for j in range(1,7):
        slopes=[]
        for a in (-h,h):
            dst=obs.copy()
            dst[j]+=a
            slopes.append((maxent(dst)-H0)/a)
        assert slopes[1]<-theta[j]<slopes[0]
        widths.append(slopes[0]-slopes[1])
        errors.append(abs((slopes[1]+slopes[0])/2+theta[j]))
    width,iw=maxbox(widths)
    error,ie=maxbox(errors)
    print('delta=2/'+str(scale),'max width',width.str(20),'pair',iw,
          'max midpoint error',error.str(20),'pair',ie)
assert R('7.91315154411e-10')<error<R('7.91315154413e-10')
print('48 primal/dual entropy brackets verified. Pair indexing is lexicographic from 1.')
