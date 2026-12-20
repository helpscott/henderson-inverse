"""Finite examples for Chapters 13 and 14. Standard library only."""
from itertools import product
from math import exp, log, fsum, isclose, comb
from fractions import Fraction as F


def near(a, b, eps=2e-12):
    assert isclose(a, b, abs_tol=eps, rel_tol=eps), (a, b)


def kl(p, q):
    return fsum(a*(log(a)-log(b)) for a,b in zip(p,q) if a)


def gibbs(x):
    m = max(x)
    z = fsum(exp(t-m) for t in x)
    return [exp(t-m)/z for t in x], m+log(z)


def entropy(p):
    return -fsum(x*log(x) for x in p if x)


def verify_conditional():
    # Exact enumeration in place of Monte Carlo.
    # The nearest exterior location (index 0) appears with probability 1.
    # It forbids simultaneous occupation of the first interior site.
    xin = list(product(range(2),repeat=3))
    ext = list(product(range(2),repeat=4))
    ps = [F(1), F(1,2), F(1,4), F(1,8)]
    links = [[.2,-.3,.4], [-.7,.25,-.11],[.3,.8,.012],[-.1,.9,-.05]]
    count = 0
    for lam in (-1.75,-1,-.4,0,.15,.97,2.4):
        joint, means, marg, field = {},{},{},{}
        for y in ext:
            h = [sum(lam*links[j][i]*y[j] for j in range(1,4)) for i in range(3)]
            field[y] = h
            w = [0. if y[0]*x[0] else
                 exp(sum((.2-lam*links[0][i]*y[0]-h[i])*x[i] for i in range(3))
                      +.81*x[0]*x[1]-.7*x[1]*x[2]+.2*sum(y)) for x in xin]
            marg[y] = fsum(w)
            joint[y] = [v/marg[y] for v in w]
            means[y] = [fsum(x[i]*p for x,p in zip(xin,joint[y])) for i in range(3)]
        den = fsum(marg.values())
        marg = {y:p/den for y,p in marg.items()}
        mix = [fsum(marg[y]*joint[y][i] for y in ext) for i in range(len(xin))]
        mi = fsum(marg[y]*kl(joint[y],mix) for y in ext)
        got, res, cap = 0., 0., 0.
        for z in ext:
            def keep(y):
                p = F(1)
                for r,s,q in zip(y,z,ps):
                    p *= (q if s else 1-q) if r else (1-s)
                return p
            weights = {y:float(keep(y))*marg[y] for y in ext if keep(y)}
            mass = fsum(weights.values())
            if not mass:
                continue
            law = [fsum(weights[y]*joint[y][i] for y in weights)/mass for i in range(len(xin))]
            got += mass*kl(law,mix)
            r0 = fsum(weights[y]*kl(joint[y],law) for y in weights)
            inter, pair = 0., 0.
            for y in weights:
                for yp in weights:
                    assert y[0] == yp[0]
                    w = weights[y]*weights[yp]/mass
                    pair += w*kl(joint[y],joint[yp])
                    inter += .5*w*fsum((means[y][i]-means[yp][i])*(field[yp][i]-field[y][i])
                                           for i in range(3))
                    count += 1
            near(pair,inter)
            assert pair+1e-12 >= r0
            cap += pair
            res += r0
        near(got+res,mi)
        assert cap+1e-12 >= res
    print("conditional KL pairs and MI decompositions:", count, 7)


def sampling():
    p = (F(1),F(1,2),F(1,4),F(1,8))
    w = (F(3,7),F(1,2),F(-4,5),F(-1,91))
    masks = list(product((0,1),repeat=4))
    cnt = 0
    for y in masks:
        mu = sum(a*b for a,b in zip(y,w))
        var = sum(a*b*b*(1-c)/c for a,b,c in zip(y,w,p))
        s0,s1,s2=F(0),F(0),F(0)
        for z in masks:
            mass = F(1)
            for q,r in zip(p,z):
                mass *= q if r else 1-q
            estimate = sum(a*b*r/q for a,b,r,q in zip(y,w,z,p))
            s0 += mass
            s1 += mass*estimate
            s2 += mass*(estimate-mu)**2
            cnt+=1
        assert (s0,s1,s2)==(1,mu,var)
    print("rational inverse probability cases:",cnt)


def logpartition():
    # Uniform finite reference used solely to check the identity and sign in (66).
    trial = list(product((0,1),repeat=5))
    p,_ = gibbs([.3*x[0]*x[1]*x[2]-.5*x[0]*x[3]+.14*sum(x) for x in trial])
    base = [1/len(p)]*len(p)
    h = kl(p,base)/5
    cnt=0
    for a,b,K in product((-.8,0.,.25,.9),(-.2,.14,.3),range(6)):
        t = [a*sum(x)-b*comb(sum(x),2) for x in trial]
        u = [t0 if sum(x)<=K else 0. for x,t0 in zip(trial,t)]
        q, lz = gibbs(u)
        U = (lz-log(len(p))-fsum(x*y for x,y in zip(t,p)))/5
        theta = fsum((x-y)*z for x,y,z in zip(u,t,p))/5
        near(U,kl(p,q)/5-h+theta)
        cnt+=1
    print("truncated log-partition identities:",cnt)


def mixture():
    p1 = (1/4,1/2,3/4)
    p2 = (.5-(1/24)**.5,.5+(1/24)**.5)
    for a in (1,2):
        near(sum(x**a for x in p1)/len(p1),sum(x**a for x in p2)/len(p2))
    gap = entropy(p2)-sum(entropy((x,1-x)) for x in p1)/3
    assert gap>0
    for v in (2,7,18,29,64,128,256,512,1024):
        def weights(pp):
            return [fsum(t**k*(1-t)**(v-k)*comb(v,k) for t in pp)/len(pp)
                    if v<256 else fsum(exp(k*log(t)+(v-k)*log(1-t)+log(comb(v,k))) for t in pp)/len(pp)
                    for k in range(v+1)]
        def hseq(w):
            return entropy(w)+fsum(a*log(comb(v,k)) for k,a in enumerate(w))
        wa, wb = weights(p1), weights(p2)
        near(fsum(wa),1)
        near(fsum(wb),1)
        ha,hb = hseq(wa), hseq(wb)
        assert (hb-ha)/v + 2.e-12 >= gap-log(3)/v
        q,_ = gibbs([log(comb(v,k))+.08*k-.06*k*k/v for k in range(v+1)])
        near(kl(wa,q)/v,kl(wb,q)/v+(hb-ha)/v)
    print("pair-equivalent mixture checks: 9; positive entropy gap per site:",format(gap,'.12f'))


if __name__ == "__main__":
    verify_conditional()
    sampling()
    logpartition()
    mixture()
    print("PASS. Finite illustrative laws only.")
