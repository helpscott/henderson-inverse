"""Finite rational checks for W. No numerical test below addresses the thermodynamic limit."""
from fractions import Fraction as F
from itertools import product, combinations
from random import Random


def multiply(xs):
    t=F(1)
    for x in xs:
        t*=x
    return t


def two_labels():
    # Finite restrictions of two Bernoulli mixtures with exactly the same pairs.
    r=F(1,2)
    B=F(1,8)
    n=6
    cnt=0
    for j in range(11,42):
        a=F(j*j-1,j*j+1)
        d=F(2*j,j*j+1)*B
        assert a*a+(d/B)**2==1
        total={}
        for z,u in product([-1,1],repeat=2):
            old=r+z*B
            new=r+a*z*B+u*d
            birth=max(0,new-old)/(1-old)
            death=max(0,old-new)/old
            assert 0<=birth<=1 and 0<=death<=1
            q=old*(1-death)+(1-old)*birth
            assert q==new
            for bits in product([0,1],repeat=n):
                total[bits]=total.get(bits,0)+q**sum(bits)*(1-q)**(n-sum(bits))/4
        assert a*B+d>B
        assert sum(total.values())==1
        for i in range(n):
            assert sum(v for b,v in total.items() if b[i])==r
        for i,k in combinations(range(n),2):
            assert sum(v for b,v in total.items() if b[i] and b[k])==r*r+B*B
            cnt+=1
    print("unchanged Bernoulli two-point entries:",cnt)


def solve(mat, rhs):
    n=len(rhs)
    a=[list(row)+[r] for row,r in zip(mat,rhs)]
    for i in range(n):
        assert a[i][i]!=0
        a[i]=[x/a[i][i] for x in a[i]]
        for k in range(n):
            if k!=i:
                q=a[k][i]
                a[k]=[x-q*y for x,y in zip(a[k],a[i])]
    return [row[n] for row in a]


def exit_check():
    rng=Random(73746)
    count=0
    for sample in range(80):
        n=8
        t=[[F(0) for i in range(n)] for k in range(n)]
        for i,k in combinations(range(n),2):
            t[i][k]=t[k][i]=F(rng.randrange(7),110)
        assert max(map(sum,t))<F(1,2)
        w=[F(rng.randrange(10),30) for i in range(n)]
        def occupy(u,h):
            return solve([[F(i==k)-t[k][i] for k in range(h)] for i in range(h)],u[:h])
        def stop(u,h):
            z=occupy(u,h)
            return [F(0)]*h+[u[i]+sum(z[k]*t[k][i] for k in range(h)) for i in range(h,n)]
        v=w
        g=occupy(w,n)
        used=F(0)
        for h in (2,4,6,7):
            used+=sum(v[:h])
            v=stop(v,h)
            assert v==stop(w,h)
            assert all(0<=x<=y for x,y in zip(v,g))
            assert used<=sum(g)
            count+=1
    print("nested first-exit identities:",count)


def cap_checks():
    rng=Random(312463)
    bits=list(product((0,1), repeat=6))
    # Include a final exterior label that is never integrated out.
    count=0
    for sample in range(50):
        probs={b:F(rng.randrange(1,100)) for b in bits}
        total=sum(probs.values())
        probs={b:p/total for b,p in probs.items()}
        def av(x,i):
            w={}
            z={}
            for b,p in probs.items():
                a=b[i:]
                w[a]=w.get(a,0)+p
                z[a]=z.get(a,0)+p*x[b]
            return {b:z[b[i:]]/w[b[i:]] for b in bits}
        a={b:F(rng.randrange(7),6) for b in bits}
        h=a.copy()
        c=F(1)
        for i in range(1,6):
            cc=F(1,2)+F(1,2**(i+1))
            m=av(a,i)
            assert m==av(h,i)
            prevdef=av({b:c-h[b] for b in bits},i)
            updated={b:a[b]*cc/max(cc,m[b]) for b in bits}
            assert all(0<=updated[b]<=a[b] for b in bits)
            h=av(updated,i)
            for b in bits:
                assert h[b]==min(cc,m[b])
                assert cc-h[b]==max(0,prevdef[b]-(c-cc))
                count+=1
            a=updated
            c=cc
    print("conditional deficit identities:",count)


def matching():
    # Exhaust all independently marked edges, then delete all collisions.
    n=5
    edges=list(combinations(range(n),2))
    b=[F(i+1,1000) for i in range(len(edges))]
    p=[2*x for x in b]
    pi=[F(0)]*len(edges)
    for z in product([0,1],repeat=len(edges)):
        prob=multiply(q if h else 1-q for h,q in zip(z,p))
        for i,e in enumerate(edges):
            if z[i] and all(not z[k] or not set(f).intersection(e) for k,f in enumerate(edges) if k!=i):
                pi[i]+=prob
    tests=0
    for i,e in enumerate(edges):
        assert pi[i]>=b[i]
        assert pi[i]==p[i]*multiply(1-p[k] for k,f in enumerate(edges) if k!=i and set(e).intersection(f))
        for j in range(-5,6):
            f=F(j,5)*b[i]
            pair={(x,y):(1+x*y*f/pi[i])/4 for x,y in product([-1,1],repeat=2)}
            assert min(pair.values())>=0
            assert sum(pair.values())==1
            assert pair[1,1]+pair[1,-1]==F(1,2)
            assert sum(x*y*t for (x,y),t in pair.items())*pi[i]==f
            tests+=1
    print("signed matching checks:",tests)


def chord():
    tests=0
    for j in range(1,11):
        lam=F(1,2**(j+1))
        for n in range(2,34):
            z=F(1,n)
            for i in range(1,n):
                x=F(i,n)
                eps=lam*z*z/8
                for f,g,h in product([-eps,eps],repeat=3):
                    diff=-lam*x*x/2+f-(1-x)*g-x*(h-lam/2)
                    assert diff>=lam*z*z/4
                    tests+=1
    print("open chord margins:",tests)


def reveal():
    # Exhaustive multilinear derivative, with arbitrary set function.
    # The exact identities precede information monotonicity in (W75).
    rng=Random(12871)
    tests=0
    for n in range(1,9):
        p=[F(rng.randint(1,31),31) for _ in range(n)]
        f=[F(rng.randint(-200,200),101) for _ in range(2**n)]
        for u in [F(t,11) for t in range(12)]:
            dp=F(0)
            direct=F(0)
            for s in range(2**n):
                weights=[u*p[i] if s>>i&1 else 1-u*p[i] for i in range(n)]
                for i in range(n):
                    a=p[i]*multiply(weights[:i]+weights[i+1:])
                    dp+=f[s]*(a if s>>i&1 else -a)
                    if not s>>i&1:
                        direct+=a*(f[s|1<<i]-f[s])
            assert dp==direct
            tests+=1
    print("independent reveal derivatives:",tests)


def redraw():
    # First coordinate of a pair and conditionally re-drawn
    # second coordinate. Both tags are formed through different channels.
    rng=Random(77881)
    tests=0
    def prob(d):
        w=[rng.randint(1,24) for _ in range(d)]
        return [F(k,sum(w)) for k in w]
    for _ in range(125):
        n=4
        I=range(n)
        v=prob(n*n)
        a=[prob(2) for _ in I]
        b=[prob(2) for _ in I]
        joint={(x,y,s,t):v[x*n+y]*a[x][s]*b[y][t] for x,y,s,t in product(I,I,range(2),range(2))}
        for s,t in product(range(2),range(2)):
            jmass=sum(joint[x,y,s,t] for x,y in product(I,I))
            pi=sum(joint[x,y,s,h] for x,y,h in product(I,I,range(2)))
            pj=sum(joint[x,y,h,t] for x,y,h in product(I,I,range(2)))
            ux=[sum(joint[x,y,s,h] for y,h in product(I,range(2)))/pi for x in I]
            uy=[sum(joint[x,y,h,t] for x,h in product(I,range(2)))/pj for y in I]
            f=[0,1,3,4]
            g=[2,5,1,3]
            mid=sum(joint[x,y,s,t]*f[x]*g[z]*uy[z] for x,y,z in product(I,I,I))
            assert mid==sum(joint[x,y,s,t]*f[x] for x,y in product(I,I))*sum(g[z]*uy[z] for z in I)
            end=sum(f[x]*g[z]*uy[z]*ux[x]*jmass for x,z in product(I,I))
            assert end==jmass*sum(g[z]*uy[z] for z in I)*sum(f[x]*ux[x] for x in I)
            tests+=1
    print("independent redraw identities:",tests)



if __name__=="__main__":
    two_labels()
    exit_check()
    cap_checks()
    matching()
    chord()
    reveal()
    redraw()
    print("finite checks passed")
