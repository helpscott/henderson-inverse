"""Finite checks of the activation rule (52); this is a synthetic table.
All values and inequalities are rational. No thermodynamic claims follow.
"""
from fractions import Fraction as F
from itertools import product


def exhaust_updates():
    # All 12-bit Boolean sequences of possibly successful comparisons, first 3
    # caps over four rounds. Realize true/false by d=0 and d=1/l respectively.
    wins=0
    counts=0
    for flags in product((0,1), repeat=12):
        ms=[F(3,4),F(1,2),F(2,3)]
        active=[1,2,3]
        low=0
        for j in range(4):
            buf=[]
            for idx,f in enumerate(flags[3*j:3*j+3]):
                before=active[idx]
                gap=0 if f else F(1,before)
                if gap<F(1,active[idx]):
                    active[idx]+=1
                    buf.append((ms[idx],idx))
                    low+=before<=3
                assert active[idx]==idx+1+sum(flags[idx:3*j+idx+1:3])
            if buf:
                winner=min(buf)[1]
                assert flags[j*3+winner]
                assert not any(flags[j*3+i] and ms[i]<ms[winner] for i in range(3))
                wins+=1
            counts+=1
        assert low<=sum(range(1,4))
    print("all flag histories:",2**12,"update rounds:",counts,"with eligible caps:",wins)


def synthetic():
    # Consider the finite tables of nonnegative prefixes of (1/2,1/4,...).
    # Add one extra point with 1/2 of escaping mass and strictly lower cost.
    costs=[F(1,2**(k+1)) for k in range(25)]
    sizes=[sum((F(1,2**i)+F(1,4**i) for i in range(1,k+1)),F(0)) for k in range(25)]
    # The same cap may recur. Order by increasing denominator, not by value.
    caps=[F(i,j) for j in range(1,11) for i in range(1,2*j+1)]
    counts=list(range(1,len(caps)+1))
    eligible_history=[]
    rounds=160
    selected=[]
    for m in range(2,rounds+1):
        n=min(m,24)
        rows=list(zip(sizes[:n+1],costs[:n+1]))+[(sizes[n]+F(3,4),F(0))]
        eligible=[]
        for i in range(min(m,len(caps))):
            sub=[(c,p) for p,c in rows if p<=caps[i]]
            c,p=min(sub)
            if c<F(1,counts[i]):
                eligible.append((caps[i],i,c,p,counts[i]))
                counts[i]+=1
                eligible_history.append(i)
        if eligible:
            cap,idx,c,p,l=min(eligible)
            assert c<F(1,l) and p<=cap
            assert not any(z[0]<cap for z in eligible)
            selected.append((m,p,c))
    assert counts==[i+1+eligible_history.count(i) for i in range(len(caps))]
    assert len(selected)>100
    print("synthetic prefix tables:",rounds-1,"caps:",len(caps),"successful rounds:",len(selected))
    print("last selected penalty and gap (synthetic only):",str(selected[-1][1]),str(selected[-1][2]))



def test_weighted_means():
    from random import Random
    rng=Random(20261215)
    cells=0
    for n in range(1,13):
        for j in range(100):
            size=1+rng.randrange(10)
            r=[F(rng.choice([0,0,1,2,3,9]),9) for _ in range(size)]
            w=[F(rng.randrange(-10,11),13) if v else F(0) for v in r]
            z=[F(rng.randrange(-100,101),7) for _ in r]
            denom=sum(r)+F(size,n)
            def projected(x):
                return sum(v*a for v,a in zip(r,x))/denom
            gap=abs(projected(w)-projected(z))
            cost=sum(v*abs(a-b) for v,a,b in zip(r,w,z))
            assert gap*sum(r)<=cost
            assert gap<=F(n,size)*cost
            assert abs(projected(w))<=max(map(abs,w))
            cells+=1
    print("weighted-cell inequalities:",cells)


def test_ring_contractions():
    from random import Random
    rng=Random(32)
    tests=0
    # Periodic torus is not used. Extend by zero, average, and mask the interfaces.
    for size in [4,8,16]:
        for radius in [1,2,3]:
            howmany=3
            for trial in range(45):
                q=[F(rng.randrange(-13,14),7) for j in range(howmany*size)]
                def smooth(k):
                    if k%size<radius or size-1-k%size<radius:
                        return F(0)
                    return sum(q[k-radius:k+radius+1],F(0))/(2*radius+1)
                b=[smooth(k) for k in range(len(q))]
                c=[(b[k-k%2]+b[k-k%2+1])/2 for k in range(len(q))]
                u=[F(int(x*32),32) for x in c]
                for a,z in ((q,b),(b,c),(c,u)):
                    for k in range(0,len(q),size):
                        assert max(map(abs,z[k:k+size]))<=max(map(abs,a[k:k+size]))
                    assert sum(t*t for t in z)<=sum(t*t for t in a)
                    tests+=1
    print("ring and squared-norm contractions:",tests)



if __name__=="__main__":
    exhaust_updates()
    synthetic()
    test_weighted_means()
    test_ring_contractions()
    print('PASS. No infinite recurrence is inferred.')
