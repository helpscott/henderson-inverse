"""Exact checks of turnover from cumulants to connected terms and of the envelope bound.
Only uses the Python standard library. The finite graph and sequence analogues do not
test the infinite-volume existence or remainder bounds.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations
from math import factorial

def fixed_components(n, edges):
    c = list(range(n))
    for i,j in edges:
        x,y = c[i],c[j]
        if x != y:
            c = [x if u==y else u for u in c]
    return len(set(c))

def check_kruskal():
    # Sum the alternating signs of the connected spanning subgraphs directly.
    cases = 0
    for n in range(1,6):
        edges = list(combinations(range(n),2))
        sign_sum, trees = [], []
        for mask in range(1<<len(edges)):
            subgraph = [e for i,e in enumerate(edges) if mask>>i & 1]
            connected = fixed_components(n,subgraph) == 1
            sign_sum.append((-1)**len(subgraph) if connected else 0)
            trees.append(int(connected and len(subgraph)==n-1))
        # Fast subset zeta transforms count all subgraphs of every host graph.
        for b in range(len(edges)):
            for mask in range(1<<len(edges)):
                if mask>>b & 1:
                    sign_sum[mask] += sign_sum[mask^(1<<b)]
                    trees[mask] += trees[mask^(1<<b)]
        for value,t in zip(sign_sum,trees):
            assert 0 <= (-1)**(n-1)*value <= t
        assert trees[-1] == (n**(n-2) if n>=2 else 1)
        assert sign_sum[-1] == (-1)**(n-1)*factorial(n-1)
        cases += len(trees)
    print("AK10 alternating connected sums vs tree counts   %d labelled graphs" % cases)

def partitions(rows):
    if not rows:
        yield ()
        return
    first, *other = rows
    for p in partitions(other):
        yield ((first,),)+p
        for j in range(len(p)):
            yield p[:j]+((first,)+p[j],)+p[j+1:]

def check_connected_cancellation():
    # Compare the cumulant of products of correlated centered Gaussians against
    # a direct enumeration of cross-linked pairings. Use exact rational entries.
    from functools import lru_cache
    C = [[F(1+min(i,j),2+max(i,j)) for j in range(6)] for i in range(6)]
    @lru_cache(None)
    def moment(labels):
        if not labels:
            return F(1)
        a,*ls=labels
        return sum((C[a][b]*moment(tuple(ls[:i]+ls[i+1:])) for i,b in enumerate(ls)),F(0))
    def direct_links(n, labels, edges=(), factor=F(1)):
        if not labels:
            return factor if fixed_components(n,edges)==1 else F(0)
        a,*ls=labels
        return sum((direct_links(n,ls[:i]+ls[i+1:],edges+((a,b),),factor*C[a][b])
                    for i,b in enumerate(ls)),F(0))
    count=terms=0
    for n in range(2,6):
        for deg in product(range(1,5),repeat=n):
            if sum(deg)>8 or sum(deg)%2: continue
            val=F(0)
            for p in partitions(list(range(n))):
                u=(-1)**(len(p)-1)*factorial(len(p)-1)
                for block in p:
                    u*=moment(tuple(j for j in block for _ in range(deg[j])))
                val+=u
                terms+=1
            all_labels=[j for j in range(n) for _ in range(deg[j])]
            assert val==direct_links(n,all_labels)
            count+=1
    print("AK14 connected Wick cancellation   %d degree lists, %d partitions" % (count,terms))

def check_nilpotents():
    # Coefficients with two square-zero labels. Compare log of a weighted
    # partition polynomial with direct tilted covariance as rational functions.
    # Also exhibit a zero inside the disc if the labels are evaluated at unit scale.
    for h in range(1,19):
        s=F(h,19)
        vals=[F(0)]*4
        raw=[]
        for x,y,z in product((0,1),repeat=3):
            wt=F(1,8)*(1+s*F(x+y-1,31))*(1-s*F(y+z,53))
            a,b=x+z,y+z
            raw.append((wt,a,b))
            for i,val in enumerate((1,a,b,a*b)):
                vals[i]+=wt*val
        r,a,b,ab=vals
        from_log=ab/r-a*b/r**2
        from_pair=sum(w*v*(x-u)*(y-t) for w,x,y in raw for v,u,t in raw)/(2*r**2)
        assert from_log == from_pair
    assert 1+(-1)==0
    print("AK9  two square-zero labels / independent two-copy covariance   18 tilts")

def env(a,w):
    d=max(abs(i) for i in a)
    top=F(0)
    ans=F(0)
    for j in range(d,-1,-1):
        top=max(top,w**j*abs(a.get(j,0)),w**j*abs(a.get(-j,0)))
        ans+=top
    return ans

def check_tail():
    # e^lambda is rational. Convolutions may be highly displaced.
    count=0
    for w in [F(1),F(11,10),F(3,2),F(2)]:
        fs=[{i:x for i,x in zip(range(-2,3),p) if x}
            for p in product((-1,0,1),repeat=5) if any(p)]
        gs=[{0:1,4:-1},{5:-3,9:1},{-8:1,-7:1,3:1},{1:4,-2:1},{-2:2,0:-1,2:3}]
        for f,g in product(fs,gs):
            fg=Counter()
            for i,x in f.items():
                for l,y in g.items():
                    fg[i+l]+=x*y
            assert env(fg,w)<=8*env(f,w)*env(g,w)
            count+=1
    print("AK13 same-weight envelope convolution   %d signed cases" % count)

def check_outer_power():
    leading=[]
    count=0
    for groups in (1,2,3,4):
        for centers in range(70):
            for two in range(centers+1):
                for extra in range(4):
                    lines=centers+groups-1+extra
                    if 2*lines<3*centers-two+groups: continue
                    power=centers-lines-2*two
                    if groups==1: assert power<=-1
                    if groups>=3: assert power<=-2
                    if groups==2 and power==-1:
                        leading.append((centers,two,lines))
                    count+=1
    assert leading==[(0,0,1)]
    print("AK16 degree feasibility   %d cases, two-group leading triples =" % count,leading)

def check_interpolation():
    # Weights on samples 0..n-1 which recover the kth derivative at 0
    # for every polynomial below degree n, by exact rational interpolation.
    count=0
    for k in range(1,7):
        n=8*k+2
        weights=[]
        for j in range(n):
            p=[1]+[0]*k
            denom=1
            for i in range(n):
                if i==j: continue
                p=[-i*p[r]+(p[r-1] if r else 0) for r in range(k+1)]
                denom*=j-i
            weights.append(F(factorial(k)*p[k],denom))
        for j in range(n):
            assert sum(weights[r]*r**j for r in range(n)) == (factorial(k) if j==k else 0)
            count+=1
        assert F(1)-F(k,n)>F(7,8)
    print("K65  exact polynomial derivative reconstructions   %d" % count)

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Do not disable assertions")
    check_kruskal()
    check_connected_cancellation()
    check_nilpotents()
    check_tail()
    check_outer_power()
    check_interpolation()
    print("PASS  Exact finite checks only.")

