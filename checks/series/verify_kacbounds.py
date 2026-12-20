"""Finite algebra checks for K.  Exact integers / fractions; no simulation."""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, prod

def connected(n, mask, edges):
    seen=1
    while True:
        nxt=seen
        for k,(i,j) in enumerate(edges):
            if (mask>>k)&1 and seen & ((1<<i)|(1<<j)):
                nxt|=(1<<i)|(1<<j)
        if nxt==seen:
            return seen==(1<<n)-1
        seen=nxt

n_graphs=n_trees=0
for n in range(1,6):
    E=list(combinations(range(n),2))
    signed=[]
    trees=[]
    for s in range(1<<len(E)):
        yes=connected(n,s,E)
        m=s.bit_count()
        signed.append((-1)**m if yes else 0)
        trees.append(int(yes and m==n-1))
    # Zeta transform obtains all signed spanning connected subgraph sums.
    for j in range(len(E)):
        for s in range(len(trees)):
            if s&(1<<j):
                trees[s]+=trees[s^(1<<j)]
                signed[s]+=signed[s^(1<<j)]
    assert all(abs(v)<=k for v,k in zip(signed,trees))
    n_graphs+=len(trees)
    n_trees+=trees[-1]
print("K45 all overlap graphs up to five vertices:", n_graphs, "trees on complete graphs:",n_trees)

count=0
for chi,w,A in product([F(i,19) for i in range(1,19)],[F(i,17) for i in range(17)],[F(i,11) for i in range(1,25)]):
    if A<=w or A*chi>1: continue
    v=w/(1-chi*w)
    assert v/(1+chi*v)==w
    assert 1/(1+chi*v)==1-chi*w
    assert 0<=(1/A-chi)*v<1
    assert chi+chi*chi*v==1/(1/chi-w)
    count+=1
print("K21 K28 K63 rational eigenvalue cases:",count)

# Check the self-pair offset and both signs in the exponent on a cyclic cell system.
count=0
for n in range(3,12):
    for d in [F(2,7),F(5,9)]:
        W=[F(1+(j*(n-j))%7,19*n) for j in range(n)]
        a=sum(W)
        t=F(1,3)
        for cells in product(range(2),repeat=n):
            if any(cells[i]*cells[i-1] for i in range(n)):continue
            xs=[i for i,x in enumerate(cells) if x]
            pair=sum(W[(i-j)%n] for i,j in combinations(xs,2))
            true=(t-a*d+W[0]/2)*len(xs)+pair
            quad=sum((cells[i]-d)*(cells[j]-d)*W[(i-j)%n] for i in range(n) for j in range(n))
            assert true==t*len(xs)+quad/2-n*a*d*d/2
            count+=1
print("K22 exact cyclic energy configurations:",count)

def B(a):
    return sum(max([0]+[v*2**abs(k) for k,v in a.items() if abs(k)>=i]) for i in range(max(abs(k) for k in a)+1))
def conv(a,b):
    r={}
    for i,v in a.items():
        for j,w in b.items():
            r[i+j]=r.get(i+j,0)+v*w
    return r

seqs=[dict(zip(range(-2,3),z)) for z in product(range(2),repeat=5) if any(z)]
for a,b in product(seqs,repeat=2):
    assert B(conv(a,b))<=8*B(a)*B(b)
print("K50 finite weighted envelope comparisons:",len(seqs)**2)

# Parity and connected degree bounds for one and two marked groups.
count=0
for r in range(1,3):
    for deg in product(range(1,6),repeat=r):
        for bulk in range(0,5):
            for v in product(range(2,6),repeat=bulk):
                if (sum(deg)+sum(v))%2:continue
                l=(sum(deg)+sum(v))//2
                if l<r+bulk-1:continue
                power=l+2*v.count(2)-bulk
                if r==1:assert power>=1
                if r==2:assert (power==1 and v==() and deg==(1,1)) or power>=2
                count+=1
print("K58–K60 connected degree tests:",count)
# K75-K76: generate microscopic partitions without singleton factors.
# The first two positions are anchored, the others are paired by m edges.
def nonsingle(n):
    a=[0]
    cnt=[1]
    def rec():
        if sum(c==1 for c in cnt)>n-len(a):return
        if len(a)==n:
            yield tuple(a)
            return
        for i in range(len(cnt)+1):
            new=i==len(cnt)
            if new:cnt.append(0)
            a.append(i);cnt[i]+=1
            yield from rec()
            cnt[i]-=1;a.pop()
            if new:cnt.pop()
    yield from rec()
mcount=0
for m in range(1,5):
    actual=0
    for blocks in nonsingle(2*m+2):
        ne=1+max(blocks)
        edg=[(blocks[2*k+2],blocks[2*k+3]) for k in range(m)]
        if not connected(ne,(1<<m)-1,edg):continue
        mcount+=1
        split=blocks[0]!=blocks[1]
        r=ne-1-int(split)
        if not split:
            assert r<=m-1
            continue
        assert r<=m-1
        if r==m-1:
            actual+=1
            assert all(blocks.count(u)==2 for u in set(blocks))
    assert actual==2**m*factorial(m)
    print('K76 connected leading partitions, order',m,':',actual)
print('K75 partitions checked:',mcount)
print("Only finite identities have been checked. No test establishes the uniform bounds.")
