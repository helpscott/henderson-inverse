"""Independent finite checks for the K, L notes. Python 3.9+, standard library."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial as fac
from functools import lru_cache
from sys import flags
if flags.optimize:
    raise SystemExit("Rerun with assertions enabled.")

def positive_ball(a, s, b, t, delta):
    assert 0 < s < min(Q(1, 6), a-Q(1, 2))
    assert Q(1, 2)+s < b < a
    assert max(s, (1-a)/2) < t < Q(1, 2)
    assert 0 < 100*delta < min(a-b, Q(1, 2)-3*s, 2*t-1+a, s, Q(1, 10))
    assert 1-2*a < 0 and 1-a < 2*t

def uniform_ball(a):
    diff = a-Q(1, 2)
    b, delta = (a+Q(1, 2))/2, min(diff, Q(1, 10))/1000
    assert Q(1, 2)+delta < b < a-delta
    assert 1 + 2*delta - 2*a < 0 and delta < Q(1, 30)
    # e^(20 lambda) <= R^(delta/10).
    assert -delta/3 + delta/100 < -delta/4
    assert delta + b-a + delta/200 < 0

def exponents():
    alpha, a, a1, a2 = Q(3,5), Q(11,20), Q(14,25), Q(29,50)
    assert Q(1,2) < a < a1 < a2 < alpha < 1
    positive_ball(a, Q(1,50), Q(107,200), Q(3,10), Q(1,10**5))
    k = (21+12*a)//(a1-a)+1
    assert (k-1)*(a1-a) <= 21+12*a < k*(a1-a) and k == 2761
    for i in range(1,1000):
        a = Q(1,2)+Q(i,2000)
        s = (a-Q(1,2))/4
        b = (Q(1,2)+s+a)/2
        t = (Q(1,2)+max(s,(1-a)/2))/2
        delta = min(a-b,Q(1,2)-3*s,2*t-1+a,s,Q(1,10))/200
        positive_ball(a,s,b,t,delta)
        uniform_ball(a)
    print("exponents: both constructions at 999 rational a; sample k =", k)

@lru_cache(None)
def partitions(n):
    if n == 0:
        return ((),)
    x = 1 << (n-1)
    result = []
    for part in partitions(n-1):
        result.append(part+(x,))
        result.extend(part[:i]+(part[i]|x,)+part[i+1:] for i in range(len(part)))
    return tuple(result)

def det(M):
    """Exact fraction-free elimination for the Laplacian cofactor."""
    z = 1
    for i in range(len(M)-1):
        if not M[i][i]:
            return 0 # PSD, so remaining determinant vanishes
        for r in range(i+1,len(M)):
            for c in range(i+1,len(M)):
                v = M[i][i]*M[r][c]-M[r][i]*M[i][c]
                assert v % z == 0
                M[r][c] = v//z
        z=M[i][i]
    return M[-1][-1] if M else 1

def graph_coefficients():
    # Check the absolute coefficients after exactly splitting moments into
    # graph components. A repeated label simply kills some component weights.
    total=nonzero=groups=0
    for n in range(1,7):
        edges=list(combinations(range(n),2))
        rows=[(part, (-1)**(len(part)-1)*fac(len(part)-1)) for part in partitions(n)]
        for mask in range(1<<len(edges)):
            adj=[0]*n
            M=[[0]*n for _ in range(n)]
            for i,(x,y) in enumerate(edges):
                if (mask>>i)&1:
                    adj[x]|=1<<y
                    adj[y]|=1<<x
                    M[x][x]+=1
                    M[y][y]+=1
                    M[x][y]=M[y][x]=-1
            tau=det([r[:-1] for r in M[:-1]])
            # Encode the connected components of any induced graph as a
            # bit set of vertex subsets. No graph quotient is used.
            enc=[0]*(1<<n)
            for subset in range(1,1<<n):
                todo=comp=subset & (-subset)
                while todo:
                    node=todo & (-todo)
                    todo-=node
                    extra=adj[node.bit_length()-1] & subset & ~comp
                    comp |= extra
                    todo |= extra
                enc[subset]=enc[subset^comp] | (1<<comp)
            sums=defaultdict(int)
            for part,c in rows:
                key=0
                for m in part:
                    key |= enc[m]
                sums[key] += c
            norm=sum(abs(x) for x in sums.values())
            assert (norm > 0) == (tau > 0)
            assert norm <= (1<<(n-1))*tau
            total+=1
            groups+=len(rows)
            nonzero+=int(tau>0)
    print("K (14)-(15): all", total, "simple graphs on 1..6 labels;", nonzero, "connected;", groups, "partitions evaluated")

def prufer_decode(code, n):
    degree=[1]*n
    for x in code:
        degree[x]+=1
    edges=[]
    for x in code:
        y=degree.index(1)
        edges.append((x,y))
        degree[x]-=1
        degree[y]-=1
    edges.append(tuple(i for i,d in enumerate(degree) if d==1))
    return edges

def trees():
    counts=0
    for n in range(2,8):
        budget=0
        for code in product(range(n),repeat=n-2):
            edges=prufer_decode(code,n)
            d=[0]*n
            for x,y in edges:
                d[x]+=1
                d[y]+=1
            f=[Q(0)]*n
            cost=1
            for x,y in edges:
                p=max(d[x],d[y])
                f[x]+=Q(1,p)
                f[y]+=Q(1,p)
                cost*=p
            assert max(f)<=1
            bill=1
            for a in d:
                bill*=fac(a)
            assert cost<=3**(2*n-2)*bill
            budget+=bill
            counts+=1
        assert budget==fac(n-2)*comb(3*n-3,n-2)
        assert budget <= 8**n*fac(n)
    for a in [1,10,50,100,1000,10000]:
        assert a**a <= 3**a*fac(a)
    print("L (11)-(16):", counts, "labelled trees; exact endpoint budgets and degree weights; star inequalities through degree 10000")

def pairing_powers():
    checked=0
    for m in range(201):
        for m2 in range(m+1):
            for b in range(9):
                if m+b==0: continue
                minmarks=b if m+b>1 else 0
                l=max(m+b-1,(3*m-m2+minmarks+1)//2)
                # Use the weakest compatible edge count. More edges only help.
                power=m-l-2*m2-int(b==0)
                if b==0:
                    assert power<=-2
                elif b==1:
                    assert power<=-1 or m==l==0
                elif b==2:
                    assert power<=-2 or (m==0 and l==1)
                else:
                    assert power<=1-b
                checked+=1
    print("K (23),(31):", checked, "minimal-line bounds, including vacuum and self-pair cases")

def pairings(t):
    if not t:
        yield ()
        return
    for j in range(1,len(t)):
        for rest in pairings(t[1:j]+t[j+1:]):
            yield ((t[0],t[j]),)+rest

def doublefac(n):
    if n%2: return 0
    if n==0: return 1
    return (n-1)*doublefac(n-2)

def gaussian_check():
    # Count connected labelled half-edge pairings, including internal pairs,
    # by enumeration. Independently take the mixed log coefficient.
    count=allp=0
    for n in range(1,6):
        for degrees in product(range(1,5),repeat=n):
            if sum(degrees)>10 or sum(degrees)%2:continue
            tokens=tuple(i for i,x in enumerate(degrees) for _ in range(x))
            seen=connected=0
            for edges in pairings(tokens):
                sets=[1<<i for i in range(n)]
                for x,y in edges:
                    union=sets[x]|sets[y]
                    if sets[x]!=sets[y]:
                        sets=[union if q&union else q for q in sets]
                connected+=int(sets[0]==(1<<n)-1)
                seen+=1
            assert seen==doublefac(sum(degrees))
            c=0
            for part in partitions(n):
                term=(-1)**(len(part)-1)*fac(len(part)-1)
                for block in part:
                    term*=doublefac(sum(d for j,d in enumerate(degrees) if block>>j&1))
                c+=term
            assert c==connected
            count+=1
            allp+=seen
    print("K (21):", count, "degree lists;", allp, "Gaussian pairings; log coefficients agree with connected enumeration")

def path_shortcuts():
    # Any path in an intersection graph has all path edges present,
    # and an arbitrary subset of possible nonconsecutive chords.
    count=0
    for n in range(2,8):
        chords=[(i,j) for i,j in combinations(range(n),2) if j>i+1]
        for mask in range(1<<len(chords)):
            tree={(i,i+1) for i in range(n-1)}
            graph=tree|{e for i,e in enumerate(chords) if mask>>i&1}
            path=[0]
            while path[-1]<n-1:
                i=path[-1]
                j=max(y for x,y in graph if x==i)
                tree.remove((i,i+1))
                tree.add((i,j))
                path.append(j)
            assert len(tree)==n-1
            assert {x for x,y in tree}==set(range(n-1)) and all(x<y for x,y in tree)
            assert all((path[i],path[j]) not in graph for i,j in combinations(range(len(path)),2) if j>i+1)
            count+=1
    print("positive-weight path reduction:",count,"chord patterns on 2..7 labels")

if __name__=="__main__":
    exponents()
    graph_coefficients()
    trees()
    pairing_powers()
    gaussian_check()
    path_shortcuts()
    print("All finite exact checks passed.")
