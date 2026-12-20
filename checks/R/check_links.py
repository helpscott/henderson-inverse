"""Full finite enumeration for (31)--(38) and the orthogonality in (65).

Three regions with two sites each. Physical interaction strengths are integer
multiples of log(2). Up to the final log checks all probabilities and moments
use fractions. No sampling or infinite-volume claim is made.
"""
from fractions import Fraction as R
from itertools import product, combinations
from math import fsum, log

I=tuple(range(3))
B=tuple(product((0,1),repeat=2))
N=[sum(b) for b in B]
S=tuple(product(range(4),repeat=3))
E=tuple(combinations(I,2))
MARK=tuple(product((0,1),repeat=3))
TW=R(2)
eta=R(1,65536)
direction=(1,-1,-1,1)
weights=((1,3,2,3),(2,1,4,2),(4,3,1,5))
flat={s:sum((B[i] for i in s),()) for s in S}

def prod(xs):
    y=R(1)
    for x in xs: y*=x
    return y
def norm(d):
    v=sum(d.values())
    return {s:w/v for s,w in d.items()}
def avg(p,fn):
    return sum(w*fn(s) for s,w in p.items())
def kl(p,q):
    return fsum(float(x)*log(float(x/q[s])) for s,x in p.items() if x)
def defn(c,s):
    return sum(c[a][b]*B[s[0]][a]*B[s[1]][b] for a,b in product(range(2),repeat=2))

def generate(seed):
    # Full pair energy with a signed matrix on each edge.
    cs=[tuple(tuple((seed+e*5+2*a+3*b+e*a*b)%5-2
                    for b in range(2)) for a in range(2)) for e in range(3)]
    H={s:tuple(defn(c,(s[i],s[j])) for (i,j),c in zip(E,cs)) for s in S}
    old=norm({s:prod(weights[i][s[i]] for i in I)*TW**(-sum(H[s])) for s in S})
    # Crucially, construct the marks conditional on the original configuration,
    # not by sampling the proposed single-region factors.
    ext={}
    for s in S:
        D=[N[s[i]]**2+N[s[j]]**2-h for (i,j),h in zip(E,H[s])]
        assert min(D)>=0
        for m in MARK:
            ext[m,s]=old[s]*prod(1-TW**(-d) if b else TW**(-d) for b,d in zip(m,D))
        assert sum(ext[m,s] for m in MARK)==old[s]
    return old,ext

def projections(K):
    # E[S|i,j]-E[S|i]-E[S|j]+E[S] on the no-links product.
    u={s:prod(K[i][s[i]] for i in I) for s in S}
    def energy(s):
        b=flat[s]
        return 7*sum(b)-sum(((3*i+2*j)%9-4)*b[i]*b[j]
                            for i,j in combinations(range(6),2))
    mean=avg(u,energy)
    def conditional(sub):
        take=lambda s:tuple(s[i] for i in sub)
        val,prob={},{}
        for s in S:
            z=take(s)
            val[z]=val.get(z,0)+u[s]*energy(s)
            prob[z]=prob.get(z,0)+u[s]
        return {s:val[take(s)]/prob[take(s)] for s in S}
    single=[conditional((i,)) for i in I]
    W=[]
    for i,j in E:
        pair=conditional((i,j))
        w={s:pair[s]-single[i][s]-single[j][s]+mean for s in S}
        assert avg(u,lambda s:w[s])==0
        for other in W:
            assert avg(u,lambda s:w[s]*other[s])==0
        W.append(w)
        for a,b in product((0,1),repeat=2):
            # 01 has code 1; 10 has code 2.
            def val(x,y):
                s=[0]*3
                s[i],s[j]=x,y
                return w[tuple(s)]
            x,y=2-a,2-b
            assert val(x,y)-val(0,y)-val(x,0)+val(0,0)==-((3*(2*i+a)+2*(2*j+b))%9-4)
    total=avg(u,lambda s:(energy(s)-mean)**2)
    components=sum(avg(u,lambda s:(f[s]-mean)**2) for f in single)
    components+=sum(avg(u,lambda s:w[s]**2) for w in W)
    assert components==total

def check():
    # s_ij=2 log 2. Each cell has degree two. Its isolated weight therefore
    # contains the square-count factor 2^(-2 n_i^2) from (33).
    K=[norm({x:weights[i][x]*TW**(-2*N[x]**2) for x in range(4)}) for i in I]
    wrong=norm({x: R(weights[0][x]) for x in range(4)})
    assert K[0]!=wrong
    projections(K)
    sectors=0
    checks=0
    for seed in range(5):
        old,ext=generate(seed)
        groups={}
        for (m,s),p in ext.items():
            if not p: continue
            linked=tuple(sorted(set(i for e,b in zip(E,m) if b for i in e)))
            key=m,tuple((i,s[i]) for i in linked)
            groups.setdefault(key,{})[s]=p
        isol=[R(0)]*3
        for (m,obs),p in groups.items():
            free=set(I)-set(dict(obs))
            mass=sum(p.values())
            for i in free: isol[i]+=mass
            assert len(p)==4**len(free)
            for s,w in p.items():
                assert w==mass*prod(K[i][s[i]] for i in free)
            sectors+=1
        for sign in (-1,1):
            pert=[{x:k[x]+direction[x]*sign*eta for x in range(4)} for k in K]
            assert all(min(k.values())>0 and sum(k.values())==1 for k in pert)
            new={s:R(0) for s in old}
            enlarged_old,enlarged_new={},{}
            for key,p in groups.items():
                free=set(I)-set(dict(key[1]))
                mass=sum(p.values())
                for s,w in p.items():
                    fresh=mass*prod(pert[i][s[i]] for i in free)
                    enlarged_old[key,s]=w
                    enlarged_new[key,s]=fresh
                    new[s]+=fresh
            assert sum(new.values())==1
            for i in range(6):
                assert avg(new,lambda s:flat[s][i])==avg(old,lambda s:flat[s][i])
                checks+=1
            for i,j in combinations(range(6),2):
                fn=lambda s:flat[s][i]*flat[s][j]
                shift=sign*eta*isol[i//2] if i//2==j//2 else 0
                assert avg(new,fn)-avg(old,fn)==shift
                checks+=1
            enlarged=kl(enlarged_new,enlarged_old)
            chain=fsum(float(isol[i])*kl(pert[i],K[i]) for i in I)
            assert abs(enlarged-chain)<4.e-15
            assert kl(new,old)<=chain+4.e-15
            # Difference of the ordinary relative entropies to a uniform base.
            ref={s:R(1,len(S)) for s in S}
            lhs=kl(new,ref)-kl(old,ref)
            rhs=kl(new,old)+fsum(float(new[s]-old[s])*log(float(old[s]/ref[s])) for s in S)
            assert abs(lhs-rhs)<4.e-15
    print(f"Random links: 5 Hamiltonians, {5*len(S)*len(MARK)} marked configurations, {sectors} positive conditional sectors.")
    print(f"Exact first/pair moment checks: {checks}. KL chain and entropy difference: 10 cases passed.")
    print("Orthogonal projections: three pairs, 12 mixed differences and exact total variance passed.")
    print("Negative control: omitting the isolated count-square factor changes the law.")

if __name__=="__main__":
    check()
