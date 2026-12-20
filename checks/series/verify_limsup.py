"""有限恒等式与常数复核。仅使用 Python 标准库。不能代替概率论或无限维证明。"""
from fractions import Fraction as F
import itertools
import math
import random


def log_interval(x, n=120):
    """log(x) = 2 atanh((x-1)/(x+1))，余项用几何级数控制。"""
    assert x > 0
    t = (x-1)/(x+1)
    total, term, square = F(0), t, t*t
    for j in range(n):
        total += 2*term/(2*j+1)
        term *= square
    error = 2*abs(term)/((2*n+1)*(1-square))
    return total-error, total+error


def example():
    low, high = F(19,20), F(6)
    P = (F(100,101), F(1,101))
    assert sum(P) == 1
    def mean(fun):
        return sum(p*fun(x) for p,x in zip(P,(low,high)))
    assert mean(lambda x:x) == 1
    assert mean(lambda x:(x-1)**2) == F(1,4)
    assert mean(lambda x:x**4) == F(13638125, 1000000)
    L = 2**72
    M = 10**3
    g, b = F(1,2**200), F(1,2**16)
    e = g/b
    assert e == F(1,2**184)
    assert 6/(1-e) < 7
    assert 6/(1-20*g) < 10  # exp(20g) <= 1/(1-20g)
    assert 4*g*F(5,4)/(1-10*g) < 1
    assert 7+36*L*e/(1-e) < M*2**24
    assert 7+72*L*e/(1-e)+2*L*(b/(10*L))**2 < M*2**24
    assert (6*L)**3+3*(6*L)**2+6*L < M*(1+L)**3
    cost_lower = mean(lambda x:x*log_interval(x)[0]-x+1)
    cost_upper = mean(lambda x:x*log_interval(x)[1]-x+1)
    assert cost_upper-cost_lower < F(1,10**30)
    assert cost_upper < F(59,1000)
    total_upper = cost_upper+36*b+12*e
    assert total_upper < F(6,100)
    def box_entropy(x, side):
        return 1 + (1/b-x)*log_interval(1-b*x,8)[side]+x*log_interval(x/(1-e))[side]
    box_l, box_h = (mean(lambda x:box_entropy(x, i)) for i in (0,1))
    assert cost_lower < box_l <= box_h < total_upper
    assert log_interval(F(10),200)[1] < F(5,2)
    assert F(32,2**24)+F(32,2**36) < F(2,10**6)
    # (62)-(63): 标记交叉熵余项，用 log(2)<1 和 20g=20*2^(-200)。
    assert cost_upper + 20*g*201/(1-20*g) < F(60,1000)
    assert F(1,8)-F(60,1000)==F(65,1000)
    print("(62)-(63) same-data entropy gap > 0.065 outside the Gibbs promise")
    sinc_lower=1-F(1,20)**2/6
    lower=F(9,10)**2*F(1,4)/2*sinc_lower**2-F(5,10**6)
    assert lower > F(1,10)
    assert total_upper < F(58745,10**6)
    assert lower > F(10116,10**5)
    assert lower-total_upper > F(424,10**4)
    print(f"(35) loss upper < 0.058745, trial loss ≈ {float(box_h):.10f}")
    print("(37) loss lower > 0.10116, certified gap > 0.0424")


def ranks():
    # (4): 两侧的粒子数均值相同，对角项应完全抵消。
    c = 0
    for r in range(1,12):
        for V, a, b in itertools.product([1,3,8,27,100],range(1,r+1),range(1,r+1)):
            for w in [F(-3,5),F(2,7),F(0)]:
                def factorial2(v):
                    return ((r-v)*(r-v-1)+(r+v)*(r+v-1))/F(2)
                shift=w*(factorial2(a)-factorial2(b))/(2*V*V)
                sig1,sig2=F(a*a,V*V), F(b*b,V*V)
                assert shift==w*(sig1-sig2)/2
                labels=(r-b,r+b)
                for share in [F(0),F(3,7),F(1)]:
                    shared=sum(x*x for x in labels)/F(2*V*V)
                    ind=sum(x*y for x in labels for y in labels)/F(4*V*V)
                    assert share*shared+(1-share)*ind==F(r*r,V*V)+share*sig2
                    c+=1
    print("count corrections and common-group mixtures:",c)


def score_identity():
    # 非平移不变的有限硬核模型，活动度与全部相互作用均用有理数给出。
    rng=random.Random(21119)
    c, strict=0,0
    for d in range(2,8):
        configs=list(itertools.product((0,1),repeat=d))
        for k in range(12):
            activity=[F(rng.randint(1,7),rng.randint(2,8)) for _ in range(d)]
            boltzmann={(i,j):F(rng.randrange(0,6),4) for i in range(d) for j in range(i+1,d)}
            wt=[]
            for y in configs:
                wt.append(math.prod(activity[i] for i,b in enumerate(y) if b) *
                           math.prod(g for (i,j),g in boltzmann.items() if y[i]*y[j]))
            norm=sum(wt)
            X=[[F(0) if y[i] else activity[i]*math.prod(boltzmann[min(i,j),max(i,j)]
                for j in range(d) if y[j] and j!=i) for i in range(d)] for y in configs]
            E=lambda f:sum(p*f(y,x) for p,y,x in zip(wt,configs,X))/norm
            for i,j in itertools.product(range(d),repeat=2):
                rho=E(lambda y,x:y[i])
                assert E(lambda y,x:x[i])==rho
                k2=E(lambda y,x:y[i]*y[j]) if i!=j else F(0)
                G=E(lambda y,x:x[i]*x[j])
                assert E(lambda y,x:y[i]*x[j])==k2
                assert E(lambda y,x:(y[i]-x[i])*(y[j]-x[j]))==G-k2+(rho if i==j else 0)
                if i!=j:
                    b=boltzmann[min(i,j),max(i,j)]
                    assert k2==b*G
                    strict+=int(b==0)
                c+=1
    print("(15) site pairs:",c,"including forbidden ordered pairs:",strict)


def penalty():
    # (28)、(32) 的同表符号。允许证书有大而共同的偏差。
    rng=random.Random(3227)
    steps=0
    for n in range(2,40):
        values=[(F(rng.randint(-50,50),19),F(rng.randrange(33),7)) for _ in range(29)]
        tiny=[min(u+i*s/n for u,s in values) for i in [0,1]]
        cert=[]
        for step in range(80):
            u,s=rng.choice(values)
            cert.append((u+F(rng.randrange(300),step+1),s))
            a,b=[min(u+i*s/n for u,s in cert) for i in [0,1]]
            _,winner=min((u+s/n,s) for u,s in cert)
            assert winner<=n*(b-a)
            assert n*(b-a)==n*(tiny[1]-tiny[0])+n*((b-tiny[1])-(a-tiny[0]))
            steps+=1
    print("shared finite certificates:",steps)



def barriers():
    # (38)-(46). 除了数学常数，枚举三点的同组事件，保留两段的不同边缘。
    for a,b,c in itertools.product(range(3),repeat=3):
        assert int(a==c) >= int(a==b)+int(b==c)-1
    rho,delta=F(1,10**5),F(1,10**4)
    p_lower=F(24,80*3)
    assert p_lower==F(1,10)
    cap=F(1,1000)
    zmax = 1 + 24*cap + 24**2*cap**2/2
    mmax=3*rho/2/p_lower
    assert zmax < F(1025,1000) and 1/zmax>F(97,100)
    assert mmax*zmax < cap
    assert mmax*(24*(1+24*cap)+24*zmax)<F(8,1000)
    assert F(1,2)/(1+24*cap)>F(1,3)
    assert F(97,100)**2/(9*24**2)>F(1,10000)
    assert F(1,2)**16<F(1,10000)
    assert 300*F(2,20)*(F(1,3)-F(1,2)+F(1,5))==1
    assert F(300,16)<19
    t=F(441,1600)
    assert 1+1+F(1,2)+F(1,6)+F(1,24)>F(8,3)
    assert 2*(1-t+t*t/2-t**3/6)-F(3,8)>F(9,8)
    assert F(1,8)-F(4,3*63)>F(1,12)
    assert 100*F(1,2**20*63)<delta
    assert 3*19*(F(2,256)+F(1,160))<100
    assert 1/(1-5*delta)/(1-32*rho)**2 < F(1002,1000)<1+F(1,64)
    # 只运算 R 的二进制指数。构造中不得真的展开极大的整数 R。
    for q in range(1,1025):
        n=2**(8*q)
        c=F(1,2**(20+6*q))
        g=rho*rho/(32*4**q)
        assert n*c*g==rho*rho/2**25
        assert n+n*n-1<n*n+2*n
    # (42) 的正态指数配对代数。此处只检查系数恒等式，不判断核正定性。
    for n in range(1,21):
        weights = [F(2*i+1,3*i+2) for i in range(n)]
        total = sum(weights)**2 - sum(x*x for x in weights)
        assert total == 2*sum(a*b for a,b in itertools.combinations(weights,2))
    print("(38)-(46) mask, cut and insertion bounds passed; 1024 scale exponents checked")




def anchor_estimates():
    # (53): 小盒计数平方与同格阶乘矩的逐项比较。
    groups,large=0,0
    for m in range(1,7):
        for x in itertools.product(range(6),repeat=m):
            N=sum(x)
            q=sum(i*(i-1) for i in x)
            assert N*N <= m*(N+q)
            groups+=1
            if N>2*m:
                assert N*N<=2*m*q
                large+=1
    print("(53) count vectors:",groups,"large-count cases:",large)
    # (56): 正负场、奇异项加倍及有界修正号数
    count=0
    for n in (2,3,5,17):
        for B,w,y,dr,dk in itertools.product([0,1,2,37],
          (-n,0,n),(-n,0,n),range(-3,4),range(-5,6)):
            lp=-y*dr+F(1,2)*(B+w)*dk
            penal=n*abs(dr)+F(1,2)*(2*B+n)*abs(dk)
            assert lp<=penal
            if 2*abs(w)<=n and 2*abs(y)<=n:
                assert lp+F(n,2)*abs(dr)+(F(B,2)+F(n,4))*abs(dk)<=penal
            count+=1
    print("(56) penalty signs:",count)
    # (60): 周期为 4 的精确实、虚部，用共轭平移因子检验
    powers=[(1,0),(0,1),(-1,0),(0,-1)]
    def cmul(a,b):
        return a[0]*b[0]-a[1]*b[1],a[1]*b[0]+a[0]*b[1]
    nph=0
    for L,g,freq in itertools.product([2,6,13,20],[0,1,3],range(4)):
        vals=[F(1+(x*11+7)%9,7) for x in range(L)]
        lhs=[F(),F()]
        for z in range(-g,L+g):
            for u in range(-g,g+1):
                if 0<=z+u<L:
                    for i in (0,1):
                        lhs[i]+=powers[(-z*freq)%4][i]*vals[z+u]*(u+g+1)
        a=tuple(sum(powers[(u*freq)%4][i]*(u+g+1) for u in range(-g,g+1)) for i in (0,1))
        b=tuple(sum(powers[(-x*freq)%4][i]*v for x,v in enumerate(vals)) for i in (0,1))
        assert tuple(lhs)==cmul(a,b)
        nph+=1
    print("(60) phase-transport sums:",nph)




def thermodynamic_checks():
    # 第七章 (66) 的有限转动轨道。标签由原始时相和格位置完整决定。
    cases=0
    for period in range(2,13):
        for step in range(1,period):
            for bins in (2,3,5):
                for blocks in (1,2,5,11,41):
                    words={tuple(((a+i*step)%period)*bins//period for i in range(blocks))
                           for a in range(period)}
                    assert len(words)<=period
                    cases+=1
    # 给定有限外场的空层、单点层、双点层。非齐次活动度会在交叉比中抵消。
    ratios=0
    for x,y,g,h in itertools.product(range(1,9),range(1,9),range(1,7),range(1,10)):
        a=F(x,g); b=F(y,g+2)
        c=F(h,8)
        Z=1+a+b+a*b*c
        p00,p10,p01,p11=1/Z,a/Z,b/Z,a*b*c/Z
        assert p11*p00/(p01*p10)==c
        assert p10/p00==a and p01/p00==b
        ratios+=1
    print("(66)-(69) finite rotation orbits:",cases,"conditional odds ratios:",ratios)




def tilt_validations():
    # 对全部非空保留方向，固定禁错区间并穷举能同时出现的二分前缀。
    cases=0
    leaves=0
    for first in range(0,9):
        for last in range(first,9):
            low=F(first,8)
            high=F(last,8)
            stack=[(F(),F(1),7)]
            while stack:
                left,right,steps=stack.pop()
                assert max(left,low) <= min(right,high)
                assert right-left==F(1,2**(7-steps))
                cases+=1
                if steps==0:
                    leaves+=1
                    continue
                mid=(left+right)/2
                if mid>=low:
                    stack.append((left,mid,steps-1))
                if mid<high:
                    stack.append((mid,right,steps-1))
    # 模拟 z 与 z' 的同步平移，正负频率成对。只用有理复数加乘。
    unit=[(1,0),(0,1),(-1,0),(0,-1)]
    dims=0
    for A,B,C in itertools.product(range(-6,7),range(-4,5),range(-5,6)):
        spec=(F(A,5),F(B,9),F(C,11))
        def dval(u):
            return spec[0]+2*(spec[1]*unit[u%4][0]-spec[2]*unit[u%4][1])
        dist=spec[0]**2+2*spec[1]**2+2*spec[2]**2
        assert sum(dval(i)**2 for i in range(4))/4==dist
        dims+=1
    print("(71) simultaneous rotation tests:",dims)
    print("(76) interval prefixes:",cases,"terminal intervals:",leaves)




def window_validations():
    # Huber integrand and weight restriction with exact rational densities.
    cnt=0
    for diff,wei in itertools.product(range(-100,101),range(1,10)):
        x=F(diff,11)
        r=F(wei,9)
        f=max(-r,min(r,r*x))
        assert f*x==r*min(x*x,abs(x))
        assert f*f/r <= f*x
        cnt+=1
    # (84): zero padding and uniform random origins on a discrete box.
    sliding=0
    for L in range(2,10):
        for T in range(1,L//2+1):
            for mask in range(1<<L):
                points={x for x in range(L) if mask&(1<<x)}
                for x in range(T):
                    assert sum(int(t+x in points) for t in range(-T,L))==len(points)
                    for y in range(T):
                        if x==y: continue
                        n=sum(int(t+x in points and t+y in points) for t in range(-T,L))
                        assert n==sum(int(z+y-x in points) for z in points)
                        sliding+=1
    # (92) and (100): order of deleting count and density excesses.
    pairs=0
    for m,M,n,N,x,t in itertools.product(range(5),range(5),range(5),range(5),range(4),range(4)):
        if M>m or N>n: continue
        assert M*N-x*t==(m-x)*N+x*(n-t)-(m-M)*N-x*(n-N)
        pairs+=1
    dense=0
    for K in (1,2,3):
        for nums in itertools.product(range(6),repeat=4):
            ds=sum(F(x,4) for x in nums if x>K)
            rt=sum(F(x*x,4) for x in nums if x>K)
            for after in (0,1,2,3):
                dd=sum(F(x,4) for x in nums if after<x<=K)
                dt=ds+dd
                assert ds*ds<=rt and dt*dt<=2*rt+2*K*dt
                assert F(sum(nums),4)<=K+ds
                dense+=1
    # (99): one orthogonal partition refinement on a rational substrate.
    reftest=0
    for data in itertools.product(range(-2,3),repeat=5):
        col=[F(f,2) for f in data]
        old=[sum(col)/len(col)]*len(col)
        new=[sum(u for u in col if int(3*u)==int(3*v))/sum(1 for u in col if int(3*u)==int(3*v)) for v in col]
        assert sum(x*x for x in new)-sum(x*x for x in old)==sum((a-b)**2 for a,b in zip(new,old))
        reftest+=1
    # (105): exact multiplicative form of entropy decomposition, finite models.
    chain=0
    for joint in itertools.product(range(1,6),repeat=4):
        a,b,c,d=joint
        # chain rule for 2 nonidentical marginals.
        z=sum(joint)
        row=(a+b,c+d)
        col=(a+c,b+d)
        for i,j in itertools.product(range(2),repeat=2):
            r=F(joint[2*i+j],z)
            marg=F(row[i]*col[j],z*z)
            assert 4*r==(r/marg)*F(2*row[i],z)*F(2*col[j],z)
            chain+=1
    print("(77)-(84) Huber values:",cnt,"translated pairs:",sliding)
    print("(92)-(105) deletion products:",pairs,"dense cells:",dense,
          "refinements:",reftest,"chain factors:",chain)




def matching_checks():
    # (107)-(108). All conditional probabilities use rational arithmetic.
    n=4
    vertices=range(n)
    configurations=list(itertools.product((0,1),repeat=n))
    signs=list(itertools.product((-1,1),repeat=n))
    complete=list(itertools.combinations(vertices,2))
    lam=F(1,32)
    c=F(1,8)
    def spread(x,e):
        i,j=e
        return 2*(j-i)+x[j]-x[i]
    def labels(x,e):
        i,j=e
        return e,x[i],x[j]
    prop=norm=pair=direct=changes=0
    for shift in range(5):
        f={h:F((3*abs(h)+shift)%5-2,16) for h in range(-7,8)}
        assert sum(map(abs,f.values()))/2<=1
        sq=sum(z*z for z in f.values())/2
        for edges in (complete,[complete[i] for i in (0,2,3,5)],complete[:3]):
            isolated={}
            for subset in itertools.product((0,1),repeat=len(edges)):
                sel=[e for e,t in zip(edges,subset) if t]
                deg=[sum(i in e for e in sel) for i in vertices]
                isolated[subset]=tuple(e for e in sel if all(deg[i]==1 for i in e))
            byposition={}
            retained={}
            for x in configurations:
                prob={e:c*abs(f[spread(x,e)]) for e in edges}
                pm={}
                for subset,M in isolated.items():
                    p=math.prod(prob[e] if t else 1-prob[e] for e,t in zip(edges,subset))
                    pm[M]=pm.get(M,F(0))+p
                    for e in M:
                        key=labels(x,e)
                        retained[key]=retained.get(key,F(0))+p/4
                    prop+=1
                assert sum(pm.values())==1
                byposition[x]=pm
            correlations={}
            second=F(0)
            for x,pm in byposition.items():
                u={}
                for e in edges:
                    a=f[spread(x,e)]
                    p=retained.get(labels(x,e),F(0))
                    assert c*(1-2*c)*abs(a)<=p<=c*abs(a)
                    u[e]=lam*a/p if p else F(0)
                    assert abs(u[e])<=1
                    if p!=sum(z for M,z in pm.items() if e in M):
                        changes+=1
                law={}
                for s in signs:
                    density=sum(p*math.prod(1+u[i,j]*s[i]*s[j] for i,j in M) for M,p in pm.items())
                    assert density>=0
                    law[s]=density/16
                    second+=density*density/256
                    norm+=1
                assert sum(law.values())==1
                for i in vertices:
                    assert sum(s[i]*p for s,p in law.items())==0
                for e in complete:
                    i,j=e
                    val=sum(s[i]*s[j]*p for s,p in law.items())
                    key=labels(x,e)
                    correlations[key]=correlations.get(key,F(0))+val/4
                    direct+=1
            for (e,xi,xj),r in correlations.items():
                i,j=e
                target=f[2*(j-i)+xj-xi]*lam if e in edges else 0
                assert r==target
                pair+=1
            # E F^2 - 1 also directly bounded here for these fixed small examples.
            assert 1<=second<=1+8*n*lam**2*sq
    assert changes>0
    print("(107)-(108) proposal masks:",prop,"densities:",norm,"fixed-position moments:",direct,
          "endpoint moments:",pair,"different retention probabilities:",changes)



def kernel_checks():
    # Integral kernels on four disjoint cells, each with two equiprobable atoms.
    # Test (118) for rational h and nontrivial kernels by exact summation.
    rng=random.Random(610215)
    n=4
    states=list(itertools.product((0,1),repeat=n))
    tests=sample_count=0
    for trial in range(96):
        values=[[F(0)]*(2*n) for _ in range(2*n)]
        for x in range(2*n):
            for y in range(x):
                if y//2!=x//2:
                    values[x][y]=values[y][x]=F(rng.randint(-4,4),12)
        h=[F(rng.randint(-7,7),7) for k in range(2*n)]
        # Schur bound for these particular kernels.
        assert max(sum(map(abs,row))/2 for row in values)<=1
        FH=[sum(v*t for v,t in zip(row,h))/2 for row in values]
        hs=sum(v*v for row in values for v in row)/4
        lifted=trace=dot=F(0)
        cond=[F(0)]*(2*n)
        for bits in states:
            picks=[2*i+t for i,t in enumerate(bits)]
            for x in picks:
                g=sum(values[x][y]*h[y] for y in picks)
                trace+=sum(values[x][y]**2 for y in picks)/len(states)
                lifted+=g**2/len(states)
                dot+=h[x]*g/len(states)
                cond[x]+=g*2/len(states)
            sample_count+=1
        assert cond==FH
        assert dot==sum(u*v for u,v in zip(h,FH))/2
        assert trace==hs
        assert lifted<=sum(t*t for t in h)
        tests+=1
    # Nonzero clipping example with 4096 cells. Each cell hits its rare subregion
    # with probability 1/4096. The full kernel has row norm <=1 and op norm <1.
    # A sampled complete graph of k hits has eigenvalues k-1 and -1.
    big=4096
    cut=32
    p=F(1,big)
    clips=0
    for k in [2,4,31,32,33,34,35,64,128,256,512,big]:
        off=F(max(k-1-cut,0),k)
        unclipped=F(k-1,k)+F(1,k)
        assert unclipped==1
        assert (k-1)*off<=F((k-1)**2,cut)
        if k>cut+1: clips+=1
        assert off<=F(k-2,cut)
    # Conditional on two hits, E(k-2)=(big-2)/big.  The normalized off-diagonal
    # residual has all three norms in (116) at most (big-2)/(big*cut).
    assert (big-1)*p<1 and (big-2)*p/cut<1/cut
    mix=0
    for length in range(1,50):
        a=[F(rng.randint(-5,5),8) for _ in range(length+1)]
        acc=sum(F(1,2*4**j)*(a[j]-a[j+1]/4) for j in range(length))
        assert 2*acc==a[0]-a[-1]/4**length
        assert sum(F(1,2*4**j) for j in range(length))<F(2,3)
        mix+=1
    # (131), piecewise affine integrals at the breakpoints.
    tri=0
    for j in range(1,100):
        s=F(j,17)
        d=lambda x:max(0,1-x/s)/s-max(0,1-x/(2*s))/(2*s)
        knots=[F(0),2*s/3,s,2*s]
        one=sq=total=F(0)
        for a,b in zip(knots,knots[1:]):
            u,v=d(a),d(b)
            one+=(b-a)*(abs(u)+abs(v))
            total+=(b-a)*(u+v)
            sq+=2*(b-a)*(u*u+u*v+v*v)/3
        assert one==F(2,3) and total==0 and sq*s==F(1,6)
        tri+=1
    print("(118)-(131) rational kernels:",tests,"samples:",sample_count,
          "nontrivial spectral cuts:",clips,"mixtures:",mix,"triangles:",tri)



def joining_checks():
    rng=random.Random(150627)
    # (135),(145),(148): symmetric signed coupling on a random invariant label.
    # Row-sum normalizations and both constants on the zero-frequency part.
    count=positive=negative=0
    for l in range(2,6):
        for trial in range(300):
            d=[F(rng.randint(1,12),13) for _ in range(l)]
            measure=[]
            for polarity in range(2):
                mat=[[F(0) for j in range(l)] for i in range(l)]
                for i in range(l):
                    for j in range(i):
                        mat[i][j]=mat[j][i]=F(rng.randint(0,8),64*l*l)
                for i in range(l):
                    mat[i][i]=F(1,4*l)-sum(mat[i])
                    assert mat[i][i]>=0 and sum(mat[i])==F(1,4*l)
                measure.append(mat)
            B=[[measure[0][i][j]-measure[1][i][j]/2 for j in range(l)] for i in range(l)]
            xi,delta=F(1,8),F(3,8)
            def bilinear(u,v):
                return sum(B[i][j]*u[i]*v[j] for i in range(l) for j in range(l))
            mean=sum(d)/l
            mom=sum(t*t for t in d)/l
            center=[t-mean for t in d]
            deltaE=xi*mom-bilinear(d,d)
            assert deltaE==xi*(mom-mean*mean)-bilinear(center,center)
            assert abs(deltaE)<=2*delta*(mom-mean*mean)
            assert 2*deltaE==sum(B[i][j]*(d[i]-d[j])**2 for i in range(l) for j in range(l))
            if deltaE>0: positive+=1
            if deltaE<0: negative+=1
            count+=1
    assert positive and negative
    # (143)-(144), examples with repeated harmonics and random relative amplitudes.
    # Fourth roots of unity and independent common labels allow exact arithmetic.
    orbit=0
    for a,b,c,d in itertools.product(range(1,4),repeat=4):
        # phase laws A cos(x+Y) + B cos(2x+2Y+Z), Z invariant and Y uniform
        def val(j,u,amp,sign):
            return a+amp*[1,0,-1,0][(j+u)%4]+sign*[1,-1][(j+u)%2]
        for j,k in itertools.product(range(4),repeat=2):
            pairs=sum(val(j,u,h,g)*val(k,u,h,g)
                      for h,g,u in itertools.product((b,c),(d,-d),range(4)))
            lhs=F(pairs,16)
            rhs=a*a+F(b*b+c*c,4)*[1,0,-1,0][(j-k)%4]+d*d*[1,-1][(j-k)%2]
            assert lhs==rhs
            assert [1,-1][(j+1)%2]==-[1,-1][j%2]
            orbit+=1
    print("(135)-(148) signed couplings:",count,"positive:",positive,"negative:",negative,
          "common-label rotations:",orbit)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run Python in normal mode with assertions enabled.")
    ranks()
    score_identity()
    penalty()
    example()
    barriers()
    anchor_estimates()
    thermodynamic_checks()
    tilt_validations()
    window_validations()
    matching_checks()
    kernel_checks()
    joining_checks()
    print("All finite checks passed. No infinite-volume conclusion is inferred.")
