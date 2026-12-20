"""Exact finite checks for manuscript B. Uses Python 3.11+ standard library only.
No routine here tests an infinite-volume or computability assertion.
"""
from fractions import Fraction as F
from math import isqrt
from itertools import product
from functools import lru_cache

if not __debug__:
    raise SystemExit("Assertions must be enabled")

def add(x,y):
    return x[0]+y[0],x[1]+y[1]

def neg(x):
    return -x[1],-x[0]

def dif(x,y):
    return add(x,neg(y))

def mul(x,y):
    v=[a*b for a in x for b in y]
    return min(v),max(v)

def scale(x,y):
    return mul((x,x),y)

def singleton(x):
    v=F(x)
    return v,v

def fixed(n,d):
    a=abs(n)
    return ("-" if n<0 else "")+str(a//10**d)+"."+str(a%10**d).zfill(d)

def outer(x,d=13):
    lo=int(x[0]*10**d//1)
    hi=-int((-x[1]*10**d)//1)
    assert lo<=hi and F(lo,10**d)<=x[0]<=x[1]<=F(hi,10**d)
    return "["+fixed(lo,d)+", "+fixed(hi,d)+"]"

@lru_cache(None)
def log_base(x,n):
    assert 1<=x<=2
    u=(x-1)/(x+1)
    v=u
    total=F(0)
    for j in range(n):
        total+=2*v/(2*j+1)
        v*=u*u
    return total,total+2*v/((2*n+1)*(1-u*u))

@lru_cache(None)
def ln(x,n=33):
    x=F(x)
    assert x>0
    j=x.numerator.bit_length()-x.denominator.bit_length()
    y=x/F(2)**j
    if y<1:
        j-=1
        y*=2
    assert 1<=y<2
    return add(log_base(y,n),scale(j,log_base(F(2),n)))

def sq(x):
    assert x>=0
    den=10**36
    a=isqrt((x.numerator*den**2)//x.denominator)
    assert F(a,den)**2<=x<F(a+1,den)**2
    return F(a,den),F(a+1,den)

def high_root(x):
    # Whole interval evaluation of ((1-x)+sqrt((1+x)^2-1/(1-x)))/2.
    a,b=x
    u=(1+a)**2-1/(1-b)
    v=(1+b)**2-1/(1-a)
    assert 0<u<=v
    return (1-b+sq(u)[0])/2, (1-a+sq(v)[1])/2

def r_and_log(x):
    lo,hi=x
    assert 0<lo<=hi<1
    a=lo/(1-lo)
    b=hi/(1-hi)
    return (a,b),(ln(a)[0],ln(b)[1])

def H(x):
    p,l=r_and_log(x)
    return dif(add(p,l),scale(8,x))

def sigma(x):
    _,l=r_and_log(x)
    return mul(x,dif(singleton(1),l))

def hard_rods():
    # The sign test contains no black-box evaluation of logarithms.
    x=(F("0.102845497827520"),F("0.102845497827522"))
    y=high_root(x)
    assert x[1]<F(1,3)<y[0]
    for I in (x,y):
        assert 8*I[1]*(1-I[0])**2<1
    L=singleton(x[0]); R=singleton(x[1])
    dL=dif(H(high_root(L)),H(L))
    dR=dif(H(high_root(R)),H(R))
    assert dL[0]>0>dR[1]
    f=H(x)
    g=H(y)
    h=max(f[0],g[0]),min(f[1],g[1])
    assert h[0]<=h[1]
    rho=scale(F(1,2),add(x,y))
    val=scale(F(1,2),add(sigma(x),sigma(y)))
    gap=dif(sigma(rho),val)
    assert F('0.2336028319602')<gap[0]<=gap[1]<F('0.2336028319605')
    print("a=8, theta=1/2: H(y)-H(x) signs", outer(dL,17),outer(dR,17))
    for name,I in [('r1',x),('r2',y),('field',h),('rho',rho),
                   ('I0',dif(val,singleton(1))),('Gamma_min',gap)]:
        print(name,outer(I))
    g=scale(F(1,2),dif(singleton(1),ln(F(2))))
    delta=scale(2,add(singleton(1),ln(F(2))))
    assert F('.1534264097200')<g[0]<g[1]<F('.1534264097201')
    print("wrong field: Gamma",outer(g),"Delta",outer(delta))

def ks_constants():
    # Exponential inequalities on [0,tau] use exp(x)<=1/(1-x).
    t=F(1,1000)
    assert F(1,2)/(1-2*t)<F(502,1000)
    assert (F(1,4)+t/2)/(1-t)<F(1,2)
    # exp(x)-1-x <= x^2/(2(1-x)); all coefficients used are increasing.
    assert 1/(2*(1-t))<=1
    assert 1/(1-t)+4/(1-2*t)<10
    assert 10*t<F(4,5)*(1-t)
    b1,b2=F(1,4)+F(1,64),F(3,5)
    # (1-t^2)/(1+b1*t)>1-t/2>(1+t^2)/(1+b2*t)
    assert F(1,2)-b1 > (1-b1/2)*t
    assert b2-F(1,2) > (1+b2/2)*t
    print("KS contraction, sensitivity, two density endpoints: rational bounds OK")

def annuli():
    count=0
    for d in (1,2,3,5):
        q=F(1,2**d)
        n=9
        for on in product((False,True),repeat=n):
            lhs=rhs=F(0)
            h=0
            for j in range(1,n+1):
                if on[j-1]:
                    h+=2**(j*d)
                    rhs+=(1-q**(n-j+1))/(1-q)
                lhs+=q**j*h
            assert lhs==rhs
            count+=1
    print("annulus prefix identity including end correction:",count)


def weight_prod(values):
    q=F(1)
    for v in values:q*=v
    return q

def mark_check():
    # Three regions, two possible sites per region. Soft attraction and repulsion.
    X=list(product(range(4),repeat=3))
    E=[(0,1),(0,2),(1,2)]
    bit=lambda v,i:(v>>i)&1
    n=lambda v:bit(v,0)+bit(v,1)
    sign=[1,-1,-1,1]
    branches=0
    atoms=0
    for seed in range(4):
        W=(F(1,2),F(2,3),F(4,3),F(7,4))
        def site(i,x):
            return ((F(3,2)**bit(x,0))*(F(5,4)**bit(x,1))
                    *(W[(i+seed)%4] if x==3 else F(1)))
        def interaction(i,j,u,v):
            return weight_prod(W[(seed+3*i+j+l+2*r)%4]
                               for l,r in product(range(2),repeat=2)
                               if bit(u,l)*bit(v,r))
        weights={x:weight_prod(site(i,x[i]) for i in range(3))*
                   weight_prod(interaction(i,j,x[i],x[j]) for i,j in E) for x in X}
        z=sum(weights.values())
        prior={x:w/z for x,w in weights.items()}
        joint={}
        for x in X:
            no=[F(1,2)**(n(x[i])**2+n(x[j])**2)/interaction(i,j,x[i],x[j])
                for i,j in E]
            assert all(0<u<=1 for u in no)
            for edges in product((0,1),repeat=3):
                p=prior[x]*weight_prod(1-u if e else u for u,e in zip(no,edges))
                if not p:continue
                pinned=tuple(sorted({i for (a,b),e in zip(E,edges) if e for i in (a,b)}))
                key=edges,pinned,tuple(x[i] for i in pinned)
                joint.setdefault(key,{})[x]=p
        K=[]
        for i in range(3):
            layer=[site(i,u)*F(1,2)**(2*n(u)**2) for u in range(4)]
            K.append([v/sum(layer) for v in layer])
        assert sum(sum(tab.values()) for tab in joint.values())==1
        for alpha in (F(1,2**14),-F(1,2**14)):
            initial={x:F(0) for x in X}
            target={x:F(0) for x in X}
            base=[F(0)]*3
            for (edges,pinned,_),tab in joint.items():
                branches+=1
                free=[i for i in range(3) if i not in pinned]
                mass=sum(tab.values())
                assert len(tab)==4**len(free)
                for i in free:base[i]+=mass
                for x,p in tab.items():
                    atoms+=1
                    conditional=weight_prod(K[i][x[i]] for i in free)
                    assert conditional*mass==p
                    changed=weight_prod(K[i][x[i]]+alpha*sign[x[i]] for i in free)
                    assert conditional/2<=changed<=2*conditional
                    initial[x]+=p
                    target[x]+=mass*changed
            assert initial==prior and sum(target.values())==1
            # A conditionally independent change must leave cross pairs unchanged.
            for j in range(6):
                for k in range(j,6):
                    change=sum((target[x]-prior[x])*bit(x[j//2],j%2)*
                               bit(x[k//2],k%2) for x in X)
                    assert change==(alpha*base[j//2] if j!=k and j//2==k//2 else 0)
            # Sum of conditional chi-square divergences bounds KL after unmarking.
            sum_chi=sum(alpha**2 *base[i]*sum(1/k for k in K[i]) for i in range(3))
            assert 0<sum_chi<1000*alpha**2
    print("marked channels (two signs), conditional layers:",branches,"joint atoms:",atoms)

def interval_log(x):
    # Round the rigorous atanh interval outwards before adding (rational arithmetic).
    lo,hi=ln(x,23)
    m=10**20
    return F(lo*m//1,m),F(-((-hi*m)//1),m)

def exact_entropy():
    # Verify the identities behind (B39) and (B40) on a small system.
    # Two choices of boundary, each with two neighbouring binary sites.
    # The trial penalises count by (127/128)^(N^3) and uses no exterior field.
    # Computation checks the sign of the cubic penalty and interaction correction.
    G=F(2,3); R=F(7,5); penalty=F(127,128)
    xlist=list(product((0,1),repeat=2))
    def average(weights,values):
        z=singleton(0)
        for i,p in enumerate(weights):
            z=add(z,scale(p,values[i]))
        return z
    def kl(q,p):
        return average(q,[interval_log(u/v) for u,v in zip(q,p)])
    assertions=0
    for true_pair in [F(3,5),F(4,3)]:
        for trial_pair in [F(2,5),F(3,2)]:
            for env in [F(5,4),F(2,7)]:
                xw=[G**sum(x)*true_pair**(x[0]*x[1])*env**x[0] for x in xlist]
                yw=[R**sum(x)*trial_pair**(x[0]*x[1])*penalty**(sum(x)**3)
                    for x in xlist]
                p=[w/sum(xw) for w in xw]
                r=[w/sum(yw) for w in yw]
                for t in [F(1,512),-F(1,512)]:
                    q=[u+t*(1 if x[0]==x[1] else -1) for u,x in zip(p,xlist)]
                    assert all(v>0 for v in q) and sum(q)==1
                    rhs=add(interval_log(sum(xw)),average(q,
                           [interval_log(v/u) for v,u in zip(yw,xw)]))
                    rhs=dif(rhs,kl(q,p))
                    margin=dif(interval_log(sum(yw)),rhs)
                    corrected=dif(margin,kl(q,r))
                    assert margin[0]>0 and corrected[0]<=0<=corrected[1]
                    assert corrected[1]-corrected[0]<F(1,10**16)
                    change=average([v-u for v,u in zip(q,p)],
                              [interval_log((trial_pair/true_pair)**(x[0]*x[1])*
                                            (R/G)**sum(x)/env**x[0]) for x in xlist])
                    balance=dif(change,scale(t,interval_log(trial_pair/true_pair)))
                    assert balance[0]<=0<=balance[1]
                    assertions+=1
    print("entropy, exterior field and pair correction comparisons:",assertions)

def finite_tails():
    # The factor two in (B146) and the close-pair counting in (B160).
    pairs=count=0
    for n in range(1,6):
        for x in product(range(7),repeat=n):
            total=sum(x)
            if total>2*n:
                assert 2*n*sum(a*(a-1) for a in x)>=total**2
                count+=1
    for a in range(-80,81):
        for b in range(-80,81):
            assert abs(abs(a)-abs(b)-abs(a-b))<=2*abs(b)
            pairs+=1
    print("dense configurations:",count,"tail scalar inequalities:",pairs)

def cell_occupancy():
    # A discrete analogue for (B194), (B196)-(B199). The three observed
    # sites interact even after the other six site states are revealed.
    N=9
    xlist=[x for x in product((0,1),repeat=N) if not any(x[i]*x[i+1] for i in range(N-1))]
    J=(1,4,7)
    exterior=[j for j in range(N) if j not in J]
    def law(z,seed=None):
        w=[]
        for x in xlist:
            adj=weight_prod(F(9,8) if (seed+j-i)%3==0 else F(8,9)
                         for i in range(N) for j in range(i+2,N) if x[i]*x[j]) if seed is not None else 1
            w.append(z**sum(x)*adj)
        return [u/sum(w) for u in w]
    def kl(q,p):
        t=singleton(0)
        for u,v in zip(q,p):
            if u:
                assert v>0
                t=add(t,scale(u,interval_log(u/v)))
        return t
    def marginal(law,ind):
        d={}
        for x,p in zip(xlist,law):
            word=tuple(x[j] for j in ind)
            d[word]=d.get(word,0)+p
        return d
    def step_kl(q,p):
        return kl([q,1-q],[p,1-p])
    def prob(z):
        return z/(1+z)
    pure=[F(1,2),F(6)]
    A,B=(law(z) for z in pure)
    mix=[(x+y)/2 for x,y in zip(A,B)]
    # Alter the three-site moment while holding all one- and two-site
    # moments fixed. The reference chain below is uniform on hard-core words.
    new=[u+((-1)**sum(x)*F(1,10**9) if not any(x[i] for i in exterior) else 0)
         for x,u in zip(xlist,mix)]
    assert min(new)>0 and sum(new)==1 and new!=mix
    for i in range(N):
        for j in range(i,N):
            assert marginal(mix,[i,j])==marginal(new,[i,j])
    ref=[F(1,len(new))]*len(new)
    def offset(P):
        return dif(scale(F(1,2),add(kl(A,P),kl(B,P))),kl(new,P))
    offset0=offset(ref)
    hist=nonempty=chains=0
    for seed in range(3):
        target=law(F(2),seed)
        cross=dif(offset(target),offset0)
        assert cross[0]<=0<=cross[1] and cross[1]-cross[0]<F(1,10**16)
        for z,Q in zip(pure,[A,B]):
            lo=prob(2*F(8,9)**8)
            hi=prob(2*F(9,8)**8)
            delta=max(lo-prob(z),prob(z)-hi)
            assert delta>0
            D=kl(Q,target)
            qm=marginal(Q,exterior); pm=marginal(target,exterior)
            total=kl([qm[k] for k in qm],[pm[k] for k in qm])
            bound=F(0)
            for j,site in enumerate(J):
                ind=exterior+list(J[:j])
                q0,q1=[marginal(Q,h) for h in (ind,ind+[site])]
                p0,p1=[marginal(target,h) for h in (ind,ind+[site])]
                for k in q0:
                    hist+=1
                    q=q1.get(k+(1,),0)/q0[k]
                    p=p1.get(k+(1,),0)/p0[k]
                    term=step_kl(q,p)
                    total=add(total,scale(q0[k],term))
                    if k[ind.index(site-1)]+k[ind.index(site+1)]:
                        assert p==q==0
                    else:
                        nonempty+=1
                        assert q==prob(z) and lo<=p<=hi
                        assert term[0]>=2*delta**2
                        bound+=q0[k]*2*delta**2
            err=dif(total,D)
            assert err[0]<=0<=err[1] and err[1]-err[0]<F(1,10**15)
            assert D[0]>=bound>0
            chains+=1
    print("occupancy, entropy identities, histories, clear guards:",chains,hist,nonempty)


if __name__=='__main__':
    hard_rods()
    ks_constants()
    annuli()
    mark_check()
    exact_entropy()
    finite_tails()
    cell_occupancy()
    print("PASS. Finite rational checks only.")
