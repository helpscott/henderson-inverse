"""Integer interval proof for the m=2 continuum grid in the paper.

No third-party library. The proof uses no floating point operation, no
pre-rounded logarithms and no result imported from the Decimal experiments.
Each (lo,hi) represents the closed interval [lo/B,hi/B]. Every assert must run.
Candidate pressures use integer Laurent polynomials in exp(1/4). Every one
of 625*10625 candidates is compared, for both boundaries and both penalties.
"""
from itertools import product
from math import factorial

BITS=88
B=1<<BITS
UNIT=(B,B)
ZERO=(0,0)
T=range(-8,9)
GRID=tuple(product(range(-2,3),repeat=4))

def ceildiv(x,y):
    assert y>0
    return -((-x)//y)
def add(x,y):
    return x[0]+y[0],x[1]+y[1]
def sub(x,y):
    return x[0]-y[1],x[1]-y[0]
def times(c,x):
    return (c*x[0],c*x[1]) if c>=0 else (c*x[1],c*x[0])
def scale(x,c):
    assert c>0
    return x[0]//c,ceildiv(x[1],c)
def mul(x,y):
    v=(x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1])
    return min(v)//B,ceildiv(max(v),B)
def invert(x):
    assert x[0]>0
    return (B*B)//x[1],ceildiv(B*B,x[0])
def powtable(x,n):
    a=[UNIT]
    for _ in range(n): a.append(mul(a[-1],x))
    return a

def ep(x):
    """exp(x/B) for integer 0<=x<=B by positive terms and a tail bound."""
    assert 0<=x<=B
    l=u=v=w=B
    for k in range(1,30):
        v=v*x//(k*B)
        w=ceildiv(w*x,k*B)
        l+=v
        u+=w
    # Beyond degree 29, tail <= 2/30! < 1/B for x/B in [0,1].
    assert 2*B<factorial(30)
    return l,u+1
E=ep(B//4)
powers=powtable(E,96)
Z={i:x for i,x in enumerate(powers)}
Z.update({-i:invert(x) for i,x in enumerate(powers) if i})

def log_small(num,den):
    """Enclose log(num/den) for ratio between 1 and 2."""
    assert den<=num<=2*den
    # log = 2 sum u^(2j+1)/(2j+1), 0<=u<=1/3.
    z=(num-den)*B
    d=num+den
    lm,um=z//d,ceildiv(z,d)
    left=lm*lm//B
    right=ceildiv(um*um,B)
    a=b=0
    for j in range(30):
        a+=lm//(2*j+1)
        b+=ceildiv(um,2*j+1)
        lm=lm*left//B
        um=ceildiv(um*right,B)
    # Neglected tail <= (9/4)*3^(-61) < 1/B.
    assert 9*B<4*3**61
    return 2*a,2*b+1

LOG2=log_small(2,1)
def logend(X):
    i=X.bit_length()-1
    assert i>=0
    return add(log_small(X,1<<i),times(i-BITS,LOG2))
def ilog(x):
    return logend(x[0])[0],logend(x[1])[1]

def data(q):
    # Exact trial contact coefficients have signs in {-2,-1,0,1,2}
    # in units of 1/4. The generating activity is exp(1).
    w=[Z[-i] for i in q]+[UNIT]
    jump=[sub(x,y) for x,y in zip(w,[ZERO]+w)]
    def residual(n):
        assert n%4==0
        xi=invert(ep(n//4))
        x=powtable(xi,8)
        total=ZERO
        for i,a in enumerate(jump,4):
            total=add(total,mul(a,x[i]))
        return sub(mul(Z[4],total),(n,n))
    a,b=B//4,4*B
    assert residual(a)[0]>0>residual(b)[1]
    # The equivalent normalization integral is strictly decreasing.
    for _ in range(55):
        m=(a+b)//2
        v=residual(m)
        if v[0]>0: a=m
        elif v[1]<0: b=m
        else: raise ArithmeticError("Bisection indeterminate")
    p=(a,b)
    xi=invert((ep(a//4)[0],ep(b//4)[1]))
    x=powtable(xi,8)
    total=ZERO
    for i,c in enumerate(jump,4):
        s=add(UNIT,scale(times(i,p),4))
        total=add(total,mul(c,mul(x[i],s)))
    rho=mul(mul(p,p),invert(mul(Z[4],total)))
    assert 0<rho[0]<=rho[1]<B
    # First gap lower bound on [1,4]: z*exp(-1/2)*exp(-4 max(p-1,0)).
    # A lower bound for z*exp(-1/2) is exp(1/2).
    assert b<=B+B//4
    sufficient=mul(Z[2],invert(ep(4*max(b-B,0))))
    assert sufficient[0]>rho[1]
    common=mul(rho,mul(Z[4],invert(p)))
    K=[mul(common,mul(w[i-4],sub(x[i],x[i+1]))) for i in range(4,8)]
    assert all(v[0]>0 for v in K)
    return rho,K

def coefficients(q,periodic):
    # Step weights jump at quarters 4,5,6,7,8. Each jump is a
    # Laurent polynomial in E, with E^0 on the last (unbounded) bin.
    jumps=[]
    prev=None
    for j,a in enumerate(q+(0,),4):
        jumps.append((j,-a,1))
        if prev is not None: jumps.append((j,prev,-1))
        prev=-a
    poly={(0,0):1}
    sectors=[]
    for n in range(1,9):
        nextpoly={}
        for (slack_used,k),val in poly.items():
            for j,h,sign in jumps:
                key=slack_used+j,k+h
                if key[0]<32:
                    nextpoly[key]=nextpoly.get(key,0)+sign*val
        nxt={key:v for key,v in nextpoly.items() if v}
        source=nxt if periodic else poly
        terms={}
        for (used,power),v in source.items():
            c=(32*(32-used)**(n-1) if periodic else (32-used)**n)
            terms[power]=terms.get(power,0)+v*c
        assert all(x>=0 for x in terms.values())
        den=factorial(n)*4**n
        # Sum of coefficients is obtained at E=1: the exact bare rod sector.
        raw=8*(8-n)**(n-1) if periodic else (9-n)**n
        assert sum(terms.values())==raw*4**n
        value=ZERO
        for k,c in terms.items(): value=add(value,times(c,Z[k]))
        sectors.append(scale(value,den))
        poly=nxt
    return sectors

def table(periodic):
    out=[]
    for q in GRID:
        coeffs=coefficients(q,periodic)
        P=[]
        for t in T:
            z=UNIT
            for n,c in enumerate(coeffs,1):
                z=add(z,mul(c,Z[t*n]))
            y=sub(scale(ilog(z),8),UNIT)
            assert y[1]-y[0]<B//10**16
            P.append(y)
        # Penalty in units of 1/32000 for lambda=1/1000.
        penalty=B*(32*max(map(abs,q))+sum(i*i for i in q))
        out.append((q,P,penalty))
    return out

def winners(rows,rho,K):
    # All scores are now in units 1/(32000 B), including the penalty.
    field_cost=[times(-t,rho) for t in T]
    bound=10**15*B
    best=[bound,bound]
    upper=[bound,bound]
    second=[bound,bound]
    win=[None,None]
    for q,P,pen in rows:
        cost=ZERO
        for a,b in zip(q,K): cost=add(cost,times(a,b))
        v,u=cost
        # Exact enumeration. Only the smallest two lower bounds within each
        # row can affect the global smallest two, for either penalty.
        small=nextsmall=big=bound
        idx=None
        for t,(p0,p1),(l,h) in zip(T,P,field_cost):
            s=4*p0+l
            if s<small:
                nextsmall,small,big,idx=small,s,4*p1+h,t
            elif s<nextsmall:
                nextsmall=s
        for j,extra in enumerate((0,pen)):
            a=(small+v)*8000+extra
            if a<best[j]:
                second[j]=min(best[j],(nextsmall+v)*8000+extra)
                best[j]=a
                upper[j]=(big+u)*8000+extra
                win[j]=(q,idx)
            elif a<second[j]: second[j]=a
    ans=[]
    for j in (0,1):
        # A disjoint winner interval proves a strict global minimum on the grid.
        assert upper[j]<second[j]
        ans.append((*win[j],second[j]-upper[j]))
    return ans

def main():
    assert __debug__, "Certification requires assertions"
    d={q:data(q) for q in GRID}
    print("Integer enclosures, scale 2^88, 55 bisections per input; strict separation required.")
    for periodic in (False,True):
        rows=table(periodic)
        count=[0,0]
        gap=[10**15*B]*2
        error=[0,0]
        for truth,(rho,K) in d.items():
            ans=winners(rows,rho,K)
            for j,(q,t,g) in enumerate(ans):
                count[j]+=int(q==truth and t==4)
                error[j]+=sum(abs(a-b) for a,b in zip(q,truth))
                gap[j]=min(gap[j],g)
        for j in (0,1):
            scaled=gap[j]*10**10//(32000*B)
            print("periodic" if periodic else "free",("lambda=1/1000" if j else "lambda=0"),
                  f"joint exact={count[j]}/625, mean pair L1={error[j]}/5000,",
                  f"all winner gaps >= {scaled} x 10^-10")
    print("Enclosed 2 x 625 x 10625 distinct field/grid scores; both penalties checked.")

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Assertions disabled")
    main()
