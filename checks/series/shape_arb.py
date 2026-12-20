#!/usr/bin/env python3
"""Certificate for Lemma H3. Needs Python 3 and python-flint.
Rational constants in the proof, Arb real balls, no black box optimizer.
Use standard Python (never -O)."""
from itertools import product
from flint import arb as R, arb_series as Series, ctx

if not __debug__:
    raise RuntimeError("must enable assertion checks")
ctx.prec = 150
order = 14
ctx.cap = order + 1

# Y = u + x + w(2x^2-1) with x=cos(theta)
# On branch e use x=z+e(1-ez)t^3. t=sin(pi*y/2), 0<=y<=1.
def fields(t, z, w, e):
    d = 1-e*z
    x = z+e*d*t**3
    xp = 1-t**3
    P = 1+2*w*(x+z)
    J = ((1+t)/(1+t+t*t)*d/(1+e*x)).sqrt()*3/2
    V = (P*d)**(R(1)/3)
    v = e*V*t
    m = J*t*t*v
    a = m*v
    b = J/V**2
    vals = [m, a, b, a*v*v, m*x, m*(2*x*x-1)]
    for i in (0,1):
        jlog = (-e/d-e*xp/(1+e*x))/2 if i==0 else 0
        vlog = (-e/d+2*w*(xp+1)/P)/3 if i==0 else 2*(x+z)/P/3
        vals.extend([m*(jlog+vlog), a*(jlog+2*vlog), b*(jlog-2*vlog)])
    return vals

def integrals(z,w,N=48):
    out = [R(0)]*12
    half = R(1)/(2*N)
    for j in range(N):
        mid = half*(2*j+1)
        # Taylor in units of half the panel width.
        ts=[(Series([mid+u,half])*R.pi()/2).sin() for u in [0,R(0,half)]]
        for e in (1,-1):
            f,g = [fields(t,z,w,e) for t in ts]
            for i in range(len(out)):
                assert f[i].prec > order and g[i].prec > order
                out[i] += sum(f[i][l]/(l+1) for l in range(0,order,2))+g[i][order]/(order+1)
    m,a,b,C,v1,v2,mz,az,bz,mw,aw,bw = [r/N for r in out]
    u=-z-w*(2*z*z-1)
    fun = (u-a*m,a*b-R(3)/2)
    jac = ((-1-4*w*z-az*m-a*mz,1-2*z*z-aw*m-a*mw),
           (az*b+a*bz,aw*b+a*bw))
    return fun, jac, (u,a,m/a.sqrt(),C/a**2,a*v1,a*v2/w,C)

def root():
    z,w=R("-.43811448391674"),R("-.38234072686243")
    radius=R("1e-12")
    f,_,_=integrals(z,w)
    Z,W=z+R(0,radius),w+R(0,radius)
    _,J,vals=integrals(Z,W)
    (a,b),(c,d)=J
    det=a*d-b*c
    print("residual",f,"det",det)
    print("box",Z,W,"values",vals,sep="\n")
    assert det < R("-.25")
    K = [[d/det,-b/det],[-c/det,a/det]]
    # Use the midpoint of each enclosure for an exact dyadic matrix.
    K = [[x.mid() for x in row] for row in K]
    assert abs(K[0][0]*K[1][1]-K[0][1]*K[1][0])>1
    tmp=[]
    for i in range(2):
        err=sum(abs((i==j)-sum(K[i][k]*J[k][j] for k in range(2))) for j in range(2))
        res=abs(sum(K[i][k]*f[k] for k in range(2)))
        print("contraction and margin",err,res/radius)
        tmp.append((err,res/radius))
    assert max(x[0].upper() for x in tmp)+max(x[1].upper() for x in tmp) < R("0.30")
    return Z,W,vals


U0, W0 = 20255, -38234
DEN = 100000
QDEN = 10**9
QLOW = [QDEN,427557962,457917965,457917965]
DLOW = 1099215963
RAD = 256
def local(Z,W,vals,N=1024):
    u,A,m,D,q1,q2,Q=vals
    assert D>R(DLOW)/QDEN and q1>R(QLOW[1])/QDEN and q2>R(QLOW[2])/QDEN
    assert R("4.67") < 2/q1 < R("4.69") and R("4.36") < 2/q2 < R("4.38")
    assert abs(m-R(".29019")) < R(".00001") and D < R("1.100")
    assert abs(u-R(U0)/DEN)<R(".000001") and abs(W-R(W0)/DEN)<R(".000001")
    a = R(U0)/DEN+R(0,R(1)/RAD)
    c = R(W0)/DEN+R(0,R(1)/RAD)
    d = R(0,R(1)/RAD)
    H = a*a+q1+q2*(c*c+d*d)
    Qmin = (Q**(R(3)/4)-2/R(RAD))**(R(4)/3)
    scale = R(".82")
    print("H/Q bound", H/Qmin)
    assert H < scale*Qmin
    # root windows -theta0+-eps, theta0+-eps
    eps = R(".0083")
    theta0 = Z.acos()
    for e in (-1,1):
        phi=theta0+e*eps
        assert e*(a+phi.cos()+c*(2*phi).cos()+d*(2*phi).sin())<0
    ang = R(0,eps)
    delta = R(0,eps)
    z = (theta0+ang).cos()
    C,S = delta.cos(),delta.sin()
    c2,s2=(2*delta).cos(),(2*delta).sin()
    cp=c*c2+d*s2
    dp=d*c2-c*s2
    assert C+2*cp*(R(0,1)+z)+2*dp*R(0,1)>0
    M = [[R(0)]*4 for i in range(4)]
    for j in range(N):
        t = ((R(2*j+1,1)*R.pi())/(4*N)).sin()
        # Avoid loss at x=+-1 by factoring the nonnegative square roots
        for e in (1,-1):
            D0=1-e*z
            x=z+e*D0*t**3
            sina=((R(2*j+1,1)*R.pi())/(4*N)).cos()*((1+t+t*t)/(1+t)*D0*(1+e*x)).sqrt()
            J=((1+t)/(1+t+t*t)*D0/(1+e*x)).sqrt()*3/2
            for sign in (1,-1):
                y=sign*sina
                P = C+2*cp*(x+z)+2*dp*y
                assert P>0
                weight = J/(P*D0)**(R(2)/3)
                xx=2*x*x-1
                v=[R(1),C*x-S*y,c2*xx-2*s2*x*y,s2*xx+2*c2*x*y]
                for l in range(4):
                    for h in range(4):
                        M[l][h]+=v[l]*v[h]*weight
    for l in range(4):
        for h in range(4):
            M[l][h] = [1,q1,q2,q2][l]*(l==h)-M[l][h]*scale/(6*N)
    print("Hessian pivots")
    for l in range(4):
        print(M[l][l].lower())
        assert M[l][l]>R([".46",".19",".04",".036"][l])
        for i in range(l+1,4):
            for j in range(l+1,4):
                M[i][j] -= M[i][l]*M[l][j]/M[l][l]


# Enclose all other directions in the five projective charts. For a
# vertex V/M, the exact integer represented by upper() bounds N times
# the trapezoid rule from above in units 1/2**(4*SHIFT).
SHIFT = 30
K = 1<<SHIFT
SCALE = K**4
def basis(N):
    co=[]
    for j in range(N):
        x=(R(2*j)/N).cos_pi()*K**3
        # choose an integer near the dyadic midpoint
        n=int(x.mid().floor().unique_fmpz())
        assert abs(x-n)<2
        co.append(n)
    return [(co[j],co[(2*j)%N],co[(N//4-2*j)%N]) for j in range(N)]
def upper(V,M,B):
    a,b,c,d=V
    a*=K**3
    err=2*(abs(b)+abs(c)+abs(d))
    total=0
    for x,y,t in B:
        z=(abs(a+b*x+c*y+d*t)+err+M-1)//M
        r=int(z**(1/3))+1  # a suggestion only
        if r**3<z: r += 1
        assert r**3 >= z
        total+=z*r
    return total

def insideBOX(v,M):
    # v is the low corner in the chart b=1
    for j,o in [(0,U0),(2,W0),(3,0)]:
        if (v[j]*DEN-o*M)*RAD < -DEN*M: return False
        if ((v[j]+1)*DEN-o*M)*RAD > DEN*M: return False
    return True

def proof():
    boxes=leaves=inside=vertex=evals=0
    for i,k in [(0,1),(1,1),(2,1),(2,-1),(3,1)]:
        delta=sum(QLOW)-QLOW[i]
        corners = [p[:i]+(0,)+p[i:] for p in product([0,1],repeat=3)]
        old=[]
        for side in ([0,-1] if i!=2 else [k]):
            v=[0,0,side,0]
            v[i]=k
            old.append(tuple(v))
        for dep in range(16):
            if not old: break
            M=1<<dep
            N=16*M
            B=basis(N)
            data={}
            nxt=[]
            for v in old:
                boxes+=1
                if i==1 and insideBOX(v,M):
                    inside+=1
                    continue
                ok=True
                for u in corners:
                    w=tuple(x+y for x,y in zip(v,u))
                    if w not in data:
                        h = 4*sum(q*x*x for q,x in zip(QLOW,w))-delta
                        # H_low(w/M)-variance budget = h/(4*QDEN*M*M)
                        Q = upper(w,M,B)*N+42*SCALE
                        # Q_exact <= Q/(SCALE*N*N)
                        data[w] = h>0 and Q**3*QDEN*(4*QDEN*M*M)**2 < DLOW*h*h*(SCALE*N*N)**3
                    if not data[w]:
                        ok=False
                        break
                if ok:
                    leaves+=1
                else:
                    for p in corners:
                        nxt.append(tuple(2*x+y for x,y in zip(v,p)))
            vertex+=len(data)
            evals+=len(data)*N
            print("chart",i,k,"depth",dep,"boxes",len(old),"vertices",len(data),"split",len(nxt)//8)
            old=nxt
        assert not old
    print("boxes,excluded leaves,local leaves,vertices,grid points:",boxes,leaves,inside,vertex,evals)
    assert boxes==8*(boxes-leaves-inside)+8
if __name__=="__main__":
    local(*root())
    proof()
