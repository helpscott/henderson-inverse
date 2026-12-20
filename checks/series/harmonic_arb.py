#!/usr/bin/env python3
"""Optional standalone real-ball calculation of O5 with J=3.
Requires python-flint with Arb. Does not assume H3's exact root location:
the two-equation root is enclosed here as well. H3 globality is separate.
"""
from flint import arb as R, arb_series as S, ctx
if not __debug__:
    raise SystemExit("Use assertions")
ctx.prec=170
order=16
ctx.cap=order+1

def block(t,z,w,e):
    # Y0 = u + x + w T_2(x) + p T_3(x) = (x-z)*P, p=0 for all evaluations.
    # x=z+e*d*t^3, t=sin(pi*y/2), y in [0,1]. Use the exact factorization
    # to make the formerly singular inverse second moment smooth at t=0.
    d=1-e*z
    x=z+e*d*t**3
    P=1+2*w*(x+z)
    J=3*((1+t)*d/((1+t+t*t)*(1+e*x))).sqrt()/2
    v=(P*d)**(R(1)/3)
    Z=e*v*t
    U=J*t*t
    m=U*Z
    y=[m, U*Z**2, J/(v*v),U*Z**4,U*Z**5]
    a=list(y)
    a.append(m*(4*x**3-3*x))
    for k in ('z','w','p'):
        if k=='z':
            xp=1-t**3
            jlog=(-e/d-e*xp/(1+e*x))/2
            vlog=(-e/d+2*w*(xp+1)/P)/3
        elif k=='w':
            jlog=0
            vlog=2*(x+z)/P/3
        elif k=='p':
            jlog=0
            vlog=(4*(x*x+x*z+z*z)-3)/P/3
        a.extend(q*(jlog+n*vlog) for q,n in zip(y,(1,2,-2,4,5),strict=True))
    return a

def integrals(z,w,N):
    out=[R(0)]*21
    h=R(1)/(2*N)
    for j in range(N):
        mid=h*(2*j+1)
        ts=[(S([mid+d,h])*R.pi()/2).sin() for d in [0,R(0,h)]]
        for e in (1,-1):
            v,u=[block(t,z,w,e) for t in ts]
            for i,(f,g) in enumerate(zip(v,u,strict=True)):
                assert f.prec>order and g.prec>order
                out[i]+=sum(f[l]/(l+1) for l in range(0,order,2))+g[order]/(order+1)
    m,A,B,C,F,V3,*D=[x/N for x in out]
    u=-z-w*(2*z*z-1)
    fun=[u-A*m,A*B-R(3)/2]
    G=[]
    for j,du in enumerate((-1-4*w*z,1-2*z*z,3*z-4*z**3)):
        dm,dA,dB,dc,df=D[5*j:5*j+5]
        G.append([du-dA*m-A*dm,dA*B+A*dB])
    return fun,G,(m,A,B,C,F,V3,D)

def calc(N):
    z,w=R("-.43811448391674"),R("-.38234072686243")
    rad=R("1e-12")
    f,_,_=integrals(z,w,N)
    Z,W=z+R(0,rad),w+R(0,rad)
    _,G,Y=integrals(Z,W,N)
    (a,c),(b,d),(p,q)=G
    det=a*d-b*c
    assert det<R("-0.25")
    inv=[[d/det,-b/det],[-c/det,a/det]]
    K=[[x.mid() for x in row] for row in inv]
    assert abs(K[0][0]*K[1][1]-K[0][1]*K[1][0])>1
    for i in range(2):
        err=sum(abs((i==j)-sum(K[i][k]*G[j][k] for k in range(2))) for j in range(2))
        bnd=abs(sum(K[i][k]*f[k] for k in range(2)))/rad
        assert err<R("0.000001") and bnd<R("0.30")
    zp,wp=[-row[0]*p-row[1]*q for row in inv]
    m,A,B,C,F,V3,D=Y
    dm,dA,dB,dC,dF=[zp*D[i]+wp*D[i+5]+D[i+10] for i in range(5)]
    assert (dA*B+A*dB).contains(0)
    rootA=A.sqrt()
    mu=m/rootA
    mup=(dm-m*dA/(2*A))/rootA
    b4=C/A**2-1
    b4p=(dC-2*C*dA/A)/A**2
    nu=F/A**2/rootA
    nup=(dF-5*F*dA/(2*A))/A**2/rootA
    # Physical harmonic coefficient eta=2*p/(A*V3).  All derivatives above
    # are with respect to p along the two implicitly determined coefficients.
    dp=A*V3/2
    R1p=((nup-nu*mup/mu)/mu-(nu/mu-1)*b4p/b4)/b4*dp
    R2p=(b4p+4*b4*mu*mup/(1-mu**2))/(1-mu**2)**2*dp
    print("N",N,"det",det,"E(X cos(3theta))",V3/rootA)
    print("dR1/deta",R1p,"dR2/deta",R2p)
    assert not any(x.contains(0) for x in (V3,R1p,R2p))
    return V3/rootA,R1p,R2p

if __name__=='__main__':
    v1=calc(42)
    v2=calc(65)
    for a,b in zip(v1,v2,strict=True): assert a.overlaps(b)
    print("J=3, c_s=0. Non-vanishing confirmed by interval Taylor quadrature.")
