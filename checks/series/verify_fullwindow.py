#!/usr/bin/env python3
"""Reproducible finite checks for [F]. Python >=3.11, standard library only.
All calculations use exact integers and fractions. No proof of a Gibbs limit.
"""
from fractions import Fraction as Q
from itertools import product
from math import comb
from random import Random

if not __debug__:
    raise SystemExit("Assertions are required")
rng = Random(161227)

def dot(a,b):
    assert len(a)==len(b)
    return sum(x*y for x,y in zip(a,b))
def eye(n):
    return [[Q(i==j) for j in range(n)] for i in range(n)]
def tr(A):
    return [list(v) for v in zip(*A,strict=True)]
def mv(A,f):
    return [dot(a,f) for a in A]
def mm(A,B):
    return [[dot(x,y) for y in tr(B)] for x in A]
def plus(A,B):
    return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def linear(c,V):
    return [dot(c,w) for w in tr(V)]
def vec(n):
    return [Q(rng.randrange(-3,4),rng.randrange(1,5)) for _ in range(n)]
def invdet(A):
    n=len(A)
    rows=[list(map(Q,a))+z for a,z in zip(A,eye(n))]
    det=Q(1)
    for i in range(n):
        pivot=next((j for j in range(i,n) if rows[j][i]),None)
        if pivot is None: return None,Q(0)
        if i!=pivot: rows[i],rows[pivot]=rows[pivot],rows[i];det=-det
        v=rows[i][i]
        det*=v
        rows[i]=[x/v for x in rows[i]]
        for j in range(n):
            if j!=i and rows[j][i]:
                d=rows[j][i]
                rows[j]=[y-x*d for x,y in zip(rows[i],rows[j])]
    return [r[n:] for r in rows],det
def sqjet(a):
    return [sum(comb(j,t)*a[t]*a[j-t] for t in range(j+1)) for j in range(len(a))]
def op(d,k):
    return [k[3],k[1]-d*k[2],d*k[1]-k[0]-d*d*k[2]/2]

def symbols():
    count=0
    for d in (Q(1,3),Q(2,9),Q(7,8)):
        for a in product((Q(-2),Q(-1,3),Q(0),Q(2,5),Q(1)),repeat=4):
            x,y,z,w=a
            obs=linear([1,2*x,-2*x],[op(d,sqjet(a)),op(d,[d,Q(1),Q(0),Q(0)]),op(d,a)])
            assert obs==[6*y*z,2*x-2*d*y*y,x*x-d*d*y*y]
            assert op(d,[d*d,2*d,Q(2),Q(0)])==[0,0,0]
            count+=1
    # Unit rods at d=1/3, susceptibility c=d(1-d)^2, exact density jets.
    d=Q(1,3);c=Q(4,27);dc=1-4*d+3*d*d;ddc=-4+6*d
    assert dc==0 and ddc==-2 and 1/c==Q(27,4)
    assert -ddc/c**2==Q(729,8)
    # Second row of (F30) divided by the common nonzero c-dot.
    assert invdet([[2*c,c*c],[2,2*c]])[1]==2*c*c
    print("F14,F16,F20-F21,F29-F31 | exact symbol jets",count,"| rod c",c,"| density curvature",ddc)

def hessian():
    # Quadratic and cubic tensors of a finite free energy.
    # k_j are d-derivatives of gradient at u=0, T_j of -Hessian.
    # For a real fixed vector f compute first derivatives by differentiating
    # T(x)h(x)=P k(x), then separately use the M_i action and root drift.
    count=0;right=0
    for _ in range(64):
        n=6;d=Q(rng.randrange(1,9),10);fourth=Q(13,3)
        blank=eye(n)
        k=[vec(n) for _ in range(5)]
        matrices=[]
        for j in range(4):
            A=[vec(n) for _ in range(n)]
            matrices.append(plus(mm(tr(A),A),blank) if j==0 else plus(A,tr(A)))
        T,T1,T2,T3=matrices
        inv=invdet(T)[0]
        f=vec(n);dr=-dot(k[3],f)/fourth
        # A sum of cubes gives a symmetric third-order tensor.
        cubes=[vec(n) for _ in range(3)]
        def D_T(g):
            return [[sum(a[i]*a[j]*dot(a,g) for a in cubes) for j in range(n)] for i in range(n)]
        def doP(K):
            return tr([op(d,a) for a in tr(K)])
        b=doP(k);h=[mv(inv,row) for row in b]
        kval=[linear([dr,-1],[k[i+1],mv(matrices[i],f)]) for i in range(4)]
        db=doP(kval)
        # Each P also differentiates its own density coefficients.
        db[1]=linear([1,-dr],[db[1],k[2]])
        db[2]=linear([1,dr,-dr*d],[db[2],k[1],k[2]])
        for i in range(3):
            z=mv(inv,linear([1,-1,-dr],[db[i],mv(D_T(f),h[i]),mv(T1,h[i])]))
            densitypart=[k[4],linear([-d],[k[3]]),linear([-d*d/2],[k[3]])][i]
            dh=mv(inv,linear([1,-1],[densitypart,mv(T1,h[i])]))
            Mf=linear([1,1],[doP([mv(A,f) for A in matrices])[i],mv(D_T(h[i]),f)])
            assert z==linear([-1,dr],[mv(inv,Mf),dh])
            count+=1
        # Specify k at the first three sites, plus r,T0,P0 by the last three.
        B=[a[3:] for a in h];Bi,det=invdet(B)
        if not det: continue
        window=vec(3);R,T0,P0=vec(3)
        y=linear([R,-1],[k[1][:3],window])
        tail=mv(Bi,linear([1,-1],[[-fourth*R,T0,P0],mv([a[:3] for a in h],y)]))
        y=y+tail;fstar=mv(inv,y)
        assert mv(T,fstar)==y
        assert mv(b,fstar)==[-fourth*R,T0,P0]
        assert linear([-1,R],[y,k[1]])[:3]==window
        right+=1
    assert right>=60
    print("F12,F23,F28 | Hessian derivatives",count,"| independent window reconstructions",right)

def finite_rank():
    nver=0;sing=0
    for n in (3,5,7,9):
        for k in (1,2,3,4):
            for _ in range(15):
                U=[vec(k) for _ in range(n)]
                V=[vec(n) for _ in range(k)]
                B=eye(n)
                for i in range(n):
                    B[i][i]=Q(rng.randrange(1,8),5)
                Bi,d=invdet(B)
                left=invdet(plus(B,mm(U,V)))[1]
                right=d*invdet(plus(eye(k),mm(V,mm(Bi,U))))[1]
                assert left==right
                nver+=1
            U=[a[:k]+[Q(0)]*max(0,k-n) for a in eye(n)]
            V=[[-x for x in row] for row in tr(U)]
            assert invdet(plus(eye(n),mm(U,V)))[1]==0
            assert invdet(plus(eye(k),mm(V,U)))[1]==0
            sing+=1
    print("F47-F48 | finite-rank determinants",nver,"| forced singular cases",sing)

def paths():
    # Two increasing rational responses that agree by composition, not scaling.
    ok=0;bad=0
    for x,t in product(range(20),range(21)):
        w=Q(x,20);lam=Q(t,20)
        Dp=lambda u:1/(2-u)+1/(2*(1-u))
        Dq=lambda u:1/(1-u)
        g=lambda u:1-1/Dp(u)
        assert g(0)==0
        assert Dq(g(lam**2*w))==Dp(lam**2*w)
        assert 0<=g(lam**2*w)<=g(w)<1
        if Dq(lam**2*g(w))!=Dp(lam**2*w):bad+=1
        ok+=1
    assert bad==19*19
    print("F50-F51 | exact spectral identities",ok,"| naive scaling failures",bad)

def cylinders():
    # Finite toy curves made of polynomials on successive unit intervals.
    # Each added 1 at bit l fixes all earlier full polynomial pieces, not only endpoints.
    depth=11; qcount=0;pcount=0;changed=0
    data={}
    for bits in product([0,1], repeat=depth):
        shifts=[i for i in range(1,depth+1) if bits[i-1]]
        curve=[]
        for j in range(1,depth+1):
            amp=sum(1<<(i-1) for i in shifts if i<j)
            curve.append((1,amp,-amp)) # exact coefficients on x in [0,1]
        for l in range(1,depth+1):
            k=bits[:l]; cut=tuple(curve[:l])
            assert data.setdefault(k,cut)==cut
            pcount+=1
            if bits[l-1] and l<depth:
                assert curve[l]!=curve[l-1]
                changed+=1
            # An adaptive and discontinuous exact test on the integrated curve.
            v=Q(sum(6+a for _,a,_ in cut),6)
            for index in (0,1,2,3):
                q=Q(v.numerator//v.denominator+index,1)
                assert (abs(q-v)<2)==(abs(q-sum(Q(6+a,6) for _,a,_ in data[k]))<2)
                qcount+=1
    assert len(data)==2**(depth+1)-2
    print("F73-F74 | prefix and whole-piece equalities",pcount,"| changes beyond kept window",changed,"| answer membership tests",qcount)

if __name__=="__main__":
    symbols()
    hessian()
    finite_rank()
    paths()
    cylinders()
    print("PASS | finite rational tests only, no verification of analytic continuation or thermodynamic limits")
