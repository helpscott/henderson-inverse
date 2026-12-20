"""Finite rational checks of Gaussian completion, torus padding, proxy inverses
and the two envelope projections used for marked and unmarked locations."""
from fractions import Fraction as F
from itertools import product
from random import Random
from sys import flags
if flags.optimize:
    raise SystemExit("Rerun with assertions enabled.")

def matrix(n,func):
    return [[F(func(i,j)) for j in range(n)] for i in range(n)]

def unit(n):
    return matrix(n,lambda i,j:int(i==j))

def add(A,B,c=1):
    return [[x+c*y for x,y in zip(row1,row2)] for row1,row2 in zip(A,B)]

def scale(A,c):
    return [[x*c for x in row] for row in A]

def dot(x,y):
    return sum(a*b for a,b in zip(x,y))

def mm(A,B):
    return [[dot(row,col) for col in zip(*B)] for row in A]

def chain(*mats):
    a=mats[0]
    for b in mats[1:]:a=mm(a,b)
    return a

def InvDet(A):
    n=len(A)
    B=[a+u for a,u in zip(A,unit(n))]
    det=1
    for i in range(n):
        k=next(k for k in range(i,n) if B[k][i])
        if k!=i:
            B[k],B[i]=B[i],B[k]
            det*=-1
        piv=B[i][i]
        det*=piv
        B[i]=[x/piv for x in B[i]]
        for j in range(n):
            if j==i:continue
            v=B[j][i]
            B[j]=[x-v*y for x,y in zip(B[j],B[i])]
    ret=[row[n:] for row in B]
    assert mm(A,ret)==unit(n)
    return ret,det

def circ(n,row):
    return matrix(n,lambda i,j: row[(i-j)%n])

def Gaussian_check():
    tested=detchecks=defect=0
    for n in range(4,10):
        I=unit(n)
        # A compact filter, once full-rank and once with zero Fourier modes.
        for core in (2,4):
            B=circ(n,[F(core,6),F(1,6)]+[F(0)]*(n-3)+[F(1,6)])
            C=mm(B,B)
            chi=F(4,27)
            P,det=InvDet(add(I,C,chi))
            V=mm(C,P)
            Q,det2=InvDet(add(I,V,-chi))
            assert mm(V,Q)==C and det*det2==1
            assert chain(B,P,B)==V
            detchecks+=1
            # W and V are already periodized. Bare zero diagonals exclude
            # nonzero self-images, here modelled by independent rational offsets.
            W=add(scale(V,F(9,10)),scale(I,F(1,50)))
            w0=sum(W[0])
            v0=sum(V[0])
            bareW=W[0][0]-F(1,101)
            bareV=V[0][0]+F(1,131)
            d=F(1,3)
            r=F(5,16)
            z=F(2,101)
            y=z+v0*(r-d)+(v0-w0)*d+(bareW-bareV)/2
            delta=add(V,W,-1)
            for N in product((0,1),repeat=n):
                def quad(M,vec=N):
                    return sum(x*dot(row,vec) for x,row in zip(vec,M))/2
                k=sum(N)
                direct=(z-w0*d+bareW/2)*k+quad(W)-bareW*k/2
                recentered=y*k-quad(delta)+(bareV-bareW)*k/2-n*v0*r*r/2+quad(V,tuple(x-r for x in N))
                assert direct==recentered
                wrong=recentered+k*((W[0][0]-V[0][0])-(bareW-bareV))/2
                defect+=int(wrong!=direct)
                tested+=1
    assert defect==tested-detchecks
    print("FR8-FR11:",detchecks,"covariances (including singular),",tested,"binary configurations, exact equality; wrong diagonal detected on",defect)

def inv_order():
    rng=Random(16022026)
    changes=0
    for case in range(240):
        n=2+case%4
        I=unit(n)
        H,P,N=(matrix(n,lambda i,j:F(rng.randrange(-3,5),rng.randrange(1,6))) for a in range(3))
        T=add(P,chain(P,N,P))
        A=add(H,N,-1)
        left=add(mm(A,T),I,-1)
        right=add(mm(T,A),I,-1)
        ltest=add(mm(add(mm(H,P),I,-1),add(I,mm(N,P))),chain(N,P,N,P),-1)
        rtest=add(mm(add(I,mm(P,N)),add(mm(P,H),I,-1)),chain(P,N,P,N),-1)
        assert (left,right)==(ltest,rtest)
        changes+=int(left!=right)
    assert changes>238
    print("L7: left and right residuals correct on 240 rational matrix triples;",changes,"distinct left/right pairs")

def norm(q,b):
    n=len(q)
    m=F(0)
    cost=F(0)
    for i in range(n//2,-1,-1):
        m=max(m,b**i*max(q[i],q[-i]))
        cost+=m
    return cost

def block_project():
    # b^M replaces exp(lambda). Check all signed circular offsets, including
    # a mixture of isolated peaks and many boundary-near weights.
    cases=0
    top=F()
    rng=Random(16022026)
    for M in (1,2,5,9,12):
        for n in (5,6,9):
            N=M*n
            for b in (F(1),1+F(1,2*M)):
                assert b**M<2
                for pos in range(N+3):
                    q=[int(i==pos) for i in range(N)] if pos<N else [rng.randint(0,9) for _ in range(N)]
                    # For a given starting point, the row to each other
                    # macro block is summed exactly over possible endpoints.
                    S=[0]+q+q
                    for i in range(1,len(S)):S[i]+=S[i-1]
                    def row(x,j):
                        z=(M*j-x)%N
                        return S[z+M]-S[z]
                    rows=[[row(x,j) for x in range(M)] for j in range(n)]
                    one=[max(v) for v in rows]
                    both=[sum(v) for v in rows]
                    tiny=norm(q,b)
                    oneval=norm(one,b**M)/tiny
                    bothval=norm(both,b**M)/(M*tiny)
                    assert bothval<=oneval<=24
                    top=max(top,oneval)
                    cases+=1
    print("FR2: circular weighted block checks =",cases,"; largest normalized one-endpoint ratio =",top)

if __name__=="__main__":
    Gaussian_check()
    inv_order()
    block_project()
    print("All finite operator checks passed.")
