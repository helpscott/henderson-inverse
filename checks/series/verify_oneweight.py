#!/usr/bin/env python3
"""Exact finite checks for [L]. Python 3.11+, standard library only.
No claim about infinite-volume convergence, uniqueness, or Baire germs.
"""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial as fac, prod
from collections import defaultdict
from random import Random

if not __debug__:
    raise SystemExit("requires assertions")
rng=Random(16122026)

def tails():
    # F_l is the height on [l,l+1), the base for exp(e) is q.
    tests=0
    for vals,q,H,z in product(product(range(2),repeat=7),[1,2],range(1,9),[0,1]):
        n=len(vals)
        E=[0]+[v*q**(l+1) for l,v in enumerate(vals,1)]
        A=sum(m*max(E[m:2*m]) for m in (1,2,4))
        Q=[max(E[l:]) for l in range(1,n+1)]
        assert sum(Q)<=2*A
        assert H*sum(Q[H-1::H])<=sum(Q)
        B=[]
        for j in range(n+3):
            s=sum(v for l,v in enumerate(vals,1) if (j-1)*H<=l<(j+1)*H)
            B.append((s+z*(j==0))*q**(j*H))
        assert B[-1]==0
        U=sum(max(B[k:]) for k in range(len(B)))
        assert U<=6*q**H*(A+z)
        tests+=1
    # (L32), exact, with arbitrary nonnegative bilateral sequences
    convtests=0
    for _ in range(1200):
        q=rng.choice((1,2,3))
        v={i:rng.randrange(8) for i in range(-8,9)}
        w={i:rng.randrange(5) for i in range(-6,7)}
        def Bnorm(z):
            return sum(max(u*q**abs(i) for i,u in z.items() if abs(i)>=k)
                       for k in range(1+max(map(abs,z))))
        conv=defaultdict(int)
        for i,vi in v.items():
            for j,wj in w.items(): conv[i+j]+=vi*wj
        assert Bnorm(conv)<=8*Bnorm(v)*Bnorm(w)
        convtests+=1
    return tests,convtests

def connected(n,edges):
    adj=[set() for _ in range(n)]
    for i,j in edges:
        adj[i].add(j);adj[j].add(i)
    seen={0};todo=[0]
    while todo:
        k=todo.pop()
        for v in adj[k]-seen:
            todo.append(v);seen.add(v)
    return len(seen)==n

def paths():
    cases=0;multi=0
    for n in range(2,8):
        chords=[(i,j) for i in range(n) for j in range(i+2,n)]
        orig={(i,i+1) for i in range(n-1)}
        for mask in range(1<<len(chords)):
            edges=orig|{e for k,e in enumerate(chords) if mask>>k&1}
            keep=[0]
            while keep[-1]<n-1:
                i=keep[-1];keep.append(max(j for k,j in edges if k==i))
            assert all((i,j) not in edges for a,i in enumerate(keep)
                       for j in keep[a+2:])
            updated=orig.copy();jumps=0
            for i,j in zip(keep,keep[1:]):
                updated.remove((i,i+1));updated.add((i,j))
                jumps+=int(j!=i+1)
            assert len(updated)==n-1 and connected(n,updated)
            assert updated<=edges
            assert all((i,j) in updated for i,j in zip(keep,keep[1:]))
            # No clique may occupy three retained vertices.
            assert all(not {(i,j),(i,k),(j,k)}<=edges
                       for i,j,k in combinations(keep,3))
            cases+=1;multi+=int(jumps>=2)
    assert multi>0
    return cases,multi

def decode(seq,n):
    d=[1]*n
    for v in seq:d[v]+=1
    deg=d.copy()
    ed=[]
    for v in seq:
        i=d.index(1)
        ed.append((i,v));d[i]=0;d[v]-=1
    ed.append(tuple(i for i,q in enumerate(d) if q))
    return ed,deg

def trees():
    cases=0
    for n in range(2,8):
        total=0
        for s in product(range(n),repeat=n-2):
            edges,d=decode(s,n)
            assert len(edges)==n-1 and connected(n,edges)
            total+=prod(fac(x) for x in d)
            p=[max(d[i],d[j]) for i,j in edges]
            # At any vertex, every 1/p is bounded by 1/degree.
            assert all(p[k]>=d[v] for k,edge in enumerate(edges) for v in edge)
            assert prod(p)<=prod(x**x for x in d)
            # Sum of three incident witness vertices never charges a
            # triple label on all three possible tree edges.
            adj={tuple(sorted(e)) for e in edges}
            assert not any((i,j) in adj and (j,k) in adj and (i,k) in adj
                           for i,j,k in combinations(range(n),3))
            cases+=1
        assert total==fac(n-2)*comb(3*n-3,n-2)
        assert total<=8**n*fac(n)
    return cases

def products():
    # Bernoulli inputs, supports expanded by one at both ends.
    # Compare direct marked partition coefficients to the sums over
    # disjoint anchor sets, then compare both to the direct spin sum.
    sites=(0,1,3,5,7,9)
    anchors=[(0,),(1,),(3,),(5,),(7,),(9,),(0,3),(1,5),
             (0,7,9),(3,7),(0,),(9,)]
    ns=[set(y for x in a for y in (x-1,x,x+1)) for a in anchors]
    vars_=sorted(set.union(*ns))
    # Each item uses the product of one or two signs. Thus the moment
    # is the parity sum in the independent input space, with arbitrary
    # signed rational coefficients for the strengths.
    def parity(i):
        l=sorted(anchors[i])
        return (1<<vars_.index(l[0])) | (1<<vars_.index(l[-1]))
    pars=[parity(i) for i in range(len(ns))]
    vals=[F((-1)**i*(1+i%4),31+i) for i in range(len(ns))]
    def flags(i):
        return 1<<(i-10) if i>=10 else 0
    raw=[F(0)]*4
    acts=defaultdict(F)
    for mask in range(1<<len(anchors)):
        items=[i for i in range(len(anchors)) if mask>>i&1]
        par=0;w=F(1);m=0
        for i in items:
            w*=vals[i];par^=pars[i];m|=flags(i)
        if par: w=F(0)
        raw[m]+=w
        if not items: continue
        cc=connected(len(items),[(a,b) for a,b in combinations(range(len(items)),2)
                                 if ns[items[a]]&ns[items[b]]])
        ends=sorted({v for i in items for v in anchors[i]})
        cc2=connected(len(ends),[(a,b) for a,b in combinations(range(len(ends)),2)
            if ends[b]-ends[a]<=2 or any(ends[a] in anchors[i] and
                                           ends[b] in anchors[i] for i in items)])
        assert cc==cc2
        if cc and w:
            acts[(sum(1<<v for v in ends),m)]+=w
    z=[F(0)]*4
    def add(free,start,m,w):
        z[m]+=w
        for k,((E,b),v) in enumerate(entries[start:],start):
            if E&~free or b&m:continue
            use=E|(E>>1)|(E<<1)|(E>>2)|(E<<2)
            add(free&~use,k+1,m|b,w*v)
    entries=list(acts.items())
    add(sum(1<<v for v in sites),0,0,F(1))
    assert z==raw and z[0]!=0
    direct=[F(0)]*4
    for f in product((-1,1),repeat=len(sites)):
        spin=dict(zip(sites,f))
        a=[v*spin[min(e)]*(spin[max(e)] if len(e)>1 else 1)
           for v,e in zip(vals,anchors)]
        base=prod(1+x for x in a[:10])/2**len(sites)
        for m in range(4):
            direct[m]+=base*(a[10] if m&1 else 1)*(a[11] if m&2 else 1)
    assert direct==raw and raw[0]*raw[3]!=raw[1]*raw[2]
    return len(anchors),len(acts),1<<len(anchors),2**len(sites)


def partition_words(n):
    if n==1:
        yield (0,)
        return
    for w in partition_words(n-1):
        for j in range(max(w)+2):
            yield w+(j,)

def push():
    # Ordinary 4-point cumulant: retain collisions of the two pairs.
    # Encode oriented tree-edge coordinates, eliminate a wide edge by l.
    tests=diags=swap=0
    for w in partition_words(4):
        if w[0]==w[1] or w[2]==w[3]:continue
        n=max(w)+1
        for seq in product(range(n),repeat=n-2):
            edges,_=decode(seq,n)
            p=[None]*n;p[0]=(0,)*(n-1)
            for _ in range(n):
                for i,(v,u) in enumerate(edges):
                    if (p[v] is None)==(p[u] is None):continue
                    if p[v] is None: v,u=u,v
                    r=list(p[v]);r[i]+=1;p[u]=tuple(r)
            a=[y-x for x,y in zip(p[w[0]],p[w[1]])]
            b=[y-x for x,y in zip(p[w[2]],p[w[3]])]
            assert any(a) and any(b)
            for k,bk in enumerate(b):
                if not bk:continue
                assert abs(bk)==1
                beta=a[k]*bk
                co=[a[i]-beta*b[i] for i in range(n-1)]
                assert co[k]==0 and (beta or any(co))
                assert abs(beta)<=1 and max(map(abs,co))<=2
                for x in product(range(-2,3),repeat=n-1):
                    h,l=(sum(i*j for i,j in zip(z,x)) for z in (a,b))
                    assert h==beta*l+sum(i*j for i,j in zip(co,x))
                    assert bk*(l-sum(i*j for s,(i,j) in enumerate(zip(b,x)) if s!=k))==x[k]
                    tests+=1
                    if beta and not any(co):
                        if beta==1:diags+=1
                        else:swap+=1
                        assert n==2
    return tests,diags,swap

class Dual:
    """Exact first-order nilpotent arithmetic."""
    def __init__(self,w,d=0):self.w,self.d=F(w),F(d)
    def __add__(self,o):
        if not isinstance(o,Dual):o=Dual(o)
        return Dual(self.w+o.w,self.d+o.d)
    __radd__=__add__
    def __neg__(self):return Dual(-self.w,-self.d)
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return o+(-self)
    def __mul__(self,o):
        if not isinstance(o,Dual):o=Dual(o)
        return Dual(self.w*o.w,self.w*o.d+self.d*o.w)
    __rmul__=__mul__
    def inv(self):return Dual(1/self.w,-self.d/self.w**2)

def profile():
    # A toy finite moving mixture depends on the nonquadratic component.
    # Shift both weights and evaluation points, keep spectral heights fixed.
    tot=0
    for strength,mean,z,shape in product(range(1,6),range(-3,4),range(-3,4),range(-2,3)):
        w=F(strength,9);wq=w/3
        dh=F(shape,7)
        def H(x,w):return (x-w).inv()-x.inv()
        def b(x,w):return 1/(x-w)**2-1/x**2
        def val(change=True,move=True):
            a=Dual(F(1,3),dh if move else 0)
            d=Dual(F(2,5),dh/2 if move else 0)
            e=Dual(F(4,5),dh/3 if move else 0)
            lam=Dual(0,1 if change else 0)
            # F'' increment from a d^2 term plus Z(d)=z*d^3
            def x(y):return 2+y*y+lam*(2*mean+6*z*y)
            return a*H(x(d),w)+(1-a)*H(x(e),w)-H(3+d,wq)
        B=Q=F(0)
        for a,d in [(F(1,3),F(2,5)),(F(2,3),F(4,5))]:
            B+=a*b(2+d*d,w)
            Q-=a*b(2+d*d,w)*6*z*d
        Q+=val(False,True).d
        assert val().d==-2*mean*B+Q
        tot+=1
    return tot

def mm(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def add(A,B): return [[x+y for x,y in zip(r,s)] for r,s in zip(A,B)]
def mul(a,A):return [[a*x for x in r] for r in A]
def norm(A): return max(sum(map(abs,r)) for r in A)
def inverse_test():
    # Dense rational matrices H,P are exact inverses. With rank one N
    # an identity for both residuals replaces a floating tolerance.
    tot=0
    for n in range(2,10):
        I=[[F(i==j) for i in range(n)] for j in range(n)]
        for h in (F(1,2),F(4,5),F(7,3)):
            J=[[F(1,n)]*n for _ in range(n)]
            H=add(I,mul(h,J));P=add(I,mul(-h/(1+h),J))
            assert mm(P,H)==I and mm(H,P)==I
            N=[[F(j==0,n) for j in range(n)] for i in range(n)]
            G=add(H,mul(-1,N))
            PN=mm(P,N);NP=mm(N,P)
            U=add(P,mm(PN,P))
            assert mm(U,G)==add(I,mul(-1,mm(PN,PN)))
            assert mm(G,U)==add(I,mul(-1,mm(NP,NP)))
            assert norm(mm(N,PN))<=F(1,n**2)
            tot+=1
    return tot

if __name__=="__main__":
    print("L13 envelope and L32 convolution cases",*tails())
    print("intersection graphs and paths with multiple shortcuts",*paths())
    print("labelled trees in L46, L49 and L52",trees())
    print("product factors, aggregated activities subsets and spin states",*products())
    print("L83 labelled coordinates, same and reversed coincidences",*push())
    print("L74 exact moving-profile derivatives",profile())
    print("L92-L94 two-sided finite inverse identities",inverse_test())
    print("All checks use exact finite arithmetic. No infinite-volume step is certified.")
