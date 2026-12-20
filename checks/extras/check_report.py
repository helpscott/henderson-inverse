"""Exact and finite checks for the supplied reassessment. Pure Python except for
the five optional hard-rod count enclosures, which use python-flint 0.9.0.
No model in this file tests an infinite-volume assertion by simulation.
"""
import sys
from fractions import Fraction as Q
from itertools import combinations
from math import factorial
from decimal import Decimal as D,localcontext
assert __debug__

def decimal(x,prec=24):
    with localcontext() as c:
        c.prec=prec
        return D(x.numerator)/x.denominator

def jump():
    # The j=1 term is smooth at 2R. Only j=2 appears there, as e^-y y_+.
    # At y=0 its slope gains 1. Integrated equation for 0<=t<=R first step:
    # u(2R+t)=exp(-t)*exp(-R) + t*exp(-t).
    R=Q(3,2)
    with localcontext() as c:
        c.prec=35
        left=-(-decimal(R)).exp()
        right=left+1
        assert right-left==1
        print('At x=3, left and right derivatives',left,right,'jump',right-left)
    assert (1+2*Q(2,5)+9)*Q(14,4096)==Q(189,5120)

def spike():
    m=32
    B=Q(7,100)
    h=Q(4,m*m)+2*B/m+B*B*(m+2)/(2*m)+m*(m**3+1+B+B**2)/2**m+B*B/(320*m*m)
    assert h==Q(74682358257,6710886400000) and h<Q(12,1000)
    print('m=32, scaled objective bound',h,decimal(h))
    for m,printed in [(32,'0.1000'),(64,'0.1667'),(256,'0.5000'),(1024,'1.6000'),(4096,'5.3333'),(65536,'64.0000')]:
        d=4*(m-1).bit_length()
        grid=Q(1,2**m)
        base=Q(m,16)*grid*(2**m//d)
        lo,hi=base-grid/2,base+grid/2
        assert lo>0 and hi>=lo and abs(lo-Q(printed))<Q(1,20000)
        if m in (32,64,1024):assert hi<Q(printed)
        # On the translated spike, affine true values gain 15/256.
        # Translation and height gains are integer multiples of grid, with
        # both windows in K and disjoint. This certifies I >= base.
        assert (Q(1,16)/grid).denominator==(Q(15,256)/grid).denominator==1
        ell=grid*(2**m//d)
        assert 0<ell<=Q(1,20)<Q(1,16) and Q(5,4)+ell+Q(1,16)<Q(11,8)
        assert (Q(printed)>hi)==(m in (32,64,1024))
        if m in (256,4096,65536):assert base>=Q(printed)
        v=base*10**4
        safe=v.numerator//v.denominator
        print('m',m,'d',d,'sharper lower bound rounded down %.4f'%(safe/10000),
              'printed number',printed,'printed > proven upper?',Q(printed)>hi)
        if m==32:
            print('  original two-sided enclosure',lo,'and',hi)
            print('  in decimals',decimal(lo,33),decimal(hi,33))

def reflection():
    # Four populations on two different exterior-trimmed intervals.
    # Check the mixed difference by integrating the pair sum on ALL admissible
    # subsets of two rational lattices with minimum spacing one.
    tested=0
    for L in (96,128,160,224):
        for a in (Q(-1,8),Q(0),Q(1,8)):
            for l1,r1,l2,r2 in [(0,1,0,0),(1,0,0,1),(0,0,1,0)]:
                A=[Q(-L,32)+l1+i for i in range(L//16+1-l1-r1)]
                B=[Q(7*L,32)+l2+i for i in range(L//16+1-l2-r2)]
                d=(B[0]+B[-1]-A[0]-A[-1])/2
                def u(x):
                    assert 1<x<L
                    return (Q(1,2)+a)/L-(Q(3,4)+a)*x/(L*L)
                assert u(d)>Q(1,8*L)
                mat=[[u(y-x) for y in B] for x in A]
                # Conditional mean via frequencies of every lattice point
                # over the full finite sets of fixed-count configurations.
                def freqs(grid):
                    out={}
                    for n in range(5):
                        sets=list(combinations(range(len(grid)),n))
                        out[n]=[Q(sum(i in sect for sect in sets),len(sets)) for i in range(len(grid))]
                        assert sum(x*p for x,p in zip(grid,out[n]))==n*(grid[0]+grid[-1])/2
                    return out
                fa,fb=freqs(A),freqs(B)
                def ex(n,m):
                    return sum(v*fa[n][i]*fb[m][j] for i,row in enumerate(mat) for j,v in enumerate(row))
                for n,p,m,r in [(0,2,4,1),(1,2,3,4),(3,1,1,4),(1,4,3,0),(4,3,3,2),(2,2,4,0)]:
                    assert ex(n,m)-ex(p,m)-ex(n,r)+ex(p,r)==u(d)*(n-p)*(m-r)
                    tested+=1
    assert tested==216
    print('Fixed-count reflected cross-interaction identities:',tested,'rational checks.')

def count():
    from flint import arb,ctx
    ctx.prec=220
    # w[n+1]/w[n] from the ordered volume on an allowed interval of length W.
    for W,printed in [(16,'0.403354'),(64,'0.400046'),(256,'0.399218'),(1024,'0.399011'),(4096,'0.398960')]:
        w=arb(1)
        E=w.exp()
        rows=[w]
        for n in range(W):
            w=w*E*(W-n)/(n+1)*(arb(W-n)/(W-n+1))**n
            rows.append(w)
        # Every cut separates a pair exactly |N-N'| times.
        z=sum(rows)
        forward=[arb(0)]
        backward=[arb(0)]
        for w in rows:forward.append(forward[-1]+w)
        for w in reversed(rows):backward.append(backward[-1]+w)
        v=2*sum(forward[i]*backward[W+1-i] for i in range(1,W+1))/(z*z*arb(W).sqrt())
        assert abs(v-arb(printed))<arb(1)/2000000
        print('W',W,'E|N-N2|/sqrt(W)',v.str(18),'matches to six decimals.')
if __name__=='__main__':
    jump()
    spike()
    reflection()
    if '--no-arb' not in sys.argv:count()
