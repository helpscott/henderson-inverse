"""Small-block dependence: exact laws of two last-cell decisions."""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
import sys
if sys.flags.optimize: raise RuntimeError('Assertions required')

def law(gap):
    count=Counter()
    n=gap+6
    for a in product(range(2),repeat=n):
        # noise index j is held at offset j+2
        active=lambda i:any(a[i:i+5])
        inside=lambda i:int(active(i) and active(i+1))
        count[(sum(a),inside(0),inside(gap))]+=1
    assert sum(count.values())==2**n
    print("gap",gap,":",2**n,"noise strings")
    for p in [Q(1,5),Q(1,3),Q(1,2),Q(5,6)]:
        mx=my=mxy=tot=0
        for (k,x,y),multiplicity in count.items():
            w=multiplicity*p**k*(1-p)**(n-k)
            tot+=w
            mx+=w*x
            my+=w*y
            mxy+=w*x*y
        assert tot==1 and mx==my
        cov=mxy-mx*my
        assert cov==(p**3*(1-p)**9 if gap==5 else 0)
        if p==Q(1,2) and gap==5: assert cov==Q(1,4096)
        print(" p =",p," covariance =",cov)
    # Exact identity for every Bernoulli p. Compare all coefficients
    # of binomial monomials p^k (1-p)^(N-k) in E(XY)-E(X)E(Y).
    from math import comb
    def mass(k,u,v):
        return sum(m for (c,a,b),m in count.items() if c==k and a>=u and b>=v)
    for i in range(2*n+1):
        left=sum(mass(j,1,1)*comb(n,i-j)-mass(j,1,0)*mass(i-j,0,1)
                 for j in range(max(0,i-n),min(n,i)+1))
        right=comb(2*n-12,i-3) if gap==5 and 0<=i-3<=2*n-12 else 0
        assert left==right,(gap,i,left,right)
    print(" polynomial identity checked in every coefficient")
for gap in (5,6,7): law(gap)
print("All support checks passed.")
