from math import log,exp,lgamma
def bisect(fn,a,b):
    if fn(a)==0:return a
    if fn(b)==0:return b
    if fn(a)*fn(b)>0:raise ValueError((a,b,fn(a),fn(b)))
    for _ in range(95):
        c=(a+b)/2
        if c==a or c==b or fn(c)==0:return c
        if fn(c)*fn(a)<0:b=c
        else:a=c
    return (a+b)/2

def coex(a=8.):
    def inv(r):return 1/(r*(1-r)**2)-a
    l=bisect(inv,1e-13,1/3)
    u=bisect(inv,1/3,1-1e-13)
    def h(r):
        s=r/(1-r)
        return log(s)+s-a*r
    def roots(y):
        f=lambda r:h(r)-y
        r=bisect(f,1e-14,l)
        R=bisect(f,u,1-1e-13)
        return r,R
    def val(y,r):
        return r*(1+log((1-r)/r))+y*r+0.5*a*r*r
    def gap(y):
        r,R=roots(y)
        return val(y,r)-val(y,R)
    y=bisect(gap,h(u),h(l))
    r,R=roots(y)
    assert 0<r<l<u<R<1
    assert abs(gap(y))<3e-13
    assert max(abs(h(x)-y) for x in (r,R))<1e-12
    assert max([val(y,x/1000.) for x in range(1,1000)])<val(y,r)+1e-14
    return y,r,R,val(y,r)

def rod_sum(L,h,a):
    terms=[0.]+[h*n+a*n*n/(2*L)+n*log(L-n+1)-lgamma(n+1) for n in range(1,L+1)]
    m=max(terms)
    return (m+log(sum(exp(x-m) for x in terms)))/L

def rod_energy_checks():
    for X,L,V in [([0.,1.,2.3,4.],2.,4.3),([.25,1.3,7.,8.2,9.4],4.75,10.),([0.1,5.,10.],31.,11.)]:
        def g(v):return max(0.,1.-abs(v)/L)/L
        H=sum(g(x-y) for x in X for y in X if x<y)
        cuts=sorted(set(X+[x-L for x in X]))
        sq=sum((b-a)*sum((a+b)/2<x<=(a+b)/2+L for x in X)**2 for a,b in zip(cuts,cuts[1:]))
        assert abs(H-sq/(2*L**2)+len(X)/(2*L))<1e-10
        assert H>=len(X)**2/(2*(V+L))-len(X)/(2*L)-1e-10
if __name__=='__main__':
    rod_energy_checks()
    print('Rod convolution identities: PASS')
    for a in [7.,8.,10.]:
        H,x,y,P=coex(a)
        print(f'a={a:.0f}, h={H:.12f}, z={exp(H):.12f}, low={x:.12f}, high={y:.12f}, max={P:.12f}')
        print('  finite block upper bounds before subtracting z:')
        for L in [10,100,1000,10000]:
            C=rod_sum(L,H,a)
            print(f'    L={L:5d}, value={C:.10f}, difference={C-P:.10f}')
            assert C>=P-1e-9
        assert 0<C-P<.001
