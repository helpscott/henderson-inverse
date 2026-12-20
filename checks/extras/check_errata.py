"""核对两处勘误和几个有限代数步骤。只使用标准库，不检验无限体积或渐近一致性。"""
from fractions import Fraction as Q
from itertools import product
from collections import Counter
if not __debug__:
    raise RuntimeError("需要开启断言")

def cell_errors():
    count = 0
    for n, k, length in product(range(1, 81), range(17), (Q(1,2), Q(1,11), Q(3,4))):
        eps=Q(1,2**n)
        avg=Q(k,16)
        err=eps*Q(2*n,2*n+1)
        residual=err*(avg+Q(1,n))*length
        assert residual<=(1+Q(1,n))*eps*length
        if k==16:
            assert residual>eps*length
        count+=1
    print("N7   回乘误差的有理数测试",count)

def window():
    # 一维反例在整个开区间上成立。右边指数为严格负，所以其指数函数严格小于一。
    assert sum(2**(j+1) for j in range(4))==30
    assert Q(1,2)/Q(5,2)==Q(1,5)
    for k in range(1,128):
        x=2+Q(k,128)
        assert 2<x<3 and 0<2*x<6 and x>min(1,6/2)
    # 一般修复中 0 < |x| <= 1 < 2^n，d 为平方数时还能用有理数检查缩放后的半径。
    for rootd,n,r0 in product(range(1,16),range(1,17),(Q(1,8),Q(6),Q(200))):
        r=min(Q(1),r0/(rootd+1))
        assert r<2**n and (rootd+1)*r<=r0
    print("G109 窗口外反例点",127,"缩小半径后的边界测试",15*16*3)

def graph():
    hits=[]
    # 两个标记组。检验树约束、二价顶点的两个差分以及半边数。
    for m in range(101):
        for m2 in range(m+1):
            for ell in range(m+1,2*m+7):
                if 2*ell < 2+3*(m-m2)+2*m2:
                    continue
                if m-ell-2*m2>=-1:
                    hits.append((m,m2,ell))
    assert hits==[(0,0,1)]
    print("K58  枚举 m <= 100 后可能达到主阶的 (m, m2, l)",hits)

# 在非交换的自由代数中核对左右余项。字母顺序就是相乘顺序。
def add(*polys):
    out=Counter()
    for p in polys:
        out.update(p)
    return {k:v for k,v in out.items() if v}
def mul(*polys):
    p={"":1}
    for q in polys:
        p=add(*({u+v:a*b} for u,a in p.items() for v,b in q.items()))
    return p
def sub(p,q):
    return add(p,{w:-c for w,c in q.items()})
def residual():
    H,N,P,I=({"H":1},{"N":1},{"P":1},{"":1})
    T=add(P,mul(P,N,P))
    E=sub(mul(H,P),I)
    F=sub(mul(P,H),I)
    assert sub(mul(sub(H,N),T),I)==sub(mul(E,add(I,mul(N,P))),mul(N,P,N,P))
    assert sub(mul(T,sub(H,N)),I)==sub(mul(add(I,mul(P,N)),F),mul(P,N,P,N))
    print("L94  左右余项各自与展开式相等，未交换因子")
def diagonal():
    total=Q(1,4)
    for r in range(1,257):
        total+=Q(1,2**(r+3))
        assert total+Q(1,2**(r+3))==Q(3,8)<1
    # 检查在代表性指数上存在严格有序的分配，数据本身不用于证明速率。
    for i in range(1,300):
        beta=Q(2,3)+Q(i,900)
        arr=[Q(2,3)+(beta-Q(2,3))*Q(k,5) for k in range(6)]
        assert all(x<y for x,y in zip(arr,arr[1:]))
    print("Z62  后续预算的部分和加余项恒等于 3/8，检查了 256 个截点")
    print("L76  指数严格次序检查",299)
if __name__=="__main__":
    cell_errors()
    window()
    graph()
    residual()
    diagonal()
