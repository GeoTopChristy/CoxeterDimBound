"""Bounds for entire A components, assuming no D4 and no heavy edges.
Only integer lower or upper enclosures enter the certificate."""
from math import isqrt
from fractions import Fraction as Q
from path import down,mean,J2,M
if not __debug__:raise RuntimeError("enable assertions")
def lower(z):
    return down(z.numerator,z.denominator)
def estimate(r):
    n=r+1
    def D(i):return Q(2*i*(n-i),n)
    def k(i,j):
        if i>j:i,j=j,i
        return lower(Q(i*(n-j),j*(n-i)))
    def common(i):
        # simple contacts i,i+1. Contributions from other components only help.
        l=n-i
        ratio=Q(2*l*(l+1),(2*l-1)**2)/D(i)
        assert 0<ratio<1
        t=1-ratio
        return J2(t.numerator,t.denominator)
    def pair(i):
        a=k(i,i+1)
        def both(x,y):return max((x+y)//2,(M+a)*max(x,y)//(2*M))
        def mix(t):
            # t finite, t+1 ideal, t counted from the finite side of the chain
            h=Q(t+1,2*t) if t<=2 else 1/D(t)
            A2=D(t+1)/(4 if t<=2 else 1)
            f=A2/(A2+h)
            return both(J2(f.numerator,f.denominator),M-1-lower(1/D(t+1)))
        return [mean(a),both(common(i),common(r-i)),mix(i),mix(r-i)]
    H=[pair(i) for i in range(1,r)]
    # Omit the central pair if r is even. Use only ten pairs at each end for r>=21.
    m=min(10,(r-1)//2)
    L=range(1,m+1)
    B=[[sum(k(i+a,j+b)+1+k(i+a,n-j-b)+1 for a in (0,1)for b in (0,1))
        for j in L]for i in L]
    def dual(prices):
        w=[0]*m
        for _ in range(120):
            for i in range(m):
                u=sum(x*y for x,y in zip(w,B[i]))
                w[i]=max(0,w[i]+(4*M*prices[i]-u+B[i][i]//2)//B[i][i])
        T=sum(v*(8*M*t-sum(x*y for x,y in zip(w,row)))for v,t,row in zip(w,prices,B))
        assert all(v>=0 for v in w)
        return T//(2*M*M)
    def test(left=0,right=0):
        def val(i,off):
            return min(t for a,t in enumerate(H[i-1]) if not (i==off and a==2))
        return dual([(val(i,left)+val(i,right))//2 for i in L])
    if r==21:return [test(a,b)for a,b in ((1,1),(1,2),(2,2))]
    return [test()]
def main():
    for r in range(4,23):
        v=estimate(r)
        print('A',r if r<22 else '>=22','floor x 10^9',*v)
        assert 21*min(v)>=M*min(r,21)
    assert J2(1,5)**2*21>M*M
    assert J2(1,4)**2*21>M*M
    assert 21*4*J2(1,4)**2>6*M*M
    assert 21*J2(1,3)**2>2*M*M
    assert 21*3*J2(1,3)**2>6*M*M
    print('small ranks OK')
if __name__=='__main__':main()

