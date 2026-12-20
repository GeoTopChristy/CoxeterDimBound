"""Affine connected cusps. Check actual coordinates, not path-distance tables."""
from fractions import Fraction as Q
from sphereaudit import sq,C
if not __debug__:raise RuntimeError('Assertions required.')
def sep(L,a,b):assert L-a-b>0 and (L-a-b)**2>=4*a*b
def verify(r):
    # Coordinates multiplied by sqrt(2).
    P=[[0]*r,[2]+[0]*(r-1)]+[[1]*i+[0]*(r-i)for i in range(2,r+1)]
    def norm(x):return Q(sum(v*v for v in x),2)
    def delta(i,j):return norm([x-y for x,y in zip(P[i],P[j])])
    def d(i,u,k):return ({i:Q(k)},Q(u)*k)
    def w(i,j,k):
        L=delta(i,j)
        return ({i:k*L/(1+L),j:k/(1+L)},k*(3+L)/(1+L))
    rows=[]
    def test(*conditions):
        v=[Q(0)]*r
        b=a=Q(0)
        for F,H in conditions:
            b-=H
            for i,u in F.items():
                assert u>0
                a+=u
                b+=u*norm(P[i])
                v=[y+u*x for x,y in zip(P[i],v)]
        m=(a*b-norm(v))/a**2
        assert m>0,(r,m,conditions)
        rows.append(m)
    def end(k,u,v,z):
        parts=[d(r-2*k,2,u),d(r-2*k+1,'2.329',v)]
        if k==2:parts.append(d(r,C,z))
        return parts
    if r<=22:
        for k in (1,2):
            test(d(2,'1.75',517),*end(k,310,150,57))
            test(d(3,'1.47',538),*end(k,291,114,57))
            test(d(0,3,70),d(1,'2.30',420),*end(k,338,114,57))
            test(d(0,'2.5',250),d(1,'2.5',250),*end(k,328,114,57))
            if r==22 or k==1:test(d(2,2,500),*end(k,328,150,57))
            if k==1:test(d(1,'2.829',293),d(4,2,207),*end(k,328,172,0))
    if r==21:
        test(d(17,2,257),d(18,'2.329',111),w(2,r,631))
        for i in (17,13):test(d(2,2,358),w(i,0,195),w(i,1,195),*end(2,80,114,57))
        assert (delta(4,11)-2)/2==Q(3,4)
    for i in (r-4,r-8):
        test(d(1,'2.829',264),d(4,2,63),w(i,0,432),*end(2,69,114,57))
    for i in ([4]if r==21 else [4,8]):
        test(d(1,'2.829',259),w(i,r,419),*end(2,206,114,1))
    assert (delta(r-10,6 if r==21 else 10)-2)/2=={21:Q(1,4),22:Q(-1,2),23:Q(-1,4)}[r]
    print('B',r,'rows',len(rows),'least excess',min(rows))
def check():
    H=Q('2.829')
    sep(10,Q('2.5'),Q('2.5'))
    sep(9,Q('2.5'),Q('1.75'))
    sep(Q('8.5'),Q('2.5'),Q('1.47'))
    sep(Q('9.5'),Q('2.743'),2)
    sep(Q('10.5'),H,Q('2.329'))
    sep(10,Q('2.5'),Q('2.329'))
    sep(11,Q('2.743'),Q('2.329'))
    sep(9,Q('2.5'),2)
    sep(Q('9.5'),2,2)
    sep(Q('12.5'),Q('2.5'),C)
    sep(13,H,C)
    for x,u in [(Q(19,81),'1.75'),(Q(1,6),'1.47'),(Q(10,17),'2.5'),
                (Q(1,2),'2.329'),(Q('.69')**2,'2.30'),(Q(1,3),'2')]:
        assert 4*sq(x)-x<Q(u)
    assert Q(1,2)<Q(3,4) and 2*Q(3,4)**2>1 and Q('2.236')**2<5
    for r in (21,22,23):verify(r)
if __name__=='__main__':check()
