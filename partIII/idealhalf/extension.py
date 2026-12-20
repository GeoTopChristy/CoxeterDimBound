"""Refinements for simply-laced link ranks 21 and 22. See extension.md."""
from fractions import Fraction as Q
from itertools import combinations
from ideal import affirm
if not __debug__:raise RuntimeError('Enable assertions')
def verify():
    ar={}
    for n in (7,8): ar[n]=affirm(n,True)
    def f(t):return 4*t-t*t
    def F(a,z): # f(sqrt(a)) <= z
        assert 0<=a<=1 and z>=0 and (z+a)**2>=16*a
    def cap(a,c): # f(sqrt(a H))-c(H-1) <= c+4a/(a+c)
        return c+4*a/(a+c)
    # Lower envelope for residual factors without E7 or E8
    V=[Q(0)]
    for j in range(1,23):
        v=Q(j*(j+2),6*(j+1))
        if j>=4:v=min(v,Q(j+2,8))
        if j==6:v=min(v,Q(8,9))
        V.append(min([v]+[V[k]+V[j-k] for k in range(1,j)]))
    assert V[5:8]==[Q(7,8),Q(8,9),Q(9,8)] and V[13]==Q(15,8)
    assert min(V[14:])>=2 and min(V[5:])>=Q(7,8) and min(V[6:])>=Q(8,9)
    for j,z in [(13,2),(21,3),(22,3)]:
        assert Q(j*(j+2),6*(j+1))>=z and min(V[i]+V[j-i] for i in range(1,j))>=z
        assert (Q(j+2,8)<z)==(j in (13,21))
    # D21 tips
    a=Q(31,40);b=Q(22,25)
    assert f(a)<Q(5,2) and f(b)<Q(11,4)
    assert a*a>Q(1,2) and a*a+b*b+a*b>2
    assert Q(17,2)>8
    m,d,L=ar[8]
    assert L([3,2,0,4,5],5)==[2,Q(1,2),Q(3,8),Q(1,4),Q(1,6)]
    assert d(3,8)==2 and (Q(1,8)*4**2)==2
    assert max(d(i,j) for i,j in [(3,2),(2,0),(0,4),(4,5)])<=Q(1,4)
    F(Q(9,32),Q(15,8))
    assert Q(9,4)*max(Q(4,9)-Q(3,8),Q(1,9))<Q(9,32)
    assert L([2,0,4,5,6],3)==[Q(7,4),Q(2,3),Q(5,12)]
    assert d(2,7)==Q(3,4) and d(6,3)==Q(2,3)
    assert d(7,3)==1 and d(7,6)==Q(1,3) and d(6,8)==Q(4,3)
    assert max(d(i,j) for i,j in [(2,0),(0,4),(4,5),(5,6)])<=Q(1,6)
    F(Q(1,3),Q(1977,1000))
    top=(Q(1977,1000)+2)/2-Q(1,12)
    low=4*Q(15,8)-3*top
    assert top<Q(1906,1000) and low>Q(178,100)
    assert Q(1977,1000)-Q(15,8)<Q(32,100)**2
    assert Q(115,100)**2<Q(4,3) and low+Q(83,100)**2>f(Q(3,4))
    assert Q(3,4)**2+Q(3,4)>1
    def dist(i,j):
        def W(k):
            if k==1:return [2]+[0]*12
            if k==12:return [1]*12+[-1]
            return [int(z<k) for z in range(13)]
        return Q(sum((a-b)**2 for a,b in zip(W(i),W(j))),2)
    pts=[(i,j) for i in (6,7) for j in (0,1,12,13)]+[(8,2),(8,11)]
    variance=sum(d(i,k)+dist(j,l) for (i,j),(k,l) in combinations(pts,2))/100
    mean=(4*Q(1977,1000)+12)/10
    assert variance>mean
    print('D13/E8 ten points',variance,mean,'gap',variance-mean)
    # Grids
    for n in (7,8):
        marks,dis,lower=ar[n]
        path=[2,0,5] if n==7 else [0,4]
        assert min(marks[k] for k in path)==(3 if n==7 else 5)
        if n==8: assert lower(path,7)==[Q(5,3),Q(2,5),Q(8,45),Q(3,20),Q(1,15),Q(1,15),Q(1,18)]
        for k in range(1,n+2):
            for S in combinations(range(n+1),k):
                w=sum(marks[j] for j in S)
                if w>7:continue
                q=max(dis(i,S) for i in path)*max(Q(1),Q(w*w,4))
                if n==7:
                    if S!=(1,):assert q>=Q(2,3)
                else:
                    if S not in [(1,),(3,)]:assert q>=Q(2,5)
                    if w in (2,3) and S not in [(1,),(3,)]:assert q>=Q(3,5)
                    if w==4:assert q>=Q(3,5)
    _,e,_=ar[7]
    assert e(3,1)==Q(3,4) and e(0,1)==Q(1,4)
    assert e(3,4)+e(3,7)==3 and e(0,4)+e(0,7)==3
    assert e(2,1)==e(5,1)==Q(5,12)
    assert d(2,3)==Q(1,4) and d(2,1)==Q(7,36)
    assert d(6,3)+d(0,3)==1 and d(5,3)==Q(1,2)
    assert d(5,1)+d(0,1)==Q(7,18)
    assert d(4,1)==Q(8,45)
    assert d(0,8)==Q(5,3) and d(4,8)==Q(8,5)
    assert d(0,4)==Q(1,15) and d(6,8)==Q(4,3)
    assert d(2,8)==Q(7,4)
    # 77 witness
    assert cap(Q(1,12),Q(1,2))<Q(11,10)
    F(Q(1,12),Q(11,10))
    # 78 mixed witness
    c=Q(7,16);b=Q(2,5);K=Q(511,500)
    assert cap(Q(1,30),b)<K
    assert cap(Q(1,12),c+Q(1,32))-Q(1,32)-Q(1,80)-Q(1,120)==Q(649,636)<K
    assert cap(Q(1,48),b)<K # w8 >= 8, loss from 7 >= 2R^2/3
    F(1-Q(5,12)-Q(7,36)*Q(9,4),K+b*Q(5,4))
    # 88 reduced grid
    b=Q(8,25);K=Q(49,50)
    assert cap(Q(1,30),b)<K
    assert cap(Q(1,16),b)<K
    assert cap(Q(4,125),b)<K
    assert cap(Q(1,18),b*2-Q(1,50))+Q(1,50)<K
    F(Q(1,10),K+Q(5,4)*b-Q(1,50))
    assert Q(2,3)+Q(4,75)<K
    for pair,p,C,R,A,B in [
        ('77',Q(2,5),Q(11,10),V[7],Q(1,2),Q(1,2)),
        ('78',Q(1,4),Q(511,500),V[6],Q(7,16),Q(2,5)),
        ('88',Q(1,5),Q(49,50),V[5],Q(8,25),Q(8,25))]:
        v=[Q(3,4)*(2*p-p*p) if a=='7' else Q(8,5)*p*(1-p) for a in pair]
        assert v[0]>=(1-p)*A and v[1]>=(1-p)*B
        gap=R+sum(v)-3*p-C*(1-p)
        print('Pair',pair,'margin',gap)
        assert gap>0
    assert Q(5,4)>Q(11,10)
    assert Q(185,128)-Q(1,4)>Q(471,400)
    print('All extension arithmetic passed')
if __name__=='__main__':verify()
