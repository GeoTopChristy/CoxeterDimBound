"""Bridge the first-root trees and the second affine E8 frame in rank 23."""
from pivotreview import *
import anchor as ar, anchorcheck as ac
from lastc23 import cuts23
def frame(kind):
    # Coordinates of numerator vectors. In B the last is divided by sqrt(2).
    def pt(t,*pairs):
        return [t]+[sum(x for j,x in pairs if k<=j)for k in range(1,24)]
    def lor(a,b):return av.scalar(a[1:],b[1:])-a[0]*b[0]
    def minus(a,b):return [x-y for x,y in zip(a,b,strict=True)]
    P=pt(2,(2,1))
    R={i:[0]+[int(k==i+1)-int(k==i)for k in range(1,24)]for i in range(1,23)}
    R[23]=[0]+[0]*21+([-1,-1]if kind=='D'else [0,-1])
    R[24]=pt(1,(3,1));R[25]=pt(3,(11,1))
    b=[None,pt(1,(2,1))]+[[0]+[int(k==i+1)for k in range(1,24)]for i in range(2,23)]
    for i in range(2,23):b[i]=[-v for v in b[i]]
    assert lor(P,P)==-2 and lor(P,R[1])==0 and lor(R[1],R[1])==2
    for i in range(1,23):
        assert lor(P,b[i])==lor(R[1],b[i])==0
        for j in range(1,23):assert lor(b[i],b[j])==int(i==j)
    assert R[24]==minus(b[1],b[2])
    for i in range(2,22):assert R[i+1]==minus(b[i],b[i+1])
    assert R[23]==(av.plus(b[21],b[22]) if kind=='D' else b[22])
    # R2/sqrt(2)=(p-f)/2-T2/sqrt(2).
    assert [2*v for v in av.plus(R[2],av.plus(b[1],b[2]))]==minus(P,R[1])
    assert lor(R[25],P)==-4 and lor(R[25],R[25])==2
    assert all(lor(R[25],R[j])==-int(j==11)for j in range(1,25))
    assert all(lor(R[25],b[i])==-int(i<=10)for i in range(1,23))
    for m in [1,2]:assert len(cuts23(t.module(kind+'23'),m))==(1 if kind=='B'else 2)
    # The two singleton choices at right rank >=6; exclude multiple contacts.
    for j in [6,10,14]:
        d=fj.D(kind+str(j))
        assert min(d)>=2 and d[:2]==[2,4]
        assert all(x>4 or 2<x<4 for x in d[2:])
    assert Q(1,4)<Q(2,6)<Q(1,2)
def anchor():
    C=Counter();left=[];seen=[]
    for z,F,P,line in lines('pivot23'):
        if F[0] not in ('B22','D22'):left.append(line);continue
        seen.append(F[0])
        assert F[1:]==['a1']and z=='all' and P[0]+374**2*1000>=M
        frame(F[0][0])
        if F[0]=='D22':continue
        G=fastgeom('B22')
        b,flag,cap=r.select(F,P,z,0,0)
        assert flag
        for l,h in zip(range(0,374,20),data('anchor')['initial'],strict=True):
            v=min(374,l+20)
            obj,c=ar.first(F,P,b,t.module('B22'),l,v)
            assert c==M-l*l*1000
            extra(obj,[({1:-sqrt(Q(1,2))},-Q(1000-l,2000))])
            # A forced wall on the first root, with q=1/4 at the exceptional root.
            key=((0,4),)
            Y=fix(G,key,6,6,2)
            a=1-Q(v,1000)
            for i in range(22):
                d=Q(i+1,4)
                strengthen(Y,i,lower(a*sqrt(d)/2))
                if a*a*d>(1-a)**2:strengthen(Y,i,lower((a*a*d-(1-a)**2)/(2*a*sqrt(d,1))))
            strengthen(Y,3,lower(1-sqrt(Q(1,8),1)))
            view,S,start=setupview(C,F,P,0,obj,True,Single,dirs=Y,fixed=[(key,6,6)])
            used=improve(obj,S,C)
            analyze(view,ra.CheckPairs(obj,view,used,C),True,c,h,start,C)
    assert seen==['B22','D22']and len(left)==35 and left==tab('anchor23')
    stats(C,23,'first root',len(left),19,193,87,19,0)
    ac.verify()
if __name__=='__main__':
    r.configure()
    orig=pv.improve
    try:
        pv.improve=lambda b:b
        with pv.extra_rows():anchor()
    finally:pv.improve=orig
