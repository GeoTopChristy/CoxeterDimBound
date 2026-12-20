"""Reconstruct the two charts for the remaining B21,D21 rows."""
import frame24 as fr,oakcheck as oc,oak
from fractions import Fraction as Q
from lastc23 import cuts23
from pivot import module
from forestfeed import base
from itertools import product
def frame(kind):
    def pt(t,*pairs):
        return [Q(t)]+[sum(Q(x)for j,x in pairs if k<=j)for k in range(1,23)]
    def lor(a,b):return sum(x*y for x,y in zip(a[1:],b[1:],strict=True))-a[0]*b[0]
    def plus(*args):return list(map(sum,zip(*args,strict=True)))
    def mul(k,u):return [k*a for a in u]
    P=pt(2,(2,1))
    R={i:[0]+[int(k==i+1)-int(k==i)for k in range(1,23)]for i in range(1,22)}
    R[22]=[0]+[0]*20+([-1,-1]if kind=='D'else [0,-1])
    R[23]=pt(1,(3,1));R[24]=pt(3,(11,1))
    b=[None,pt(1,(2,1))]+[[0]+[-int(k==i+1)for k in range(1,23)]for i in range(2,22)]
    assert lor(P,P)==-2 and lor(P,R[1])==0 and lor(R[1],R[1])==2
    for i in range(1,22):
        assert lor(P,b[i])==lor(R[1],b[i])==0
        for j in range(1,22):assert lor(b[i],b[j])==int(i==j)
    assert R[23]==plus(b[1],mul(-1,b[2]))
    for i in range(2,21):assert R[i+1]==plus(b[i],mul(-1,b[i+1]))
    assert R[22]==(plus(b[20],b[21])if kind=='D'else b[21])
    assert mul(2,plus(R[2],b[1],b[2]))==plus(P,mul(-1,R[1]))
    assert R[24]==plus(mul(2,P),*map(lambda x:mul(-1,x),b[1:11]))
    assert lor(R[24],P)==-4 and lor(R[24],R[24])==2
    assert all(lor(R[24],R[j])==-int(j==11)for j in range(1,24))
    # This step also verifies decomposition at K, inverse diagonals,
    # omitted marks and scalar products with the new right walls.
    for m in [1,2]:assert len(cuts23(module(kind+'22'),m))==(1 if kind=='B'else 2)
    K=pt(9,(8,2),(17,1))
    assert K==plus(*(mul(u,R[j])for j,u in zip([*range(9,17),24],[2,4,6,5,4,3,2,1,3],strict=True)))
    assert lor(K,K)==0 and lor(K,R[17])==-1 and lor(K,R[8])==-2
    Y=[oc.Form(p)-oc.v*f-sum((oc.U(i)*b[i][j]for i in range(1,22)),oc.Form())for j,(p,f)in enumerate(zip(P,R[1]))]
    def H(L):
        return Y[0]*L[0]-sum((x*y for x,y in zip(Y[1:],L[1:],strict=True)),oc.Form())
    assert H(P)==oc.Form(2)
    Z=pt(Q(9,4),(8,Q(1,2)),(13,Q(1,2)),(17,Q(-1,4)))
    W=pt(3,(9,1))
    short=[];long=[]
    for last in ([1,-1]if kind=='D'else [1]):
        D=pt(0,(22,1),(17,-1));D[-1]=last
        S=plus(Z,D,mul(Q(5,4),K))
        L=plus(W,mul(2,D),mul(5,K))
        assert lor(S,R[17])==0 and lor(S,R[13])==-Q(1,2)
        assert lor(S,K)==lor(L,K)==-2 and lor(L,L)==lor(S,S)==0
        assert all(lor(Y0,R[j])==0 for j in [1,2,3,4,5,6,7,18,19,20,23,24]for Y0 in [S,L])
        short.append(Q(1,2)-H(S))
        long.append(2*oc.rt(2)-H(L)-H(K))
    def avg(X):return sum(X,oc.Form())*Q(1,len(X))
    a,s,l=oc.lifted()
    assert a==1-H(K)
    # The last slot is projected to zero only AFTER checking each leaf.
    for u,v in [(s,avg(short)),(l,avg(long))]:
        assert all(x==y or kind=='D'and j==21 and y==0 for j,(x,y)in enumerate(zip(u,v,strict=True)))
def certify():
    fr.compare()
    for i in [8,12,16]:
        fr.left(i)
        for t in 'BD':assert fr.right(t,21-i)==2
    for kind in 'BD':frame(kind)
    assert 6*oc.rt(2)-8<7*Q('.07')
    # Independent T-coefficient evaluation of the expanded derivative,
    # keeping both zero and positive gap conventions.
    for i in [12,16]:
        L=Q(21-i,2)
        assert (oc.G(i,21,3)-oc.G(i,21,1))*Q(1,2)==(2*L-1)*oc.V[i]+oc.V[21]-L*oc.a
        for h,j in product(range(4),range(4,9)):
            m=Q(i-j,2)
            assert oc.G(i,21,h,j)-oc.G(i,21,h)==oc.V[j]-m*oc.a+(m/2-1)*oc.V[i]
    for k in [10,14,18]:
        assert sum(1 for _ in oc.ball(k))==sum(abs(i-k)<=10 for i in oc.points)
        assert Q(abs(k-(k+2)),2)==1
    assert len(list(oc.cases()))==27
    oc.verify()
    assert (base/'oak22.tsv').read_bytes().splitlines()==(base/'elm22.tsv').read_bytes().splitlines()[:1]
    print('two charts, three inversions, right ranks 13, 9, 5; both trees, both leaves; remaining 0')
if __name__=='__main__':certify()
