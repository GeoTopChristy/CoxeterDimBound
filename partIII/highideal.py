"""No enumeration of products. Verify the universal n>=36 ideal argument."""
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
if not __debug__:raise RuntimeError('Keep assertions enabled.')
def exceptional(t):
    # (squared marks, path edges, probability measure).
    if t=='F4':
        d=[1,4,9,8,2]
        E=[(0,1,1),(1,2,1),(2,3,2),(3,4,1)]
        support=[0,4]
    elif t=='G2':
        d=[1,4,3]
        E=[(0,1,1),(1,2,3)]
        support=[0,2]
    else:
        m,arms,support={'E6':(3,[2,2,2],[2,4,6]),'E7':(4,[1,3,3],[4,7]),'E8':(6,[1,2,5],[3,8])}[t]
        d=[m*m]
        E=[]
        for a in arms:
            j=0
            for h in range(a,0,-1):
                k=len(d)
                assert m*h%(a+1)==0
                d.append((m*h//(a+1))**2)
                E.append((j,k,1))
                j=k
    # Build the weighted Gram, delete the central coordinate,
    # invert by Gauss-Jordan, and use a grounded inverse.
    I=range(len(d));n=len(d)-1
    G=[[Q(x if i==j else 0)for j in I]for i,x in enumerate(d)]
    for i,j,m in E:
        x=d[i]*d[j]*m
        assert isqrt(x)**2==x
        G[i][j]=G[j][i]=-Q(isqrt(x),2)
    assert min(d)==1 and all(sum(g)==0 for g in G)
    A=[g[1:]+[Q(i==j)for j in range(n)]for i,g in enumerate(G[1:])]
    for i in range(n):
        a=A[i][i];assert a>0
        A[i]=[z/a for z in A[i]]
        for j in range(n):
            if i==j:continue
            b=A[j][i]
            A[j]=[x-b*y for x,y in zip(A[j],A[i])]
    B=[[Q(0)]*(n+1)]+[[Q(0)]+g[n:]for g in A]
    D=[[B[i][i]+B[j][j]-2*B[i][j]for j in I]for i in I]
    V=sum(D[i][j]for i,j in combinations(support,2))/len(support)**2
    assert V=={'F4':Q(1,2),'G2':Q(1,3),'E6':Q(8,9),'E7':Q(3,4),'E8':Q(1,2)}[t]
    if t!='E8':assert V>=3*Q(n,28)
    print(t,'rank',n,'variance',V)
    return d,D

def check():
    for t in ('G2','F4','E6','E7'):exceptional(t)
    d,D=exceptional('E8')
    assert [i for i,v in enumerate(d)if v<4]==[8] and D[3][8]==2
    assert d[0]==36 and d[4]==25 and D[0][4]==Q(1,15)
    assert min(D[8][0],D[8][4])==Q(8,5)
    losses=[d[j]*max(D[j][0],D[j][4])/4 for j in range(9)]
    assert min(losses)==Q(2,5)
    print('E8 worst of two positions, each support',list(map(str,losses)))
    C=Q(3657,1000)
    assert 32<(C+2)**2
    for j in (0,1,2):
        V=Q(3*(35-8*j),28)+Q(j,2)
        cap=3+(C-3)*(1-Q(j,2))
        print(j,'affine E8 factors, variance >=',V,'required <',cap)
        assert V>cap
    assert Q(33,28)>1
    assert 3*Q(5,28)>Q(1,2)
    assert Q(1,3)+Q(1,4)>=Q(1,2) and 3*Q(1,4)>=Q(1,2)
    # Triangle inequality and radius bounds for any three E8 factors.
    H=2*(C-1)-2
    a=Q(13,10)
    assert (Q(24,5)-(C-1)-(a-1))>0
    assert (Q(24,5)-(C-1)-(a-1))**2>4*(C-1)*(a-1)
    assert 16*Q(2,3)*(C-1)<25*a*a
    assert 16*H/30<(a+H/30)**2
    print('three E8 factors, max H <',H,'threshold',a,'minimum loss',3*min(losses))
if __name__=='__main__':check()

