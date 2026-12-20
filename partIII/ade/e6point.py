"""E6+D16. A single comparison point in an affine A5 times D16 section."""
from short import Q,d,rem,decode,graph
if not __debug__:raise RuntimeError('Enable assertions')
count=0
def end(F,A,K,Y,L,label):
    global count
    S=[A[k][1]for k in K if A[k][2]==1]
    assert ((0,4),())in S and ((),(3,))in S
    count+=1
    return True
def verify():
    E,D=decode('D16+E6')
    G,H=graph(E)[0],graph(D)[0]
    assert G[0][0]==G[4][4]==Q(8,3)and G[0][4]==Q(4,3)
    assert G[5][5]==4 and G[0][5]==G[4][5]==2
    assert G[2][2]==12 and G[2][5]==6 and H[14][14]==8
    assert [H[3][i]for i in [0,1,7]]==[2,4,8]
    s=2-2*d.up(Q(1,3))
    t=2-d.up(2)
    b=2362*s+858*t+404+1434*3+233*12
    def norm(g,I):return sum(g[i][j]*a*c for i,a in I for j,c in I)
    den=norm(G,[(0,1181),(4,1181),(2,466),(5,932)])+norm(H,[(0,858),(1,404),(7,1434),(14,466)])
    assert b>0 and b*b>den
    print('energy x 10^9 floor',b*b*10**9//den)
if __name__=='__main__':
    rem('D16+E6','ordinary',end)
    print('leaves',count)
    verify()

