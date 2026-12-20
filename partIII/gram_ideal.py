"""Direct Gram identities for each affine factor and all deletions.
Only rational arithmetic. Check the local data independently of the path sums.
"""
from mix import Q,data,diagram
from product import designs
if not __debug__:raise RuntimeError("Enable assertions.")

def examine(t,n):
    g,m,c=diagram(t[0],n)
    a,D,Z,_=data(t)
    assert a==m and len(m)==n+1
    assert all(e in (1,2,3,4) or e>=4 for e in m)
    for i,x in enumerate(g):
        assert D[i][i]==0 and sum(c[i].values())==m[i]
        for j,label in x.items():
            assert g[j][i]==label and c[i][j]==c[j][i]>0
            assert 4*c[i][j]**2==m[i]*m[j]*{0:4,3:1,4:2,6:3}[label]
    # K is the Gram matrix of the displacement vectors based at k.
    for k in range(n+1):
        K=[[(D[i][k]+D[j][k]-D[i][j])/2 for j in range(n+1)] for i in range(n+1)]
        for i in range(n+1):
            assert K[i][i]==D[k][i] and D[k][i]==D[i][k]
            if i==k:continue
            assert all(z>=0 for z in K[i]) and m[i]*K[i][i]>=1
            if k in Z and t!='A1':
                assert any(j!=k for j in g[i])
                assert m[i]*K[i][i]>=Q(4,3)
            for j in range(n+1):
                # Matrix product with grounded Gram, by sparse rows.
                assert m[i]*K[i][j]-sum(w*K[l][j] for l,w in c[i].items())==(i==j)
        if k in Z:
            assert all(1<=D[k][j] for j in Z if j!=k)
    return (n+1),n*(n+1)**2
def min_diag(t,k):
    m,D,Z,_=data(t)
    return sorted(m[i]*D[k][i]for i in range(len(m)) if i!=k)
def check_local():
    assert min_diag('E8',8)[0]==4
    assert min_diag('B13',13)[:2]==[2,4]
    assert all(min_diag('D13',k)[0]==2 for k in data('D13')[2])
    assert min_diag('G2',2)==[Q(4,3)]*2 and min_diag('G2',0)==[4,4]
    m,D,_,_=data('E7')
    def mid(i):return (D[4][i]+D[7][i])/2-D[4][7]/4
    for j in [2,5]:
        assert mid(j)==mid(0)==mid(3)==Q(3,4)
        assert (mid(j)+mid(0))/2-D[j][0]/4==Q(17,24)
    m,D,_,_=data('E8')
    assert (D[0][8]+D[4][8])/2-D[0][4]/4==Q(97,60)
    print('Local diagonal and midpoint identities verified')
if __name__=='__main__':
    A=[examine(t,n) for t,n,_ in designs()]
    print('Affine factors',len(A),'deletions',sum(x for x,y in A),'matrix entries',sum(y for x,y in A))
    check_local()
