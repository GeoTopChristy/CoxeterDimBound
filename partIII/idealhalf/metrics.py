"""Additional combinatorial and metric checks for fork.md."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from ideal import affirm
from projection import solve
if not __debug__:raise RuntimeError('Enable assertions')
def tip():
    def A(i,j):
        u=abs(i-j)
        return Q(2*u*(16-u),16)
    # R=2 both in A15 x E8. E8 coordinate is fixed at vertex 8.
    def ok(v):return v in (0,Q(1,2)) or v>=1
    assert [i for i in range(16)if ok((A(i,15)-8)/8)]==[7]
    assert A(11,7)==6
    # E8 singleton and mixed support costs at x3.
    marks,d,_=affirm(8,True)
    assert [i for i,m in enumerate(marks) if m<4]==[1,3,6,7,8]
    assert d(3,8)==2 and d(3,7)==d(7,8)==1
    for j in (1,6):assert d(3,j)>=Q(4,9)
    for j in (3,7):
        e=(2*d(3,j)+d(3,8))/3-Q(2,9)*d(j,8)
        assert Q(4,9)-e<=Q(1,4)
    def mid(i,j,k):return (A(i,k)+A(j,k))/2-A(i,j)/4
    near=[(i,j,mid(i,j,15)+2) for i,j in combinations_with_replacement(range(16),2)
          if mid(i,j,11)<Q(3,4)]
    assert [(i,j) for i,j,_ in near]==[(10,11),(11,11),(11,12)]
    assert not any(ok((s-5)/4)for i,j,s in near)
    print('D24 unit sphere exclusions',[(i,j,str(s))for i,j,s in near])
def gram(r):
    g=[[Q(i==j)for j in range(r)]for i in range(r)]
    for j in range(1,r):
        k=j-1 if j<r-1 else j-2
        g[j][k]=g[k][j]=-Q(1,2)
    C=[solve(g,[Q(i==j)for j in range(r)])for i in range(r)]
    for i in range(r):
        for j in range(i,r):
            a=(4 if j<r-2 else 2)*(i+1) if i<r-2 else (r if i==j else r-2)
            assert 2*C[i][j]==a
    for i in (r-8,r-5,r-3):
        for k in range(1,i):
            # w_k = omega_k - k/i omega_i
            assert C[k-1][k-1]-Q(k*k,i*i)*C[i-1][i-1]==Q(2*k*(i-k),i)
        assert [k for k in range(1,i)if Q(2*k*(i-k),i)==2]==[]
    print('D',r,'inverse Gram, shifts passed')
if __name__=='__main__':
    tip()
    for r in (24,25):gram(r)

