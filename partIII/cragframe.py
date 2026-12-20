"""Check the rank-dependent diagrams used in crag.md, including left height 2."""
from fractions import Fraction as Q
from itertools import combinations
from frame24 import chain,dot,dist,dual,right
if not __debug__:raise RuntimeError('Keep assertions enabled.')
def factor(i,H,B):
    # Arrays are divided by sqrt(2), with the sign chosen so that the
    # displacement from position i to the earlier positions is positive.
    roots=[[-1,-1]+[0]*(i-2)]+chain(i)
    b=[0]*(i-1)+[2] if B else [0]*(i-2)+[1,1]
    r=[Q(v,H) for v in b]  # old center less the point of inversion
    r2=dot(r,r)
    assert r2==(Q(1,2)if B else Q(1,H*H))
    # positive root coefficients on retained unit normals, with coefficient
    # sqrt(r2) on the new wall for a unit right hand side
    a=dual(roots)
    delta=[-H*dot(r,w)for w in a]
    assert delta==[1,1]+[2]*(i-3)+[2 if B else 1]
    assert H*H*r2==(2 if B else 1)
    assert all(sum(c*x[j]for c,x in zip(delta,roots))+H*r[j]==0 for j in range(i))
    vertices=[[-t/m for t in v]for v,m in zip(a,delta)]+[[0]*i]
    assert all(H*dot(r,v)==1 for v in vertices[:-1])
    leaves=[0,1,i] if B else [0,1,i-1,i]
    for j in range(4,9):
        assert delta[j]==2
        assert vertices[j]==[0]*j+[1]*(i-j)
        if j>4:assert dist(vertices[j],vertices[j-1])==Q(1,2)
    assert dist(vertices[4],vertices[8])==2
    for v in leaves:
        assert max(dist(vertices[v],vertices[j])for j in (4,8))>=4
    for v in vertices:
        assert max(dist(v,vertices[j])for j in (4,8))>=1
    for p,q in combinations([j for j in leaves if not B or j!=i],2):
        z=[Q(x+y,2) for x,y in zip(vertices[p],vertices[q])]
        assert max(dist(z,vertices[j])for j in (4,8))>=1
    # 1/2 + 1/sqrt(2) > 2/sqrt(3)
    assert (Q(1,2)+Q(7,10))**2>Q(4,3)
    print('left',('B'if B else 'D')+str(i),'height',H,'new radius squared',r2)
def next_point(i):
    # Both h=2 options are tangent at the next inversion position.
    for center,R2 in [([Q(1,2)]*2,Q(1,4)),([1,0],Q(1,2))]:
        assert dot(center,center)==dist(center,[1,1])==R2
        if R2==Q(1,4):
            assert center==[Q(1,2)]*2
        else:assert [1-x for x in center]==[0,1]
    assert Q(1207,500)>2 and (Q(1207,500)-1)**2<2
    d=Q(i+2,2)
    contact=(d-5)/4
    if i==12:assert contact==Q(1,2)
    if i==14:assert Q(1,2)<contact**2 and 4*contact**2<2*contact+1
    if i==16:assert contact==1
def main():
    for i in [12,14,16]:
        for kind in ('BD' if i in (12,16) else 'B'):
            assert right(kind,21-i)==2
            print('right',kind+str(21-i),'two completions')
        next_point(i)
    for k in 'BD':
        assert right(k,5)==2
        print('second cusp',k+'5','two completions')
    factor(16,1,False)
    for i in [12,20]:factor(i,1,False)
    for i in [14,16]:
        for B in [False,True]:factor(i,2,B)
    # At i=20 the half length to Y squared is 1/2 and R^2<=1/2.
    end=[1]*20+[0]
    assert dist(end,[1]*21)==Q(1,2) and dist(end,[1]*18+[0]*3)==1
    assert dot([0]*20+[1],[1]*21)==Q(1,2)
    print('step at 20 and two unit-sphere transitions checked')
if __name__=='__main__':main()
