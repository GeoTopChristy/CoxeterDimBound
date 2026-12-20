"""Rational supporting-line proof for two affine E8 factors (no grid)."""
from fractions import Fraction as Q
from itertools import combinations
from sphereaudit import model,C,sq,R,floorroot
if not __debug__:raise RuntimeError('Keep assertions enabled.')
def down(x):return Q(floorroot(x),R)

def tangent(w,r,aux=False):
    # First two inequalities refer to the 2x2 grid, last three to
    # the additional positions. x is a, b, c, c, c, respectively.
    forms=[(0,Q(16,5),Q(4,5),0),(Q(8,5),Q(8,5),4*sq(Q(1,30)),Q(1,30)),
           (0,Q(3),Q(2,3),0),(0,Q(5),4*sq(Q(1,24)),Q(1,24)),
           (0,Q(13,4),Q(2,3),Q(1,36))]
    margin=[]
    for A,B,p,q in forms[2 if aux else 0:]:
        c=down(A+B)-sq(r)
        u=B/sq(A+B)
        assert c>0
        g=w+c*c-p+q-min(0,2*c*u-p+2*q)**2/(4*(u*u+q))
        assert g>Q(18,1000)
        margin.append(g*10**9//1)
    print('fixed',w,'reference',r,'margins x1e9 floor',margin)
def small(D):
    # Single support 3 gives gap -h^2/3 at 6 and tangency at 7.
    assert D[6][3]==Q(2,3) and D[7][3]==1 and D[6][7]==Q(1,3)
    assert D[8][3]==2
    p=Q(536,1000)
    s=4*p*sq(Q(1,3))+2*(1-p)
    t=p*(2-p)/3
    assert s-t<Q('1.905') and s/2-t<Q('.822')
    assert 2*(Q('2.315')-Q('.75'))<Q('1.77')**2
    # y=a^2-1, z=b^2-1, 0<=y<=z.  r is the squared
    # distance from the projected point to (8,8) in the moving factors.
    u=Q(79,100)
    d=Q(8,5)*(1-u)
    e=1-1/u
    f=Q('.75')+2*d
    assert f+e*Q('2.25')>Q('.82') and 2*d+e>Q('.4') and d>Q('.332')
    # 4/sqrt(30)*sqrt(1+z) - (1+z)/30 < .697+.332*z
    assert 4*sq(Q(1,30))-Q(1,30)<Q('.697')
    assert 2*sq(Q(1,30))-Q(1,30)<Q('.332')
    assert d+e>0
    r0=Q('1.764')+Q('1.905')-Q('1.5')
    rmax=Q('1.764')+Q('2.315')-Q('1.5')
    g=f+e*r0
    s=d+e*Q('.822')
    assert g>Q('.84') and s>0 and d+s>Q('.4')
    assert g+s/2>Q('.697')+Q('.332')/2
    assert f+d/2+e*rmax>Q('.697')+Q('.332')/2
    print('fixed >=3/4, tangents for both reference bounds OK')
def check():
    m,D,_=model(8)
    I=(0,4)
    assert m==[6,3,4,2,5,4,3,2,1]
    assert D[0][4]==Q(1,15) and min(D[i][8]for i in I)==Q(8,5)
    for j in range(9):
        d=max(D[i][j]for i in I)
        assert d*m[j]**2>=Q(8,5)
        if m[j]<=4 and j not in (1,3):assert max(Q(1,2),Q(m[j]**2,4))*d>=Q(3,5)
    for j,k in combinations(range(9),2):
        if m[j]+m[k]<=4:
            assert max(m[j]**2*D[i][j]+m[k]**2*D[i][k]for i in I)>=Q(12,5)
    assert Q(4,125)<Q(1,30)
    # (projection pair, extra test point, gap/c^2, reference distance/c^2)
    for j,k,i,l,g,L in [(3,3,0,6,0,3),(3,1,0,5,-Q(1,24),5),(1,1,5,2,Q(1,36),Q(13,4))]:
        ratio=Q(m[k],m[j])**2
        assert D[i][j]+ratio*D[l][k]-Q(4,m[j]**2)==g
        assert D[i][8]+ratio*D[l][8]>=L
        if g==0:assert m[i]==6
    assert 2*(C-Q(3,4))-1<Q('2.20')**2 and Q(1,12)<Q(2,3)-Q('2.20')/36
    for w in (Q(1),Q(5,6)):tangent(w,C-w)
    tangent(Q(1,2),Q(3,2))
    tangent(Q(3,4),C-Q(3,4),True)
    small(D)
    from idealseed import tab
    for n in range(22,28):
        src=tab(('product'if n<24 else 'open')+str(n))
        rows=[(F,V-1)for F,(V,*_)in src.items()if F.count('E8')>=2]
        if n==25:assert rows==[(('E8',)*3,Q(1,2))]
        else:assert min(w for F,w in rows)>=Q(3,4)
        print(n,'two or more E8, input rows',len(rows),'minimum other variance',min(w for F,w in rows))
if __name__=='__main__':check()
