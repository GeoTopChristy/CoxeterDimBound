"""Numerical side tests for deductions without a separate tree."""
from basis import *
def exceptional(t):
    # Scan every beta^T C beta in (1,3/2). Two positive contacts
    # are already too expensive by the diagonal sum alone.
    _,C,_,D=shape(t)
    assert min(D)==2 and all(d+f>=6 for d,f in combinations(D,2))
    labels=[Q(1,4),Q(1,2),(3+low(5))/8,Q(3,4)]
    found=[]
    for j,d in enumerate(D):
        assert d*Q('.81')>Q(3,2)
        for m,a in enumerate(labels,3):
            b=(3+high(5))/8 if m==5 else a
            if d*b<=1 or d*a>=Q(3,2):continue
            assert d*a>1 and d*b<Q(3,2)
            found.append((j,m))
            if m==5:
                assert j==0 and C[0][3]**2/C[3][3]==Q(1,2)
                assert Q(47,50)<4-2/a<4-2/b<1
                assert price(Q(47,50))**2>600000000*M
            else:
                h=d*a-1
                if t=='D9':assert h==Q(1,8)
                else:
                    i=0 if t=='B5' else 1
                    assert h==Q(1,4)==a*(2 if t=='B5'else 1)*C[j][i]**2/C[i][i]
    assert found==[(0,5)]+[(k,3)for k in range(rank(t)-(1 if t=='B5'else 2),rank(t))]
    return found
def ordinary():
    D=shape('A9')[3];C=shape('A9')[1]
    assert min(D)>1 and min(D)/2>Q(1,2) and min(D)*3>5
    assert min(D)*(3+high(5))/8<Q(5,4)<min(D)*Q(3,4)
    assert all(x==min(D) or x>Q(5,2) for x in D)
    assert [i for i,d in enumerate(D)if d==5]==[4]
    for i,j in combinations(range(9),2):
        h=(D[i]+D[j]+2*C[i][j])/4
        if h<=Q(5,4):
            assert (i,j)==(0,8) and h==1 and 2*D[0]+D[8]>5
    assert C[1][7]**2/(D[1]*D[7])==Q(1,16)
    assert all(D[j]/C[4][j]**2==Q(4,5)for j in (1,7))
def small():
    # Enclose tail boundaries at labels 7 and 9.
    p=lambda x:8*x**3-4*x*x-4*x+1
    assert p(Q('.9009'))<0<p(Q('.901'))
    c=Q('.9396')
    assert 8*c**3-6*c-1<0 and c*c>Q('.88')
    assert L<(3+low(5))/8<(3+high(5))/8<Q('.655')
    # A2 displacements at labels 3,4 and at one subparallel label >= 9.
    u,v=low(2),high(2)
    a,b=(price(4*u/y**2) for y in (2+v,1+2*v))
    assert (a+b)**2>3*176000000*M
    assert 4-3/Q('.88')>Q('.59') and price(Q('.59'))**2>176000000*M
    h=(1+low(Q(1,2)))**2/3
    assert h/(h+Q(1,4))>Q('.61') and Q(16,25)>Q('.61')
    # A3 costs with an extra retained half contact. The mixed label
    # (4,3) fails in its smaller direction. A single label >=7 below
    # parallel is excluded by the middle direction.
    r=low(Q(1,2));s=high(Q(1,2))
    assert Q(11,8)<Q(3,2) and Q(5,4)+r>Q(5,3)
    assert Q(9,8)+s/2<Q(3,2) and Q(3,2)*(3+low(5))/8+(1+low(5))/8+Q(3,8)>Q(5,3)
    l,u=Q(1,8)+r/2,Q(1,8)+s/2
    assert Q('.42')*(Q(3,4)+s/2)**2<Q(3,2)*l<Q(3,2)*u<(Q(3,4)+r/2)**2
    assert 3-2/Q('.81')>Q('.42')
    assert (1-high(Q(1,3)))**2>Q('0.171572874')
    assert price(Q(1,2))**2>=171572874*M and Q(1,9)>Q('.111111111')
def side():
    log=output('arithmetic')
    small();ordinary()
    for t in ['D9','D10','B5']:
        log('exceptional',t,exceptional(t))
    for s in ['X8','D4','D5','D8','D12']:
        _,C,_,D=shape(s)
        if s=='X8':assert D[6]==4
        else:assert [x/2 for x in C[1]]==[1]+[2]*(rank(s)-3)+[1,1]
    assert min(shape('I2')[3])==4
    # The omitted B6 scale cos(pi/5) would force contacts in (0,1/2).
    for x,y in [(1,1),(low(Q(1,2)),high(Q(1,2)))]:
        assert (1+low(5))/2/high(2)>y and (1+high(5))/2/low(2)-x<Q(1,2)
    # Both empty elm records retain H4 on the tangential branch.
    rows=[(z,k,F,P)for z,k,F,P in records('grove22')if 'd10'in F and 'H4'in F]
    assert {k for z,k,F,P in rows}=={'d10+H4+H4+H4','d10+X8+H4'}
    for z,k,F,P in rows:
        assert z=='all' and sum(P[1:])>=400000000
        log('ideal_retains_H4',k,sum(P[1:]))
    print('side inequalities checked')
if __name__=='__main__':side()
