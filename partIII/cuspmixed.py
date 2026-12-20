"""Second check of all residual diagrams containing an affine E7."""
from cuspmetric import *
from sphereaudit import bound
def check():
    m,D,P,_=metric('E7')
    e,E,Y,_=metric('E8')
    I=[0,4];J=[2,0,5]
    assert [m[i]for i in J]==[9,16,9]
    assert D[4][7]==3 and all(D[j][4]+D[j][7]==3 for j in J+[3])
    assert D[2][0]==D[5][0]==Q(1,6)
    assert E[0][4]==Q(1,15) and min(E[i][8]for i in I)==Q(8,5)
    assert (E[0][8]+E[4][8])/2-E[0][4]/4==Q(97,60)
    assert Q(3,4)-D[2][0]/4==Q(17,24)
    assert D[3][1]+E[2][3]==D[3][1]+D[0][1]==1
    assert E[2][8]==Q(7,4) and e[2]==m[0]==16
    # No size bound on multi-support: two diagonal terms suffice.
    for j in range(8):
        loss=max(Q(m[j],4),Q(1,2))*max(D[i][j]for i in J)
        if j==1:assert loss==Q(5,12) and m[1]==4
        else:assert loss>=Q(2,3)
    for j,k in combinations(range(8),2):
        assert max(m[j]*D[i][j]+m[k]*D[i][k]for i in J)>=3
    assert bound(7,1,Q(1,4),{2:14,5:14,3:13,6:13,4:23,7:23},[3,6])<Q('1.975')
    assert Q(5,12)+Q(2,5)+Q(1,4)>1
    assert Q(5,12)+Q(3,5)>1
    assert Q(4,25)*(1-Q(5,12)-Q(2,5))<Q(1,30)
    # M from pairaudit. K=1.71 uses cuspcentre only if H7<2.
    M0=Q('1.905');d=Q('.822')
    assert Q('2.315')-Q(5,6)<Q(3,2)
    for w,K in [(Q(5,6),Q('1.71')),(Q(8,9),Q('1.75')),(Q(1),Q('1.975'))]:
        assert 2*(K-w)<Q(9,4)
        # In order: vertical edge, possible change of sphere,
        # and the extra position (3,2).
        g=w+Q(2,5)-(K-w)/3
        h=w+Q(5,18)+Q(101,240)-(M0-w-Q(3,4))/2-(K-w)/3
        j=w+Q(5,8)+Q(7,16)-(M0-w)/2-(K-w)/3
        assert g>Q(4,5)>4*hi(Q(1,30))-Q(1,30)
        assert Q(2,5)>2*hi(Q(1,30))-Q(1,30)
        assert Q(5,18)+Q(3,8)>2*hi(Q(1,12))-Q(1,12)
        assert Q(101,240)>d/2 and Q(5,8)+Q(7,16)-d/2>Q(1,2)
        assert h>4*hi(Q(1,12))-Q(1,12) and j>1
        print('7,8 bounds',w,K,'minimum excess millionths',int(10**6*min(g-Q(4,5),h-4*hi(Q(1,12))+Q(1,12),j-1)))
    # Two E7 plus one E8 or three E7.
    assert Q(3,4)+Q(3,8)+Q(2,5)-Q(1,3)>Q(4,5)
    # 3/4+19*A/48 > 4*sqrt(A/12)-A/12 for every A
    assert 4*Q(3,4)*(Q(19,48)+Q(1,12))>Q(16,12)
    assert 4*Q(3,4)*Q(3,8)>1
    assert Q(5,4)**2>Q(4,3) and Q(4,3)-Q(1,9)<Q(5,4)
    assert D[0][1]==Q(1,4) and D[3][1]==Q(3,4)
    assert min(m[i]*D[0][i]for i in range(1,8))>=1
    assert min(D[0][4],D[0][7])==Q(3,2)
    assert Q(4,3)*(1-Q(2,3)-Q(1,4))==Q(1,9)
    assert Q(4,3)*(1-Q(5,12)-Q(1,4)-Q(1,4))==Q(1,9)
    assert 2*Q(5,12)+Q(1,4)>1
    for n in range(22,27):
        count=Counter()
        for F in rows(('product' if n<24 else 'open')+str(n)):
            if 'E7'not in F or F.count('E8')>=2:continue
            if F.count('E7')==3 and len(F)==3:count['777']+=1
            elif 'E8'in F:
                w=variance(F)-Q(5,4)
                if 'A1'in F:assert w>=1
                elif w<Q(5,6):
                    assert F==('E8','E7','E7')
                    count['778']+=1
                    continue
                count['78']+=1
            else:
                assert variance(F)>=Q(5,2)
                if 'A1'in F and F.count('E7')==1:assert variance(F)>=Q('2.621')
                count['only 7']+=1
        print(n,sorted(count.items()))
if __name__=='__main__':check()
