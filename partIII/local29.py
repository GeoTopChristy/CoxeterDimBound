"""Additional rational and small Gram checks for dimensions 29 and 30."""
from near29 import *
def local():
    assert J2(3,8)**2>111000000*M
    assert J2(1,5)**2>55700000*M
    assert J2(3,5)**2>225000000*M
    assert Q(6)*high(2)-8<Q(49,100)
    assert Q('.8')**2*27>16 and Q('.75')**2*29>16
    assert Q('.111')-Q('.071796')<Q('.2')**2
    assert Q('.111')-Q('.101')==Q('.1')**2 and J2(1,3)**2>101000000*M
    assert Q('.11')<Q('.332')**2
    assert (1-Q('.38'))*Q(36,10)>1+high(1+Q('.38')**2)
    assert Q(36,10)**2<13
    assert Q('.38')**2>Q('.14')
    assert Q('.095')+Q('.0557')>Q('.15')
    assert 1-Q('0.9')**2<Q(1,5)
    assert 4-3/Q('.9009')**2>Q('.30')
    assert 4*Q('.9009')**2-3>Q('.245')
    assert 8*Q('.902')**3-4*Q('.902')**2-4*Q('.902')+1>0
    assert Q('.902')**2<Q(5,6)<(2+down(2)/Q(M))/4
    assert (2+high(3))/4<Q(15,16)<(1-Q(22,7)**2/338)**2
    assert 1-1/(1+(3+down(5)/Q(M))/8)>Q('.39')
    assert J2(39,100)**2>115000000*M
    # light or pure-wall contact gaps, checked outward
    for q in [Q(27,16)-1,Q(28,16)-1,Q(29,16)-1]:
        assert Q(1,2)<q<down(1,2)/Q(M) or high(Q(1,2))<q<Q(4,5) or (1+high(5))/4<q<down(3,4)/Q(M)
    for t in 'BD':
        for r in (26,27,28,29):
            a,C,k,_=build(t,r)
            for j in range(r):
                if C[j][j]*a[j]>4*k:continue
                assert j in [0,1]
                for i in (2,3):
                    for v in ([r-1,r-2] if t=='D' else [r-1]):
                        # (C_ij d_v / (2 A_i C_jv))^2 >= r/2
                        assert C[i][j]**2*C[v][v]>=r*(i-1)*C[j][v]**2*k
    # Two-block half-contact cases. k,l are 0-based.
    for kind,k,l in [('A',2,1),('A',5,6),('D',7,6),('D',6,7)]:
        a,C,z,_=build(kind,8)
        assert C[k][k]==4*z
        t=Q(z*C[l][l],C[l][k]**2)
        assert Q(7,16)<=t<Q(1,2)
    assert Q(7,16)<Q(4,9)<Q(1,2)
    assert J2(15,16)>=774596660
    assert (1-Q(1,4))**2==Q(3,5)*Q(15,16)
    spin(16)
    print('Exterior heights, angle gaps, projection lengths and simultaneous bounds checked')
if __name__=='__main__':local()
