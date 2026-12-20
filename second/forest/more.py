"""All auxiliary price trees of the first forest pass."""
from kernel import *
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import initials as ini

def more():
    assert priced<=ini.vary
    g=geom('D',4)
    assert g.d[1]==4*g.k and all(g.C[i][1]**2==2*g.k*g.d[i] for i in (0,2,3))
    assert J2(1,2)**2>=M*171570000
    assert J2(3,5)**2>=M*225000000
    Block('A',2).check(True,95000000,load('near32')['A2'])
    d=load('near33')
    for t,r,i,skip,cap in [('D',4,1,{9},171570000),('X',8,6,{6,8},333330000)]:
        b=Block(t,r)
        assert b.C[i][i]==4*b.k
        b.V=[v for v in b.V if v[0]!=((i,3),) or b.q(v) not in skip]
        b.check(False,cap,d[t])
    # Compare every improved entry with the separate rank-generating series.
    d=load('near30')
    for name in 'B3 B5 A5 B6 D6 E6 B7 D7 B8 B9 B10 B11 B12 B13 B14 B15 B16'.split():
        b=Block(name[0],int(name[1:]))
        b.check(name=='B5',ini.rates[name][1],d['better'+name])
    for name,u,flag,cap in [('D12',2,True,524330000),('D9',8,False,306580000),('A9',8,False,306580000)]:
        b=Block(name[0],int(name[1:]))
        b.V=[v for v in b.V if v[1] or v[3]*u>b.H]
        b.check(flag,cap,d[('out' if flag else 'nosmall')+name])
    assert J2(1,3)>=317837240
    assert 3*J2(1,3)**2>=2*M*151520000
    assert 2*J2(1,3)**2>=118350000*(M+1+down(1,2))
    for name,w in ini.lowdict.items():
        if name in ('A3','B2'):continue
        b=Low(name[0],int(name[1:]))
        if name in ('A2','A4','A5'):
            # A single contact gives m=1 only for label six on A2.
            # Its opposite endpoint is ideal with s>=1, giving cost 1/4.
            for i,row in enumerate(b.C):
                a=Q(b.k,row[i])
                assert (name=='A2' and a==Q(3,4)) or Q(1,4)<a<Q(1,2) or Q(1,2)<a<=Q(5,8)
                assert row[0]+row[-1]==2*b.k and 3*row[i]>=4*b.k
            assert M//4>=w*10000 or name!='A2'
            b.normal=[max(y,317837240) for y in b.normal]
        b.check(True,w*10000,d['low'+name])
    d=load('near29')
    for t,cap in [('D',371570000),('A',338200000)]:
        b=Low(t,8)
        for i,j in ([(6,7),(7,6)] if t=='D' else [(2,1),(5,6)]):
            assert b.C[i][i]==4*b.k
            u=Q(b.k*b.C[j][j],b.C[i][j]**2)
            assert Q(15,16)<=Q(1,2)+u<1
        if t=='A':
            assert [Q(b.k,b.C[i][i]) for i in range(4)]==[Q(9,16),Q(9,28),Q(1,4),Q(9,40)]
            assert Q(b.C[0][0],4*b.k)==Q(4,9)
        b.V=[v for v in b.V if b.q(v)!=6 or (v[3]>=b.H if t=='A' else v[0] not in (((6,3),),((7,3),)))]
        b.check(True,cap,d['pair'+t])
    assert stats['trees']==48
    return {}
