"""Rank 26. Audit each remaining forest with all ranks at most eight."""
from reduce26 import *
def inputs():
 for line in (base/'reduce26.tsv').read_text().splitlines()[1:]:
    z,f,p=line.split()
    yield z,f.split('+'),list(map(int,p.split(',')))

def spec26():
    # W0 = E0+e, W7 = E7+e
    V=vectors26('E',8,6,1)
    d=Q(1,4)
    a,b,c=dot26(V[0],V[0])+d,dot26(V[7],V[7])+d,dot26(V[0],V[7])+d
    assert (a,b,c)==(Q(3,4),Q(25,36),Q(2,3))
    u,v=Q(2,3),Q(1,250)
    Z=2*(u*(1-high(1-a))+v*(1-high(1-b)))-u*u*a-v*v*b-2*u*v*c
    assert Z>Q('.3333445')
    assert Q('.17157')+Q('.17272124')>Q('.33334')
    print('E8+A1 combined x1e9 floor',Z*M//1)
    assert spec[5]+spec[3]+d==Q(59,60)
    assert J2(59,60)**2>700000000*M
    assert J2(11,12)**2>550000000*M
    S=vectors26('D',8,7,1)
    a=next(x for x in S if x[2]==2)
    assert dot26(a,a)==Q(2,3)
    assert J2(2,5)**2>=127010000*M and J2(1,2)**2>=171570000*M
    assert 2*Q('.169')/(1-Q('.169')**2)<Q('.35')
    assert J2(1,4)**2>Q('.169')**2*M*M
    assert J2(100,149)**2>171570000*M
    assert 8*J2(2,5)**2>5*203200000*M
    assert J2(4,9)**2>127010000*M
    assert J2(2,5)**2>=127010000*M and M-high(Q(1,3))*M>=J2(2,5)

def certify(propose=None):
    spec26()
    filename=base/'blocks26.json'
    data={} if propose else json.loads(filename.read_text())
    keys=set();cells=0
    left=['branch\tforest\tprices_1e9']
    for z,F,P in inputs():
        if max(int(s[1:]) for s in F)>8:
            left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
            continue
        k=z+':'+'+'.join(F)
        assert k not in keys
        keys.add(k)
        if propose:data[k]=[]
        if 'a2'in F:
            assert z=='all' and F.count('a2')==1 and 'X8'in F
            c=F.count('X8')
            assert all(y==268640000 for s,y in zip(F,P)if s=='X8')
            assert sum(P)+c*(333330000-268640000)>=M
            if 'D8'in F:
                assert F==['D8','X8','X8','a2'] and P[0]+P[-1]+664000000>=M
                P[2]=333330000
                obj=choose27(F,P,0)
                assert obj.check(True,M-sum(P[1:]),data[k],propose)
                cells+=obj.cells
                continue
            assert set(F)<={'X8','A4','E7','I2','a2'}
            assert sum(max(p,{'A4':203200000,'I2':127010000}.get(s,0))for s,p in zip(F,P))>=M
        else:
            assert F[-2:]==['A1','a1'] and P[-1]==0
            F=F[:-2];P=P[:-2]
            if z=='all':
                assert F in [['D8','D8','A4','A4'],['D8']*3]
                assert sum(P)+71796000>=M-169**2*1000
                assert sum(P)+127010000>=M
                assert sum(P[1:])+550000000>=M
                assert sum(P[1:])+371570000+71796000>=M
            elif F==['D8','D8','E8']:
                assert P[0]+600000000+171570000>=M
                assert P[0]+550000000+P[2]>=M
                assert 2*371570000+333340000>=M
            elif F==['D8','E8','E8']:
                assert P[0]+620689654+171570000>=M
                assert P[0]+700000000>=M
            else:
                assert F in [['E8','X8','F4','F4'],['E8','X8','X8']]
                assert 333340000+sum(P[1:])>=M
        assert data[k]==[]
    assert len(keys)==10 and keys==set(data) and len(left)==27
    file=base/'blocks26.tsv'
    if propose:
        filename.write_text(json.dumps(data,separators=(',',':')))
        file.write_text('\n'.join(left)+'\n')
    assert file.read_text().splitlines()==left
    print('36 inputs,',len(keys),'removed, tree nodes',cells,'remaining',len(left)-1)
if __name__=='__main__':certify()
