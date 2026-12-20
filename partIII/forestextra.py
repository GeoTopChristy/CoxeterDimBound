"""Rebuild the special conditions on early price trees in ranks 22-25."""
from forestgeom import Q,Geometry,probe,walk,J,M,Z,towerboxes,root
from collections import Counter
from pathlib import Path
import json
from itertools import combinations
import near30,tower,near29
if not __debug__:raise RuntimeError('Keep assertions enabled.')
base=Path(__file__).resolve().parent
def data(n):return json.loads((base/(n+'.json')).read_bytes())
def small():
    # Find every way that m can equal one on the three types.
    for rank in (2,4,5):
        G=Geometry('A'+str(rank))
        single=[]
        for i in G.I:
            v=Q(G.k,G.D[i]*G.d[i])
            if v==Q(3,4):single.append(i)
            else:
                assert Q(1,4)<v<Q(1,2) or Q(1,2)<v<Q(5,8)+Q(1,100)<Q(3+Q(22,10),8)
        assert single==([0,1]if rank==2 else [])
        eq=[]
        for i,j in combinations(G.I,2):
            m=G.product(((i,3),(j,3)),0)
            assert m>=G.H
            if m==G.H:eq.append((i,j))
        assert eq==[(0,rank-1)]
        for i in G.I:
            assert 4*G.k<=3*G.D[i]
            assert G.C[i][0]+G.C[i][-1]==2*G.k
        if rank==2:
            for i in G.I:
                j=1-i
                m=Q(3*G.D[i],4*G.k)
                b2=Q(3*G.C[i][j]**2,4*G.k*G.D[j])
                assert m==1 and b2==m+Q(1,4)-1==Q(1,4)
            # Pairing gives s>=1, so y>=1/2 in the ideal direction.
            assert M//4>134690000
            assert 4*J(1,3)**2>3*M*134690000
        print('A',rank,'m=1 single-label-6 sites',single,'two half contacts',eq)
    assert 22**2<5*100
    assert 3*J(1,3)**2>=2*M*151520000
    assert 2*J(1,3)**2>=(M+root(M*M,2)[1])*118350000
    assert J(3,5)**2>=225000000*M
    assert J(1,2)**2>=171570000*M
    assert 3*(M-root(M*M,2)[1])**2>2*128600000*M
    assert J(1,4)**2>=71796000*M
    assert 2*(M-root(M*M,2)[1])**2>(M+root(M*M,2)[1])*100000000
    assert J(1,3)**2>100000000*M
    assert J(1,3)>=317837240
    print('low A2 aggregate verified, both alternatives')
def strengthened():
    C=Counter()
    data30=data('near30')
    def check(label,name,b,normal,cap,tree):
        G=Geometry(name)
        if label.startswith(('low','pair')):
            boxes=[(q,z,0<q<12) for q,z in [(0,0),(6,6),(8,8),(9,10),(10,12),(12,16),(16,20),(20,24)]]
        else:boxes=towerboxes
        def omit(s,q,z,x,y):
            if label=='D4' and s==((1,3),)and q==9:
                assert z==12 and G.D[1]==4*G.k
                assert all(G.C[1][i]**2==2*G.k*G.D[i]for i in (0,2,3))
                return True
            if label=='X8' and s==((6,3),)and q==8:
                assert z==8 and G.D[6]==4*G.k
                return True
            if label=='outD12':return not q and 2*y<=G.H
            if label.startswith('nosmall'):return not q and 8*y<=G.H
            if label=='pairD' and q==6 and s in (((6,3),),((7,3),)):return True
            if label=='pairA' and q==6 and y<G.H:return True
            if label.startswith(('low','pair')) and y<G.H:
                if not q:return True
                if q==6:return 4*x>G.H
                return z*5<54
            return False
        # For the low A2 tree the one-label-6 case has already been
        # settled by small(), independently of any proof tree.
        initial=[J(1,4)]*G.n if normal else G.base
        if label in ('lowA2','lowA4','lowA5'):initial=[J(1,3)]*G.n
        S,m,n=probe(G,b,int(normal),boxes,omit=omit)
        C.update(cases=m,active=n,trees=1)
        C.update(walk(G,b,S,normal,cap,tree,initial,{}))
    check('A2','A2',tower.Block('A',2),True,95000000,data('near32')['A2'])
    d=data('near33')
    for tag,r,q,i,val in [('D',4,9,1,171570000),('X',8,8,6,333330000)]:
        b=tower.prepare(tag,r)
        b.V=[v for v in b.V if v[0]!=((i,3),)or b.out[id(v[-1])]!=q]
        check(tag+str(r),tag+str(r),b,False,val,d[tag])
    for label,b,normal,cap in near30.small30():
        name=label.removeprefix('better').removeprefix('nosmall').removeprefix('low').removeprefix('out')
        assert normal==(label=='outD12' or label=='betterB5' or label.startswith('low'))
        check(label,name,b,normal,cap,data30[label])
    for name,b,normal,cap in near29.short29():
        assert cap=={'pairA':338200000,'pairD':371570000}[name] and normal
        t=name[-1]+'8'
        G=Geometry(t)
        # Additional removals on D8 are spin leaves only. On A8
        # list exactly the m=1 walls. The special E8 contributes 1/2.
        if t=='D8':
            sites=[(6,7),(7,6)]
        else:
            assert [Q(G.k,w) for w in G.D[:4]]==[Q(9,16),Q(9,28),Q(1,4),Q(9,40)]
            assert G.D[:4]==G.D[7:3:-1]
            assert [(i,j)for i,j in combinations(G.I,2)if G.product(((i,3),(j,3)),0)<=G.H]==[(0,7)]
            assert G.C[0][0]+G.C[0][7]==2*G.k
            assert Q(G.D[0],4*G.k)==Q(4,9)
            sites=[(2,1),(5,6)]
        for i,j in sites:
            assert G.D[i]==4*G.k
            t2=Q(G.D[j]*G.k,G.C[i][j]**2)
            assert Q(15,16)<=t2+Q(1,2)<1
        assert Q(1- Q(1,4))**2/Q(15,16)==Q(3,5)
        check(name,t,b,normal,cap,data('near29')[name])
    assert C['trees']==48
    print('additional price trees',sorted(C.items()))
if __name__=='__main__':
    small()
    strengthened()

