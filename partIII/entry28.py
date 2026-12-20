"""Additional first-pass forest and A-chain validations, ranks 24--28."""
from forestgeom import diagram,Geometry,probe,walk,M,J,Q
from forestfeed import data,initial,routes,choices,f,vectors,unit,j
from collections import Counter
from tower import Block
import start26,start27,low28
def feeds():
    ds,full,tag=initial()
    for n in (26,27,28):
        actual={}
        for F,P,z in {26:start26.next26,27:start27.stage27,28:low28.redB}[n](ds):
            assert (F,z)not in actual
            actual[F,z]=P
        stats=Counter()
        for F,w in choices(n,f.set30(ds)):
            for z,V,U in routes(F,w,full,tag,stats,early=n>=27):
                if n==28 and F.count('E8')>1:
                    assert F==('E8','E8','E8','A3','a1') and V==[281250000]*3+[151520000,0]
                    assert sum(V)+4900000>M
                    # Only A3 remains after deleting the three completed factors.
                    _,_,C,k=diagram('A3')
                    assert [(i,v)for i in range(3)for v in range(1,4)if C[i][i]*v==4*k]==[(1,2)]
                    assert all(Q(C[i][1]**2,C[i][i]*C[1][1])==Q(1,3)for i in (0,2))
                    assert all(C[i][0]+C[i][2]==2*k and Q(k,C[i][i])==Q(2,3)for i in (0,2))
                    assert C[0][0]==C[2][2]==3*C[0][2]
                    assert 93*unit(Q(3,4))//200>j(Q(3,8))
                    assert 3*J(3,8)**2>2*(M-3*281250000)*M
                    stats['triple']+=1
                    continue
                assert actual.pop((F,z))==V,(F,z)
                stats['target']+=1
        assert not actual
        print('rank',n,sorted(stats.items()),flush=True)
def chains():
    for n in range(24,29):
        G=Geometry('A'+str(n))
        b=Block('A',n)
        S,_,_=probe(G,b,0,[(0,0,False)])
        r=walk(G,b,S,False,M,data('single'+str(n)),G.base,{},ext=False)
        print('A',n,sorted(r.items()),flush=True)
if __name__=='__main__':
    feeds()
    chains()

