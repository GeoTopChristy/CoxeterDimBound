"""Small forests and mixed D14 cases."""
from smallrank import *
from sixteen import omit
def dual():
    _,D,z,_=build('D',14)
    _,E,v,_=build('E',8)
    assert z==v==1 and E[6]==[4,8,12,10,8,6,4,6]
    weights=[(8,13,-1,1,10),(10,13,5,0,31),(13,13,2,0,26),(0,1,-1,0,9),
             (0,1,7,1,35),(4,1,-1,0,14),(6,1,-1,1,10)]
    # Coordinates in the omega basis. Scale by 1/sqrt(3) on D14 and E8.
    cols=[]
    for i,j,l,p,h in weights:
        factor=2-Q(p,2)
        x={i:(3 if j==13 else factor)/Q(D[i][j])}
        y={l:factor/E[l][6]} if l>=0 else {}
        cols.append((Q(h,100),(x,y,Q(p,2))))
    def metric(a,b):
        def gram(x,y,R):
            return sum(u*v*R[i][j] for i,u in x.items() for j,v in y.items())/Q(3)
        return gram(a[0],b[0],D)+gram(a[1],b[1],E)+a[2]*b[2]
    assert weighted(cols,metric)>=1065185318
    assert Q('.595')*3/2-Q('.405')**2/(6*Q('.595'))>Q('.846')
    assert Q('.846')**2+Q('.268646453')+Q('.071796')>1
    assert Q(56,3)*(Q2+root(Q(1,8)))**2>9 and Q(28,3)>9
    assert (1-Q2/high(3))/root(3)<Q2
    assert (1-high(Q2))**2>Q('.085786') and L(Q(1,3))>Q('.085786')
    assert L(Q(11,12))>Q('.55') and Q('.077')-Q('.071796')<L(Q(1,5))
    assert Q(3,8)**2>Q('.116') and Q('.163')<min(L(Q2),Q('.405')**2)
    assert displacement('D8',7,2,Q4)==displacement('X8',0,4,1)==Q(2,3)
    _,c,k,_=build('D',8)
    d=lambda i,j:Q(k*c[i-1][j-1],c[i-1][7]*c[j-1][7])
    assert (d(4,4),d(7,7),d(4,7))==(Q2,Q(4,9),Q(1,3))
    assert 2*(1-high(Q(1,18)))**2/(Q(17,18)+Q(2,3))>Q('.725')
    assert displacement('X8',0,5,1)==Q(3,4)
def mix(A,P):
    t,u=A[:2]
    if t=='D22':
        assert A[1:]==['A1','A1'] and P[1:]==[71796000]*2
        yield alter(A,P,0,[single(1,3,6)],828428000)
    elif A[-1]=='a1':
        assert t=='D14' and A[2:] == ['A1','a1'] and P[0]>584000000
        assert P[0]+P[1]>(884000000 if u=='D8' else 923000000) and P[2]==71796000
        yield alter(A,P,1)
    else:
        assert A==['D14','X8','a2'] and P[0]+P[1]>837000000 and P[1]>=268646453 and P[2]>=71796000
        yield alter(A,P,0)
        yield alter(A,P,1,omit(u)+[single(6,3,8)])
def small(A,P):
    if A[0]=='X8':
        assert A==['X8']*3+['a1'] and len(set(P[:3]))==1
        yield spec(cut(make(A,P,0),[single(6,3,6),single(0)]),333340000)
    elif A[0] in ('A4','E6'):
        assert 'a3' in A and set(A)<={'a3','I2','E6','A4'} and sum(P)-P[A.index('a3')]+95000000>=M
    else:
        assert A.count('D8')>=2 and all(P[i]==300010000 for i,t in enumerate(A) if t=='D8')
        assert sum(P)-600020000+725000000>=M
        b=make(A,P,A.index('D8'))
        assert dict(b.ranges)[6]==6
        yield spec(cut(b,omit('D8')),371570000)
        updated=sum(P)+(A.count('D8')-1)*(371570000-300010000)
        if A[0]=='A8':
            assert A[1:]==['D8','D8','a1']
            yield spec(make(A,P,0),370000000)
            updated+=370000000-P[0]
        assert updated>=M
def run():
    dual()
    stage('rays24','mix24',mix)
    stage('rays25','small25',small)
if __name__=='__main__':run()
