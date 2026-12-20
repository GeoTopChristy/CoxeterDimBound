"""Last four disconnected rows for dimension 23."""
from orchidreview import *
import top23 as tp
from near30 import set30
def distinct():
    a0=data('tower')
    records=[(int(t[1:]),t[0],*a0[t][:2])for t in ['A10','D9','A3']]+[(1,'A',0,71796000)]
    out=list(set30(records))
    assert len(out)==4 and all(x<y for n,t0,x,y in out)
    print('starting columns',out)
def common(F,P,i,C):
    if F[i]=='A1':return [({1:1},sqrt(Q(P[i],M)))]
    b,flag,cap=r.select(F,P,'all',i,0)
    view,S,Y=setupview(C,F,P,i,b,flag)
    if not flag:b.normal=b.Y
    assert all(x<=y for x,y in zip(b.normal,Y,strict=True))
    return list(wallrows(b,S,C,1))
def pre9(F,O,J,S,B):
    yield {3:-1},-sqrt(2,1)
    _,K=scg.gram('D9')
    for j,(v,R)in enumerate(zip(K,order('D9',1),strict=True)):
        a=v[2]**2/(4*v[j])
        assert a>=Q(1,2)
        yield R
        yield {j+1:1},sqrt(v[j])*(Q(price(1/(2*a)),M)if a>Q(1,2)else 1-sqrt(1/v[j],1))
    p=10
    roots=[{1:-sqrt(a)}for a,h in S]
    for f,o,l,rows in zip(F,O,J,B,strict=True):
        a,h=S[l]
        for A,t0 in rows:yield {p-1+k:v for k,v in A.items()},t0
        E,K=scg.gram(f)
        if h:
            for j,m in o[0]:roots[l][p+j]=-sqrt(Q(E[j]*{3:1,4:2,6:3,0:4}[m],4))
        for j,(v,R) in enumerate(zip(o[2],order(f,p),strict=True)):
            if h:
                x=h*2
                if x==v:y=lower(1-sqrt(1/(E[j]*K[j][j]),1))
                elif x>v:y=min(price(v/x),lower(1-sqrt(x,1)+sqrt(v)))
                else:y=price(x/v)
                if y>0:yield {p+j:1},sqrt(K[j][j])*y/M
            yield R
        p+=len(E)
    for A,(a,h) in zip(roots,S,strict=True):
        if h:yield A,-sqrt(2*a,1)
def top():
    distinct()
    oc.check9()
    C=Counter();book=data('top23')
    for z,F,P,line in lines('iris23'):
        item=book.pop('+'.join(F))
        if z=='ordinary':
            assert F==['d9','X8','B6']and item==[]
            assert Q(47,50)<4-16/(3+sqrt(5))<4-16/(3+sqrt(5,1))<1
            assert L(Q(47,50))+sum(P[1:])>=M
            continue
        assert z=='all'
        i=0 if F[0]=='A10'else 1
        assert F[i]==('D9'if i else 'A10')
        b,flag,cap=r.select(F,P,z,i,0)
        if i:
            assert flag and F in (['D12','D9','A1','A1'],['D9','D9','B5'])
            assert F.count('D9')==1 or P[0]==P[1]
            b.V=[v for v in b.V if v[0]!=((2,3),)or v[1]]
            b.compat.clear()
        view,S,Y=setupview(C,F,P,i,b,flag,no3=bool(i))
        if not i:
            assert F==['A10','D8','D4','A1']and not item[1]
            Y=[max(v,price(Q(1,4))) for v in Y]
        safe=ra.CheckPairs(b,view,improve(b,S,C),C)
        assert cap==M-sum(P)+P[i]
        with scale():analyze(view,safe,True,cap,item[0],Y,C,dualrich)
        if not i:continue
        X=F[:1]+F[2:]
        B=[common(F,P,j,C)for j in range(len(F))if j!=1]
        A=[tp.primary(F,P,j)if t0!='A1'else [({1:1},sg.low(Q(P[j],M)))]for j,t0 in enumerate(F)if j!=1]
        for rows,expected in zip(A,B,strict=True):compare(rows,expected)
        for (O,J,S),W in zip(tp.options9(X),item[1],strict=True):
            _,rows=tp.fill9(X,O,J,S,A)
            terms=list(pre9(X,O,J,S,A))
            compare(rows[:len(terms)],terms)
            checkw('D9',0,X,O,J,S,rows,W,C,len(terms))
    assert not book and not tab('top23')and C['weights']==156 and C['trees']==3 and C['nodes']==29
    print(23,'disconnected',0,sorted(C.items()))
if __name__=='__main__':
    r.configure()
    top()
