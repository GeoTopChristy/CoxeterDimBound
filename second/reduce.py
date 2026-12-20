from middle import *
@cache
def improvements(t,a,v):
    l=j(min(1/(1+4*a),v))
    m=M-hi(a)
    if t[0]in 'HI' or l<=m:return wall(t,min(l,m)),[min(l,m)]*rank(t)
    D,G,*_=gram(t)
    Y=[min(l,max(m,M-hi(1/(d*(2 if d*a<1 else 1)))))for d in D]
    return paircost(G,Y),Y
def reduce(tr,z,F,P,db):
    h=db.pop(tr.key)
    if h is None:return P
    if 'a1'in F:
        assert h==[] # checked, including all bins, by roots.py
        tr.msg.append('roots')
        return
    assert z=='all'
    values={'a10':1,'a11':1,'d10':2,'d11':3}
    u=next((i for i,s in enumerate(F)if s.islower()),None)
    i=u if u is not None and F[u] in values else 0
    t=F[i];r=rank(t)
    B=lambda:make(F,P,i)
    if t in values:
        a=R(values[t],8)
        v=R(r,2*r+2) if t.startswith('a') else R(1,2)
        b=cut(B(),lambda S,m,x,y,q,z:m or y>a)
        tr.check(b,False,cap(P,i),h.pop(0))
    else:
        assert t in ('D12','D16','D17')
        tr.check(excise(B(),r-2,r-1),u!=None,cap(P,0),h.pop(0))
        if t=='D16':
            assert u!=None and F[u]in ('a2','a3','a4','b2','i2')and not h
            return
        assert u==None
        if t=='D17':tr.check(excise(B(),2),False,cap(P,0),h.pop(0))
        a,v=(R(1,4)if t=='D17'else R(1,2)),R(1,2)
    Y={}
    for k,s in enumerate(F):
        if k==i:continue
        assert s.isupper()
        value,Y[k]=improvements(s,a,v)
        P[k]=max(P[k],value)
    if sum(P)<M:
        k,w=h.pop(0)
        assert k!=i and F[k][0] in 'ABDEXF' and rank(F[k])>=3
        b=normal(make(F,P,k),Y[k])
        cut(b,lambda S,m,x,y,q,z:y>=(min(v,1/(4*a))if m else 1/(4*a)))
        tr.check(b,True,cap(P,k),w)
    assert not h
def nine(tr,z,F,P,db):
    n=sum(map(rank,F))
    low=z=='low'
    if n==25 and (low!=tr.stage.startswith('nine')) or z=='all' and 'b5'not in F:return P
    k=next(s for s in F if s.islower())
    assert k in ('a9','d9','b5') and (z=='all')==(k=='b5')
    assert 'E8'not in F and sum(x.islower()for x in F)==1
    h=db.pop(tr.key if n==24 else '+'.join(F))
    if h is None:return P
    i=F.index(k)
    p=int(i==0)
    def test(b,q=p,flag=True):tr.check(b,flag,cap(P,q),h.pop(0))
    if low:
        P=[max(price,nineprice(k,t)) if t!=k else price for t,price in zip(F,P)]
        if sum(P)<M:
            t=F[p]
            assert t in ('D16','B16','D15','B15','A15','D8','X8','A8')
            for a in [None]+options(t):
                b=short9(make(F,P,p),k)
                if not a:cut(b,lambda S,m,x,y,q,z:10*y>=9)
                test(normal(b,[ninecost(k,v)for v in a]if a else j(R(2,3))))
    elif k=='a9':
        b=excise(make(F,P,i),3,5)
        test(cut(b,lambda S,m,x,y,q,z:m or 8*y>1),i,False)
        y=j(R(9,20))
        P=[max(v,wall(t,y)) for t,v in zip(F,P)]
        if sum(P)<M:
            assert F[p] in ('A8','D8','X8','D16')
            b=normal(make(F,P,p),y)
            test(cut(b,lambda S,m,x,y,q,z:20*y>=9 if m else 4*y>=5))
    else:
        assert cap(P,i)<600000000
        if k=='b5':
            P=[max(v,wall(t,j(R(1,2))))for t,v in zip(F,P)]
            if sum(P)<M and not any(t.startswith('H')for t in F):
                p=F.index('D4') if n==25 and 'D4'in F else p
                b=normal(make(F,P,p),j(R(1,2)))
                cut(b,lambda S,m,x,y,q,z:(y>=1 or (2*x<=1<=2*y and z>=12))if m else y>=2 or x<=1<=y)
                test(b,p)
    assert not h
if __name__=='__main__':
    assert 2236**2<5*1000**2 and 4-R(16000,5236)>R(47,50) and j(R(47,50))**2>600000000*M
    for n in ('24','25'):
        audit('start'+n,'reduce'+n,reduce)
        audit('special'+n,'nine'+n,nine)
    audit('nine25','ordinary25',nine)
