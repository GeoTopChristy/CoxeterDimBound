"""D16-D19: actual exterior trees, collar multipliers and spin wall cases."""
from swapcheck import *
import collar16 as c,arc16 as a16,arcverify as av,turn17 as t17
import forestjoint as fj
def shift(s,l,b,x,y):
    return [()]+[((i,x/u,y/u if y else None,d),)for i,(d,u)in enumerate(zip(fj.D(s),b,strict=True),l)]
def aligned(S):
    left=sum(x for i,x,y,d in S)
    if any(x!=y for i,x,y,d in S):
        yield {0:left/2,**{i:sqrt(x,1)for i,x,y,d in S}},left/2
        if any(y is None for i,x,y,d in S)or left>=2:return
    right=sum(y for i,x,y,d in S)
    A={i:sqrt(y,1)for i,x,y,d in S}
    rhs=[]
    if left<1:rhs.append(1-sqrt(1-left,1))
    if left<=1<=right:rhs.append(1-min([Q(1,2)]+[sqrt(y/d,1)for i,x,y,d in S]))
    if right>1:
        A[0]=(right-1+min(1,right-1))/2
        if left<=2:
            g=min(right-1,max(left-1,Q(1,4)))
            rhs.append(1+g-sqrt(g,1))
        if right>=2:rhs.append(max(Q(1),left/2))
    yield A,min(rhs)
def dual(s,j,weights,plus):
    B,l,h=fj.options(s)[j]
    U=shift(s,17,B,l,h)
    T=shift('D16',1,c.Dsel[0],Q(1,4),Q(1,4))
    assert [x[0][1]for x in T[1:]]==[Q(1,2)]+[Q(i,8)for i in range(2,15)]+[2,2]
    def cols():
        yield {1:sqrt(Q(1,2),1)},1-sqrt(Q(1,2),1)
        yield {7:sqrt(Q(7,32),1),9:sqrt(Q(9,32),1)},Q(3,4)
        for R in T[1:]:yield from aligned(R)
        for i,p0 in enumerate(B,17):yield {i:1},Q(price(min(Q(1,2),l/p0)),M)
        for e,k in product(T,U[1:]):yield from aligned(e+k)
    def allcols():
        for row,rhs in cols():
            yield row,rhs
            if 0 in row:yield {i:v for i,v in row.items()if i},rhs-Q(7,100)*row[0]
        if plus:
            assert len(B)==4 and max(B)==1 and l==h==Q(1,4)
            for e,k in product(T,U):yield from aligned(e+k+((21,Q(1,4),Q(1,4),1),))
    X=Counter();lhs=0;R=list(allcols())
    for i,t in weights:
        assert type(i)==type(t)==int and 0<=i<len(R) and t>=0
        A,value=R[i];lhs+=2*t*value
        for k,v in A.items():
            assert v>=0
            X[k]+=v*t
    loss=Q(X[0]**2)
    for offset,T0 in [(1,'D16'),(17,s)]+([(21,'A1')]if plus else []):
        G=forestfeed.vectors(T0)[0]
        for i,row in enumerate(G):
            if not X[offset+i]:continue
            for k,v in enumerate(row):
                loss+=sqrt(v,1)*X[offset+i]*X[offset+k]
    return lower((lhs*10**8-loss)/10**16)
def collars():
    book=data('collar16')
    prices={};hits=set()
    c.root16()
    assert Q('.24')+Q('.415')**2+2*Q('.585')**2>1 and Q('.58788')+Q('.24')+Q('.415')**2>1
    assert (6*sqrt(2,1)-8)/7<Q('.07')
    for n in [23,22]:
        N=str(n);C=Counter();left=[]
        for z,F,P,line in lines('weave'+N):
            if F[0]!='D16' or F[-1]!='a1':left.append(line);continue
            assert z=='all'and P[0]>=587880000 and sum(P[1:])>=240000000 and not P[-1]
            items=book.pop('+'.join(F))
            if F==['D16','F4','A1','a1']:
                assert P[1]+L(Q(1,3))+739000000>=M and P[1]+267000000+739000000>=M
                assert Q(1,2)in details('F4')[2]and L(Q(3,4))+739000000>M
                steps=[(0,739000000,dict(nos=True)),(1,M-739000000-P[2],dict(skip=w.choose('F4')))]
            else:steps=[(0,M-sum(P[1:]),dict(nos=True))]
            remain=M-55720000-sum(max(v,c.be(t,c.J2(1,2)))for t,v in zip(F[1:-1],P[1:-1]))
            assert remain>=M-55720000-sum(max(v,pairprice(t,J(1,2)))for t,v in zip(F[1:-1],P[1:-1]))
            if remain>P[0]:
                assert remain<=688850000
                steps.append((0,remain,dict(skip=[(((3,3),),0)],dirs=[J(1,2)]*16,threshold=(1,1))))
            for (i,target,o),(b,flag,amount),proof in zip(steps,c.tasks(F,P),items,strict=True):
                assert target==amount and flag
                prove(C,F,P,i,b,target,proof,**o)
            if set(F)&{'H3','H4'}:continue
            s=F[1]
            if s not in prices:
                assert fj.options(s)==c.variants(s)
                cert=book.pop(s)
                assert len(cert)==len(fj.options(s))>0
                prices[s]=[dual(s,j,row,False)for j,row in enumerate(cert)]
            for j,score in enumerate(prices[s]):
                if score+sum(P[2:])>=M:continue
                assert F[2:]==['A1','a1']and s in ('D4','F4')and score+L(Q(1,3))>=M and 267000000+sum(P)>M
                k=s+'plus'+str(j)
                assert dual(s,j,book[k],True)>=M
                hits.add(k)
        assert left==tab('collar'+N) and len(left)=={22:403,23:94}[n]
        print(n,'collar',len(left))
        total(C,*{22:(28,3676),23:(17,1071)}[n])
    count=sum(map(len,prices.values()))+len(hits)
    assert set(book)==hits and count==257
    print('D16 cusp',count,'additional factor',sorted(hits),flush=True)
def alternatives(s):
    assert 8<=s<=13
    out={(0,0),(0,1)}
    for i in range(1,s):
        a=Q(i*(s-i),2*s)
        for j in range(i+1,s):
            b=a+Q(j*(s-j),2*s)+Q(i*(s-j),s)
            assert b>1 or (b==1 and i==1 and j==s-1)
        for b in [2*a,3*a]:assert b>1 or Q(3,4)<b<1
        if a>1 or Q(3,4)<a<1:continue
        out.add((i,1))
        if i==1:
            assert Q(1,2*s)<Q(1,4) and 1-a>0
        elif s==8 and i==2:assert a==Q(3,4)
        else:out.add((i,0))
    return out
def arcs():
    book=data('arc16')
    rest=data('turn17')
    for s in (8,9,10,11):
        rows=a16.coeff if s==8 else {tuple(map(int,k.split('_')[1:])):rest.pop(k)for k in list(rest)if k.startswith(str(s)+'_')}
        assert set(rows)==alternatives(s)
        av.check(s,rows)
    assert min(t17.triplet(t)for t in ('B5','D5'))>=M
    assert 657150000+2*L(Q(1,2))>M
    for n in [23,22]:
        N=str(n);C=Counter();left=[]
        for z,F,P,line in lines('collar'+N):
            if F[0]!='D16':left.append(line);continue
            assert z=='all'and 'a1'not in F
            b,flag,cap=r.select(F,P,z,0,0)
            f.nos(b)
            prove(C,F,P,0,b,cap,book.pop('+'.join(F)),nos=True)
            if cap>713815991:
                assert F==['D16','b5','A1'] and 713815991+P[1]+L(Q(1,2))>=M
        assert left==tab('arc'+N)and len(left)=={22:381,23:87}[n]
        print(n,'arc',len(left))
        total(C,*{22:(22,1212),23:(7,197)}[n])
        C=Counter();left=[]
        for z,F,P,line in lines('arc'+N):
            tag='+'.join(F)
            if tag not in rest:left.append(line);continue
            assert z=='all'
            cert=rest.pop(tag)
            b,flag,cap=r.select(F,P,z,0,0)
            f.nos(b)
            assert cap<={'D17':816831281,'D18':873064676,'D19':886667114}[F[0]]
            prove(C,F,P,0,b,cap,cert.pop(0),nos=True)
            if F[0]=='D17'and len(F)==2 and F[1].isupper():
                t=F[1];W=[657150000,P[1]]
                assert t in ('A5','B5','D5','B6','E6')
                skip={'B5':[(((3,3),),0)],'D5':[(((3,3),(4,3)),0)]}.get(t,[])
                b=t17.super17(t17.choose27(F,W,1))
                w.gone(b,skip)
                prove(C,F,W,1,b,342850000,cert.pop(0),plain=True,dirs=[J(1,2)]*int(t[1:]),threshold=(1,Q(1,2)),skip=skip)
            assert not cert
        assert left==tab('turn'+N)and len(left)=={22:354,23:84}[n]
        print(n,'turn',len(left))
        total(C,*{22:(30,4288),23:(5,143)}[n])
    assert not book and not rest
if __name__=='__main__':
    r.configure()
    collars()
    arcs()
