"""Check actual exterior diagrams and all conditional cuts from 82 down to 2."""
from branch25 import *
import joint25 as j25,last16,tri25,rank25,rays25,small25,finite25,rim25
from copy import copy
class Late(Audit25):
    def necessary(self,facts,edges,q,z,one,status,ell):
        line=super().necessary(facts,edges,q,z,one,status,ell)
        if not line:return
        x,y,Y,T=line
        H=self.H;s=self.nameof[id(facts)]
        opt=self.opt
        if (s,q)in opt.get('skip',()):return
        if opt.get('twenty') and not q and s==((0,7),):
            assert y<=H
            strengthen(Y,1,690000000)
        if 'finite'in opt and not q and s==((3,3),)and opt['finite'][0]==Q('.499'):
            for i in range(3,7):strengthen(Y,i-1,joint(Q(2*i,min(i,4)**2),Q(1,5),Q('.4')))
        if 'linked'in opt:
            if (s,q)!=(((1,3),),6) and y<H:return
            if len(s)==1 and s[0][1]==3:
                t=s[0][0]+1
                if q==6 and (t==20 or self.name=='D23'and t in [22,23]):return
                if q==12 and t in [13,14,16,19,20,21]:return
        for k,u in opt.get('known',()):
            if (s,q)==(k,u):continue
            a,_=self.G.cover[k]
            assert a[0]==a[1]
            d=Q(a[0],H)-1+Q(u,24)
            lo,hi=self.outer[q,u]
            l=sqrt(Q(x,H)*d)-Q(hi,Z)-Q(self.G.product(s,1,k),H)
            g=sqrt(Q(y,H)*d,1)-Q(lo,Z)-Q(self.G.product(s,0,k),H)
            if not valid(l,g):
                self.count['known conflict']+=1
                return
        return x,y,Y,T
    def start(self):
        normal,Y=super().start()
        o=self.opt
        for k,q in o.get('known',()):
            f,e=self.G.cover[k]
            x,y,L,_=ra.View.necessary(self,f,e,q,q,bool(q),0,0)
            assert x==y
            Y=list(map(max,Y,L))
        if o.get('sixth'):strengthen(Y,5,790000000)
        if 'linked'in o:
            w=o['linked']
            for i in range(6,24):
                v=Q(23 if self.name=='D23'and i==22 else i,8)
                for c in [Q(0),Q(1,4)]:
                    d=v+c
                    if d<1:continue
                    g=min(1,d-1)
                    t=Q(3,4)if d==1 else(1+d+g)/2-sqrt(g,1)-Q('.035')*(d-1+g)
                    strengthen(Y,i-1,lower((t-w*sqrt(c,1))/sqrt(v,1)))
        if 'rim'in o:
            v=o['rim']
            for i in range(2,25):
                L=Q(24 if self.name=='D24'and i==23 else i,4)
                a=1-v
                r=a*sqrt(L)/2 if normal else(a*a*L-v*v)/(2*a*sqrt(L,1))
                strengthen(Y,i-1,lower(r))
            strengthen(Y,3,lower(1-sqrt(Q(1,8),1)))
        return normal,Y
    def verify(self,b,target,proof):
        if 'added'not in self.opt:
            return super().verify(b,target,proof)
        normal,Y=self.start()
        c=copy(b);c.r=self.n
        c.V=[(*v[:4],v[4][:self.n],v[5])for v in b.V]
        S,m,n=probe(self,c,2 if normal else 0,self.boxes,6 if normal else 0)
        # Check the extra rows in the original unit directions.
        basis=self.opt['added']
        assert b.r==self.n+len(basis)
        for _,_,_,_,Z0,_ in b.V:
            assert not any(Z0[self.n:])
        for i,(A,t)in enumerate(basis,self.n):
            assert all(x>=0 for x in A.values())
            assert sum(x*y*b.K[j][k] for j,x in A.items()for k,y in A.items())<=M or self.opt.get('tri')
            for k in range(i):
                assert b.K[k][i]==b.K[i][k] and b.K[k][i]>=sum(x*b.K[k][j]for j,x in A.items())
            assert b.K[i][i]>=M
            Y.append(t)
        assert all(a<=z for a,z in zip(b.normal if normal else b.Y,Y,strict=True))
        safe=ra.CheckPairs(c,self,S,self.count)
        b.ok=safe.ok
        assert b.check(normal,target,proof)
        self.count.update(trees=1,added=b.cells,cases=m,active=n)
def replay(F,P,C,b,h,target,i=0,**o):
    view=Late(geom(F[i].upper()),F[:i]+F[i+1:],P[:i]+P[i+1:],P[i],C,o)
    try:view.verify(b,target,h)
    except Exception:
        print(F,i,target,o,flush=True)
        raise
def total(C,n,k):
    assert C['trees']==n and C['leaves']+C['splits']+C['added']==k
    print('late',n,k,sorted(C.items()),flush=True)
def jointplan(F,P):
    n=int(F[0][1:])
    cap=M-sum(P[1:])
    if F[1]=='D12':
        assert F==['D12','D12','A1']and P[2]>=80000000
        cap=460000000
    yield P,cap,dict(nos=True)
    if n==12:L=[(2,3,12),(2,4,0),(1,4,6)]
    elif n==16:L=[(4,3,0),(2,3,6)]
    elif n==20:L=[(4,3,12),(4,4,0)]
    elif 'a1'in F:
        assert n==17
        L=[(6,3,0)]
    else:
        assert n==17 and F[1:]in (['D8'],['X8'])
        yield [657150000,P[1]],342850000,dict(i=1,super=True,Y=J(1,2),absent=[((0,3),)]if F[1]=='X8'else [])
        L=[(3,3,0)]
    yield P,cap,dict(skip=[(((j-1,l),),q) for j,l,q in L],twenty=F==['D20','A4','a1'])
def jointpass():
    C=Counter();book=data('joint25');left=[]
    for z,F,P,line in lines('pair25'):
        k='+'.join(F)
        if k not in book:left.append(line);continue
        for (b,flag,cap),(W,t,o),proof in zip(j25.cases(F,P),jointplan(F,P),book.pop(k),strict=True):
            assert cap>=t
            replay(F,W,C,b,proof,cap,**o)
    assert not book and len(left)==52 and left==tab('joint25')
    total(C,62,4518)
    C=Counter();book=data('last16');left=[]
    for z,F,P,line in lines('joint25'):
        if F[0]!='D16':left.append(line);continue
        u,v=book.pop('+'.join(F))
        cap=M-sum(P[1:])
        b=p.choose27(F,P,0)
        replay(F,P,C,p.nos(b),u,cap,nos=True)
        b=p.choose27(F,P,0)
        b.V=[w for w in b.V if w[3]>=b.H and(w[1]or w[0]!=((3,3),))]
        b.normal=[max(x,J(1,2))for x in b.normal]
        assert cap-55720000<688850000
        replay(F,P,C,b,v,cap-55720000,atleast=1,mixed=1,c4out=True,Y=J(1,2))
    assert len(left)==43 and left==tab('last16')and sum(map(len,book.values()))==204
    total(C,18,594)
def triplan(F,P):
    cap=M-sum(P[1:])
    if F[0]=='D13':
        assert cap<=619040000
        yield cap,dict(nos=True)
        yield cap,dict(skip=[(((1,3),),9)])
        return
    skip=[(((1,3),),6)] if F==['D23','A1','A1']else []
    yield cap,dict(nos=F[0]=='D23',absent=[((2,3),)],skip=skip)
    if F[0]=='D23':
        yield cap,dict(absent=[((2,3),),((3,4),)],skip=skip+([(((1,3),),12)]if skip else []))
        cap=828430000
    yield cap,dict(absent=[((10,3),)])
    A=[]
    for i,k,a,c in [(6,14,Q(2,15),Q(1,5)),(8,16,Q(2,9),Q(1,9))]:
        d=i*(a+c)**2+(k-i)*c*c
        assert 3*(a+c)==1 and i*a+11*c==3 and d<1
        A.append(({i-1:sqrt(a*a*i/d,1),k-1:sqrt(c*c*k/d,1)},price(d)))
    yield cap,dict(known=[(((i,3),),0)for i in (2,10)],added=A,tri=True)
def tripass():
    C=Counter();book=data('tri25');left=[]
    for z,F,P,line in lines('last16'):
        k='+'.join(F)
        if k not in book:left.append(line);continue
        for (b,flag,cap),(t,o),h in zip(tri25.branches(F,P),triplan(F,P),book.pop(k),strict=True):
            assert cap>=t
            replay(F,P,C,b,h,cap,**o)
    assert not book and len(left)==32 and left==tab('tri25')
    total(C,36,12798)
def rankplan(F,P):
    s=F[1];cap=M-P[1]
    opt=dict(mode='no34_regular',label4=True,nohalf=True)
    if F[0][0]=='D':
        yield 875000000,opt.copy()
        opt['nos']=True
    if s=='a3':
        yield 911000000,opt
        for i in [5,10]:yield cap,dict(opt,absent=[((i,3),)])
        yield cap,dict(opt,external=(((1,3),),12))
    elif s=='a2':
        yield 905000000,opt
        if F[0][0]=='B':
            yield cap,dict(opt,absent=[((4,3),)])
            yield cap,dict(opt,sixth=True)
        else:yield cap,dict(opt,external=(((0,4),),8))
    else:
        assert s in ('b2','i2')
        yield cap,opt
def rayplan(F,P):
    R=int(F[0][1:])
    if R==21:
        yield 800000000,{}
    elif R==22:
        if F[1]=='A1':
            yield 819000000,{}
            yield 828430000,dict(mode='small',joint=[(Q(1,4),Q('.331'))])
        else:
            yield 860000000,{}
            if F[1]!='B2':yield 899000000,dict(mode='small',joint=[(Q(1,3),Q('.375'))])
    else:
        assert R==23
        yield 836000000,{}
        l=0
        for u in [22,26,28,31]:
            yield M-71796000-l*l*100000,dict(long=Q(u,100),y4=True)
            l=u
        w=267
        grid=[290,310,340,375,405] if F[0][0]=='B' else [269,271,273,275,277,279,282,285,288,291,295,300,305,311,318,327,337,350,365,385,405]
        for u in grid:
            yield M-max(71796000,w*w*1000),dict(mode='small',joint=[(Q(1,4),Q(u,1000))],linked=Q(u,1000))
            w=u
def smallplan(F,P):
    if F[0]=='X8':
        yield 333340000,dict(absent=[((0,3),)])
    elif F.count('D8')>=2:
        yield 371570000,dict(i=F.index('D8'),skip=[(((6,3),),6),(((7,3),),6)])
        if F[0]=='A8':yield 370000000,{}
    else:assert 'a3'in F and sum(P)-P[F.index('a3')]+95000000>=M
def middle():
    for src,dst,seq,plan,n,nt,N in [('tri25','rank25',rank25.tasks,rankplan,24,21,18885),
       ('rank25','rays25',rays25.rays,rayplan,12,51,7671),('rays25','small25',small25.steps8,smallplan,4,7,119)]:
        C=Counter();book=data(dst);left=[]
        for z,F,P,line in lines(src):
            k='+'.join(F)
            if k not in book:left.append(line);continue
            for (b,cap),(t,o),h in zip(seq(F,P),plan(F,P),book.pop(k),strict=True):
                assert cap>=t
                replay(F,P,C,b,h,cap,**o)
        assert not book and len(left)==n and left==tab(dst)
        total(C,nt,N)
def rows24(b,large):
    A=[]
    for raw,y in finite25.stock25(large):
        d=p.high(sum(x*z*b.K[i][j]for i,x in raw.items()for j,z in raw.items())/M)
        A.append(({i:x/d for i,x in raw.items()},y*M//d))
    return A
def finiteplan(F,P,b,name):
    typ,tag=F
    cap,u,end=finite25.limits4(F)
    opt=dict(nos=typ=='D24')
    if name=='base':return cap,{}
    if 'spin'in name:
        assert typ=='D24'
        low=name.startswith('low')
        large=name[-1]=='1'
        known=[(((23,3),),0)]
        if not large:known.append((((0,3),(14,3)),0))
        o=dict(added=rows24(b,large),known=known)
        if low:
            assert tag=='a1'
            return 971000000,dict(o,atleast=2,mixed=2,Y=J(2,3))
        return (957000000 if tag=='a1'else 914214000),o
    raise ValueError(name)
def finitepass():
    C=Counter();book=data('finite25')
    for z,F,P,line in lines('small25'):
        bound,top,end=finite25.limits4(F)
        assert top**2*1000+bound>=M and top<=393
        d=707 if F[1]=='A1'else 0
        assert d==0 and end>=708 or d==707 and Q(2*top*1000,1000000-top**2)<=end
        points=sorted({x for x in finite25.grid+[d,end]+list(range(d-d%10,end+1,10))if d<=x<=end})
        assert points[0]==d and points[-1]==end
        bars={}
        for a,u in zip(points,points[1:]):
            pr=J(a*a,1000000+a*a)
            floor=pr//1000000
            if floor<=top:bars[a]=[u,pr,floor]
        series=iter(finite25.sets4(F,P))
        first=next(series)
        assert first[0]=='base'
        from itertools import chain
        for name,b,cap in chain([first],series):
            ref='+'.join(F)+'_'+name
            h=book.pop(ref)
            if '_' not in name:t,o=finiteplan(F,P,b,name)
            else:
                a,v=map(int,name.split('_'))
                u,pr,cur=bars[a]
                assert v==cur
                # End a segment either at the next certificate or at the upper bound.
                nextv=next((l for l in range(v+1,top+1) if '+'.join(F)+'_'+str(a)+'_'+str(l) in book),top)
                bars[a][2]=nextv
                assert a!=499 or u==500
                t=M-max(v*v*1000,pr*pr//M)
                o=dict(nos=F[0]=='D24',finite=(Q(a,1000),Q(u,1000),Q(nextv,1000)))
            assert cap>=t
            replay(F,P,C,b,h,cap,**o)
        assert all(x[2]==top for x in bars.values())
        print('finite',F,C['trees'],flush=True)
    assert not book
    total(C,577,110041)
def rimcase(F,P):
    o=dict(nos=F[0]=='D24')
    if F[1]=='A1':
        if o['nos']:yield 859000000,o
        yield 914214000,dict(o,known=[(((1,3),),12)],absent=[((5,3),)])
        pts=[292,295,298,300,305,310,376]
    else:pts=[0,210,240,270,280,290,300,310,317,330,350,376]
    for a,v in zip(pts,pts[1:]):
        yield M-max(P[1],a*a*1000),dict(o,known=[(((0,4),),6)],rim=Q(v,1000))
def rimpass():
    C=Counter();book=data('rim25')
    for z,F,P,line in lines('small25'):
        for i,((b,cap),(target,o))in enumerate(zip(rim25.extra(F,P),rimcase(F,P),strict=True)):
            assert cap>=target
            replay(F,P,C,b,book.pop('+'.join(F)+'_'+str(i)),cap,**o)
    assert not book
    total(C,37,1193)
if __name__=='__main__':
    jointpass()
    tripass()
    middle()
    rimpass()
    finitepass()

