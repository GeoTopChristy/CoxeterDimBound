"""Rank 24. Audit actual signatures and cut conditions in the early reductions."""
from late25 import *
import special24,nine24,pair24
def second24():
    C=Counter(); book=data('reduce24'); left=[];count=Counter()
    prices={'a10':8,'d10':4,'a11':8,'d11':Q(8,3)}
    for z,F,P,line in lines('start24'):
        cert=book.pop(z+':'+'+'.join(F))
        if cert is None:
            left.append(line)
            continue
        if not cert:
            assert F[-1]=='a1'and reduce25.rootcase(z,F,P)
            count[z]+=1
            continue
        assert z=='all'
        T=F[0]
        loc=next((i for i,s in enumerate(F)if s in prices),None)
        if loc!=None:
            j=loc;k=F[j];a=1/Q(prices[k]);r=int(k[1:])
            v=Q(1,2)if k[0]=='d'else Q(r,2*r+2)
            opts=[dict(upto=prices[k])]
        else:
            j=0;k=T;v=Q(1,2)
            assert k in ['D12','D16','D17']
            a=Q(1,2)if k=='D12'else Q(1,4)
            opts=[dict(nos=True)]
            if k=='D17':opts+=[dict(absent=[((2,3),)])]
        count[k]+=1
        seq=list(p.primary(z,F,P))
        for o,(b,flag,price0)in zip(opts,seq[:-1],strict=True):
            assert price0==M-sum(P)+P[j]
            tree(C,F,P,b,cert.pop(0),price0,i=j,**o)
        if k=='D16':
            assert set(F)&{'a2','a3','a4','b2','i2'}and not cert
            continue
        assert seq[-1]==(j,a,v)
        L,K=p.upgrade(F,P,j,a,v)
        W,Y=smallprice(F,P,j,a,v)
        assert all(x<=y for x,y in zip(L,W)),(F,L,W)
        if sum(L)<M:
            (i,h),=cert
            assert i!=j and all(x<=y for x,y in zip(K[i],Y[i]))
            b,flag,target=p.secondary(F,L,j,a,v,K,i)
            assert target==M-sum(L)+L[i]
            tree(C,F,L,b,h,target,i=i,atleast=1/(4*a),mixed=min(v,1/(4*a)),dirs=Y[i])
        else:assert not cert
    assert left==tab('reduce24')and len(left)==871 and not book
    print('second',sorted(count.items()),flush=True)
    statistics(C,1445,14755)
import axis24 as ax,joint24
class Early24(Late):
    def necessary(self,facts,edges,q,z,one,status,ell):
        result=super().necessary(facts,edges,q,z,one,status,ell)
        if not result:return
        x,y,Y,T=result
        s=self.nameof[id(facts)]
        if self.opt.get('tag7')and y<=self.H:return
        if self.opt.get('at')and q:
            if (s,q)not in [(((0,4),),6),(((1,3),),12)]and y<self.H*(1+sqrt(Q(q,24)))**2:return
        return result
    def start(self):
        flag,Y=super().start()
        o=self.opt
        if o.get('jl'):
            for i in range(2,8):
                d=Q(i,4)
                for U in p.spec:
                    h=d+U;g=min(1,h-1)
                    t=1-sqrt(1-h,1) if h<1 else 1-sqrt(Q(1,8),1)if h==1 else (1+h+g-(h-1+g)*o['long'])/2-sqrt(g,1)
                    strengthen(Y,i-1,lower((t-sqrt(U,1)*sqrt(Q('.19'),1))/sqrt(d,1)))
        if o.get('other'):
            for i in range(2,self.n+1):
                j=self.n if self.name[0]=='D'and i==self.n-1 else i
                strengthen(Y,i-1,lower(Q('.809')*sqrt(Q(j,2))*(1-o['long'])/2))
        return flag,Y
def earlytree(C,F,P,b,h,target,i=0,**opt):
    v=Early24(geom(F[i].upper()),F[:i]+F[i+1:],P[:i]+P[i+1:],P[i],C,opt)
    try:v.verify(b,target,h)
    except Exception:print(F,i,target,opt,flush=True);raise
def eplan(F,P):
    if 'X8'in F:
        assert F[:2]==['E8','X8']and sum(P[2:])>=333330000 and P[0]>=172721240
        yield M//2,dict(i=1,atleast=1,mixed=Q(1,2),absent=[((0,3),)])
        return
    r=int(F[0][1:])
    if r==14:
        assert F[1:]==['E8','A1','a1']and P[2]>=71796000
        cap=666660000
        if F[0]=='B14':
            yield cap,{}
            return
        old=0
        for t in [594000000,652000000,cap]:
            o=dict(mode='small')
            if old:o.update(joint=[(d,sqrt(Q(M-old-71796000,M),1))for d in p.spec])
            yield t,o
            old=t
        end=28;step=5
    else:
        assert r==15 and F[1:]==['E8','a1']and P[1]>=172721240
        cap=827278760
        yield 780000000,dict(mode='small')
        yield cap,dict(mode='small',joint=[(d,sqrt(Q('.22'),1))for d in p.spec])
        end=46;step=3
    assert P[0]+end*end*100000>=cap
    for a in range(0,end,step):
        u=Q(a+step,100);l=a*a*100000
        o=dict(long=u,exact=u,at=r==15)
        if r==15 and 9<=a<=18:
            yield 810000000-l,o.copy()
            o.update(jl=True)
        yield cap-l,o
    for a in range(0,end,5):
        yield cap-a*a*100000,dict(long=Q(a+5,100),other=True)
def early():
    C=Counter();book=data('special24');left=[]
    for z,F,P,line in lines('together24'):
        if 'E8'not in F:left.append(line);continue
        for (b,cap),(t,o),h in zip(special24.cases(F,P),eplan(F,P),book.pop('+'.join(F)),strict=True):
            assert cap>=t
            earlytree(C,F,P,b,h,cap,**o)
    assert not book and left==tab('special24')and len(left)==723
    total(C,83,2681)
    C=Counter();book=data('nine24');left=[]
    for z,F,P,line in lines('special24'):
        if z=='all'and 'b5'not in F:left.append(line);continue
        cert=book.pop(z+':'+'+'.join(F))
        if cert==None:left.append(line);continue
        k=next(t for t in F if t.islower())
        if z=='low':
            L=[max(x,p.nine(k,t))if t!=k else x for t,x in zip(F,P)]
            seq=[]
            if sum(L)<M:
                i=next(i for i,t in enumerate(F)if t!=k)
                g,a=(Q(9,20),Q(1,20))if k=='a9'else(Q(1,2),Q(1,8))
                for B in p.nlist(k,F[i]):
                    Y=auditdirs(F[i],k,g,B,Q(2,3),a)
                    seq.append((L,i,dict(short=k,noshort=B is None,dirs=Y)))
        elif k=='b5'and 'H3'in F:
            assert sum(P)-P[F.index(k)]+600000000>M
            seq=[]
        else:seq=list(ordinaryplan(F,P))
        for (b,flag,cap),(W,i,o),h in zip(nine24.parts(z,F,P),seq,cert,strict=True):
            assert cap>=M-sum(W)+W[i]
            b.compat.clear()
            earlytree(C,F,W,b,h,cap,i,**o)
    assert not book and left==tab('nine24')and len(left)==503
    total(C,109,949)
    C=Counter();book=data('pair24');left=[]
    for z,F,P,line in lines('nine24'):
        if 'a2'not in F:left.append(line);continue
        cert=book.pop('+'.join(F))
        if cert==None:left.append(line);continue
        assert pair24.possible7(F,P)
        W=[max(x,p.be(s,J(59,100)))for x,s in zip(pair24.initial(F,P),F)]
        if sum(W)<M:
            b=pair24.apply7(F,W,0)
            earlytree(C,F,W,b,cert.pop('7'),M-sum(W)+W[0],tag7=True,Y=J(59,100))
        L=pair24.iL(F,P);val={}
        if sum(L)<M:
            for i,t in enumerate(F):
                if t in F[:i]or not pair24.take(F,i)or int(t[1:])>10:continue
                V=[M,M]
                for j,(B,(target,h))in enumerate(zip(p.nlist(None,t),cert.pop(t),strict=True)):
                    idx=int(j==p.weak.get(t));V[idx]=min(V[idx],target)
                    if h is None:assert target==L[i];continue
                    Y=auditdirs(t,'a2',Q(1,3),B,Q(3,7),Q(1,3))
                    b=p.icTree(F,L,i,B)
                    earlytree(C,F,L,b,h,target,i,dirs=Y,pair=B is not None)
                val[t]=V
        assert not cert and pair24.tangency(L,F,val,p.jointbound())
    assert not book and left==tab('pair24')and len(left)==387
    total(C,184,352)
if __name__=='__main__':
    second24()
    early()

