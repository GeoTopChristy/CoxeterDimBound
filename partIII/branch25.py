"""Independent exterior supports / proof schedules for the first 747 of 829 rows."""
from branch26 import *
import pair25 as p, reduce25, together25, special25
def lines(k):
    for line in tab(k):
        z,s,P=line.split()
        yield z,s.split('+'),list(map(int,P.split(','))),line
class Audit25(Test26):
    def verify(self,b,amount,proof):
        if 'dirs' not in self.opt or any(s.islower() for s in self.out):
            return super().verify(b,amount,proof)
        assert not b.exception and set(self.out)&{'D12','D17'}
        assert self.opt['atleast']>=Q(1,2)
        normal,Y=self.start()
        assert not normal and min(Y)>=J(1,4)
        S,m,n=probe(self,b,0,self.boxes)
        safe=ra.CheckPairs(b,self,S,self.count)
        self.count.update(walk(self,safe,set(),True,amount,proof,Y,{}))
        self.count.update(trees=1,cases=m,active=n)
    def start(self):
        normal,Y=super().start()
        o=self.opt
        if 'dirs'in o:
            assert len(o['dirs'])==len(Y)
            Y=list(map(max,Y,o['dirs']))
        if 'exact'in o:
            u=o['exact']
            for i in range(2,8):
                d=Q(i,4)
                if d<1:t=price(d)
                elif d==1:t=lower(1-sqrt(Q(1,8),1))
                else:t=lower((d-sqrt(d-1,1)-(d-1)*u)/sqrt(d,1))
                strengthen(Y,i-1,t)
        if o.get('big'):
            assert self.G.name=='D16'
            for i in range(2,17):strengthen(Y,i-1,lower(sqrt(Q(16 if i==15 else i,2))*Q(809,1000)*Q(3,8)))
        return normal,Y
    def necessary(self,facts,edges,q,z,one,status,ell):
        ans=super().necessary(facts,edges,q,z,one,status,ell)
        if not ans:return
        x,y,Y,T=ans
        o=self.opt; H=self.H
        if q and y<o.get('mixed',0)*H:return
        if o.get('noshort')and 10*y<9*H:return
        if o.get('five'):
            if y<H and (not q or 2*x>H or 2*y<H or z<12):return
            if not q and y<2*H and x>H:return
        if 'pair'in o and 4*y<3*H:
            if not q:return
            if not(3*x<=2*H<=3*y or o['pair']and 3*x<=H<=3*y):return
        return ans
def tree(C,F,P,b,proof,target,i=0,**o):
    view=Audit25(geom(F[i].upper()),F[:i]+F[i+1:],P[:i]+P[i+1:],P[i],C,o)
    try:view.verify(b,target,proof)
    except Exception:
        print(F,i,o,target,flush=True)
        raise
def statistics(C,n,m):
    assert C['trees']==n and C['leaves']+C['splits']==m
    print('trees',n,'nodes',m,sorted(C.items()),flush=True)
def twod(s,Y):
    if s[0]in 'IH' or len(Y)==1:return max(Y)**2//M
    w,e,R,k=ra.diagram('X8'if s=='E8'else s)
    return max((Y[i]+Y[j])**2//(2*M+2*lower(sqrt(Q(v*v,R[i][i]*R[j][j]),1))+2)
               for i,row in enumerate(R)for j,v in enumerate(row))
def smallprice(F,P,j,a,v):
    W=P.copy();dirs={}
    for i,s in enumerate(F):
        if i==j:continue
        assert s.isupper()
        D=[Q(1)]*int(s[1:])
        if s[0]not in 'IH'and len(D)>1:
            w,e,R,k=ra.diagram('X8'if s=='E8'else s)
            D=[Q(z*R[l][l],k)for l,z in enumerate(w)]
        Y=[]
        for d in D:
            ideal=1-sqrt(a,1)
            if s[0]not in 'IH':ideal=max(ideal,1-sqrt(1/(d*(2 if a*d<1 else 1)),1))
            Y.append(min(lower(ideal),price(min(v,1/(1+4*a)))))
        dirs[i]=Y
        W[i]=max(W[i],twod(s,Y))
    return W,dirs
def firstpass():
    C=Counter(); book=data('reduce25'); left=[];count=Counter()
    prices={'a10':8,'d10':4,'a11':8,'d11':Q(8,3)}
    for z,F,P,line in lines('start25'):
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
    assert left==tab('reduce25')and len(left)==220 and not book
    print('second',sorted(count.items()),flush=True)
    statistics(C,488,5078)
def specialplan(F,P):
    s=F[0];o=dict(nos=s=='D16')
    if s=='D15':
        assert F[1:]==['E8','A1','a1'] and sum([P[0],333340000,48400000])>=M
        yield 666660000,dict(mode='small')
        yield 666660000,dict(long=Q('.22'))
        return
    assert s in ['D16','B16']and P[1]>=172721240 and F[1:]==['E8','a1']
    top=827278760
    u=25 if s=='D16' else 12
    yield top-100000*u*u,o
    yield 790000000,dict(o,mode='small')
    yield top,dict(o,mode='small',joint=[(d,sqrt(Q('.21'),1))for d in p.spec])
    if s=='B16':
        yield top,dict(long=Q('.12'))
    else:
        a=0
        for b in [16,21,25]:
            yield top-a*a*100000,dict(o,long=Q(b,100),exact=Q(b,100))
            a=b
        yield top,dict(o,long=Q('.25'),big=True)
def specialpass():
    C=Counter();table=data('together25')
    keep=[];marks=table.pop('cases')
    for z,F,P,line in lines('reduce25'):
        label=marks.pop(z+':'+'+'.join(F))
        if label is None:
            keep.append(line)
            continue
        assert z=='low' and 'E8'in F and F[-1]=='a1'
        if label=='pair':
            assert F==['E8','X8','X8','a1']and min(P[1:3])>=333330000
            b=p.choose27(F,P,1)
            b.V=[v for v in b.V if v[3]>=b.H and(v[1]or v[0]!=((0,3),))]
            tree(C,F,P,b,table.pop('X8-tree'),M//2,i=1,atleast=1,mixed=1,absent=[((0,3),)])
        else:assert sum(label)==2 and min(label)>=0
    assert keep==tab('together25')and not marks and len(keep)==159
    assert sum(map(len,table.values()))==726
    statistics(C,1,9)
    C=Counter();table=data('special25');keep=[]
    for z,F,P,line in lines('together25'):
        if 'E8'not in F:
            keep.append(line)
            continue
        cert=table.pop('+'.join(F))
        for (b,amount),(target,o),proof in zip(p.specialbranches(F,P),specialplan(F,P),cert,strict=True):
            assert amount==target
            tree(C,F,P,b,proof,target,**o)
    assert keep==tab('special25')and not table and len(keep)==156
    statistics(C,13,1033)
def auditdirs(s,j,g,B,t,a):
    if not B:return [price(t)]*int(s[1:])
    def digit(x):
        if x==g:return lower(1-sqrt(a,1))
        if x>g:return price(g/x)
        return max(price(t),min(price(x/g),lower(1-sqrt(g,1)+sqrt(x))))
    return list(map(digit,B))
def ninepass():
    C=Counter();table=data('nine25');keep=[]
    for z,F,P,line in lines('special25'):
        if z!='low':
            keep.append(line)
            continue
        cert=table.pop('+'.join(F));k='a9'if 'a9'in F else 'd9'
        W=[max(x,p.nine(k,s)) if s!=k else x for x,s in zip(P,F)]
        if sum(W)>=M:
            assert not cert
            continue
        i=next(i for i,t in enumerate(F)if t!=k);s=F[i]
        for proof,B in zip(cert,p.nlist(k,s),strict=True):
            b=p.ntree(k,F,W,i,B)
            g,a=(Q(9,20),Q(1,20))if k=='a9'else(Q(1,2),Q(1,8))
            Y=auditdirs(s,k,g,B,Q(2,3),a)
            tree(C,F,W,b,proof,M-sum(W)+W[i],i,short=k,noshort=B is None,dirs=Y)
    assert not table and len(keep)==125 and keep==tab('nine25')
    statistics(C,50,642)
def ordinaryplan(F,P):
    j=next(i for i,s in enumerate(F)if s.islower())
    k=F[j]
    if k in ('d9','b5'):
        assert sum(P)-P[j]+600000000>M
        if k=='d9'or 'H4'in F:return
        W=[max(x,pairprice(s,J(1,2)))for x,s in zip(P,F)]
        if sum(W)<M:
            i=F.index('D4')if 'D4'in F else 0
            yield W,i,dict(Y=J(1,2),five=True)
    else:
        assert k=='a9'
        yield P,j,dict(upto=8,absent=[((3,3),),((5,3),)])
        W=[max(x,pairprice(s,J(9,20)))for x,s in zip(P,F)]
        if sum(W)<M:
            i=next(i for i,t in enumerate(F)if t!=k)
            yield W,i,dict(Y=J(9,20),atleast=Q(5,4),mixed=Q(9,20))
def ordpass():
    C=Counter();table=data('ordinary25');keep=[]
    for z,F,P,line in lines('nine25'):
        if z!='ordinary'and 'b5'not in F:
            keep.append(line)
            continue
        cert=table.pop('+'.join(F))
        for (b,flag,amount),(W,i,o),proof in zip(p.ordbranches(F,P),ordinaryplan(F,P),cert,strict=True):
            assert amount>=M-sum(W)+W[i]
            tree(C,F,W,b,proof,amount,i,**o)
    assert keep==tab('ordinary25')and len(keep)==99 and not table
    statistics(C,12,196)
def pairpass():
    C=Counter();table=data('pair25');keep=[]
    for z,F,P,line in lines('ordinary25'):
        if 'a2'not in F or F[0]in ('B23','D23'):
            keep.append(line)
            continue
        cert=table.pop('+'.join(F))
        p.nonideal(F,P)
        W=[max(x,p.ic(s)) if s!='a2' else x for x,s in zip(P,F)]
        if sum(W)>=M:
            assert not cert
            continue
        for i,s in enumerate(F):
            if s in F[:i] or s not in p.targets:continue
            for j,B in enumerate(p.nlist(None,s)):
                if j==p.weak.get(s):continue
                b=p.icTree(F,W,i,B)
                Y=auditdirs(s,None,Q(1,3),B,Q(3,7),Q(1,3))
                tree(C,F,W,b,cert.pop(0),p.targets[s],i,dirs=Y,pair=B is not None)
        assert not cert
        p.sumup(F,W,p.jointbound())
    assert not table and len(keep)==82 and keep==tab('pair25')
    statistics(C,31,109)
if __name__=='__main__':
    firstpass()
    specialpass()
    ninepass()
    ordpass()
    pairpass()

