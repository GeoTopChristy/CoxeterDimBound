"""Audit 22/23: twins -> force -> pair. Use actual exterior supports throughout."""
from refinecheck23 import *
import forcelow as f,pairlow as u,forestfeed
@lru_cache(None)
def fastgeom(s):return memoized(Geometry(s))
class Low(ra.View):
    def necessary(self,facts,edges,q,z,one,status,ell):
        ans=super().necessary(facts,edges,q,z,one,status,ell)
        if not ans:return
        x,y,Y,T=ans;H=self.H
        k=self.nameof[id(facts)];o=self.opt
        if not q:
            if o.get('nos')and k in [((self.n-1,3),),((self.n-2,3),)]:return
            if o.get('no3')and k==((2,3),):return
            if y<=o.get('upto',0)*H:return
            if o.get('twenty')and k==((0,7),):
                assert y<=H
                strengthen(Y,1,690000000)
        if (k,q)in o.get('skip',()):
            assert q==z
            return
        if 'threshold'in o and y<o['threshold'][int(q>0)]*H:return
        if o.get('seven') and y<=H:return
        if 'ideal'in o and 4*y<3*H:
            if not q:return
            if not(3*x<=2*H<=3*y or o['ideal']and 3*x<=H<=3*y):return
        return x,y,Y,T
def prove(C,F,P,i,b,v,h,**o):
    s,st,actual,out,lo,ell=exterior(F,P,i)
    if o.get('plain'):st=int(bool(ell))*2
    G=fastgeom(s)
    view=Low(G,out,lo,M-P[i],'all',C)
    view.opt=o
    Y=G.base[:]
    if not o.get('plain'):
        Y=list(map(max,Y,sat(s,st,actual,M-sum(lo))))
    if 'dirs'in o:
        if not st:st=1
        Y=list(map(max,Y,o['dirs']))
    if st:Y=[max(y,J(1,4))for y in Y]
    try:
        assert b.exception==bool(ell)
        S,m,n=probe(view,b,st,view.boxes,ell)
        safe=ra.CheckPairs(b,view,S,C)
        C.update(walk(view,safe,set(),bool(st),v,h,Y,{}))
        C.update(trees=1,cases=m,active=n)
    except Exception:
        print(F,P,i,v,o,file=sys.stderr,flush=True)
        raise
def twins(n):
    C=Counter();N=str(n);book=data('twins'+N);left=[]
    for z,F,P,line in lines('together'+N):
        if z!='all' or F[0]not in ['D12','D16','D17','D20']:left.append(line);continue
        cert=book.pop('+'.join(F))
        if cert is None:left.append(line);continue
        r=int(F[0][1:]);cap=M-sum(P[1:]);cuts=[]
        assert F.count(F[0])==1
        for j,m,q in {12:[(2,3,12),(2,4,0),(1,4,6)],16:[(4,3,0),(2,3,6)],17:[(3,3,0),(6,3,0)],20:[(4,3,12),(4,4,0)]}[r]:
            if j25.sets[r,j][3]<cap:continue
            if q==12 and any(x<=12<y for x,y,h,k in a.outer24(tuple(sorted(s.upper()for s in F[1:])))):continue
            cuts.append((((j-1,m),),q))
        for (b,flag,t),h,o in zip(joint24.cases24(F,P),cert,[dict(nos=True),dict(skip=cuts,twenty=r==20)],strict=True):
            assert t==cap
            prove(C,F,P,0,b,t,h,**o)
    assert not book and left==tab('twins'+N)and len(left)=={22:1597,23:490}[n]
    print(n,'twins',len(left))
    total(C,*{22:(570,10678),23:(650,11240)}[n])
def force(n):
    C=Counter();N=str(n);book=data('force'+N);left=[];cnt=Counter()
    for z,F,P,line in lines('twins'+N):
        cert=book.pop(z+':'+'+'.join(F))
        if cert is None:left.append(line);continue
        pos,(primary,extra)=cert
        j,mode,lim=list(f.planlow(z,F))[pos]
        k=F[j];rank=int(k[1:]);cnt[mode]+=1
        assert 'E8'not in F and 0<lim<=Q(1,2)
        v=Q(rank,2*rank+2)if k[0].upper()=='A'else Q(1,2)
        if mode=='16':
            assert k=='D16' and set(F)&{'a2','a3','a4','b2','i2'}
            opt=[dict(nos=True)]
        elif mode=='17':
            assert k=='D17'and lim==Q(1,4)
            opt=[dict(nos=True),dict(no3=True)]
        elif mode=='low':
            assert z=='low'and k in ('a9','d9')and lim==Q(1,8)
            opt=[]
        else:
            assert mode=='pure'or(mode=='ordinary'and z=='ordinary'and k in ('a9','d9')and lim==Q(1,8))
            opt=[dict(upto=lim)]
        for h,o in zip(primary,opt,strict=True):
            b,flag,cap=r.select(F,P,z,j,0)
            if 'nos'in o:b=f.nos(b)
            elif 'no3'in o:b=f.no17(b)
            else:b.V=[w for w in b.V if w[1] or w[3]>lim*b.H]
            prove(C,F,P,j,b,cap,h,**o)
        if mode in ('16','ordinary'):assert not extra;continue
        L,K=f.upgrade(F,P,j,lim,v)
        W,Y=smallprice(F,P,j,lim,v)
        assert all(x<=y for x,y in zip(L,W,strict=True)),(F,L,W)
        for i,t,h in extra:
            assert sum(L)<M and i!=j and L[i]<t<=M-sum(L)+L[i]
            assert all(x<=y for x,y in zip(K[i],Y[i],strict=True))
            b=f.choose27(F,L,i)
            b.normal=list(map(max,b.normal,K[i]))
            b.V=[w for w in b.V if (w[1]and w[3]>=min(v,1/(4*lim))*b.H)or w[3]>=b.H/(4*lim)]
            s,st,O=a.params24(F,i)
            b.normal=list(map(max,b.normal,a.directions(s,st,O,M-sum(L)+L[i])))
            prove(C,F,L,i,b,t,h,dirs=Y[i],threshold=(1/(4*lim),min(v,1/(4*lim))))
            L[i]=t
        assert sum(L)>=M
    assert not book and left==tab('force'+N)and len(left)=={22:1078,23:277}[n]
    print(n,'force',len(left),sorted(cnt.items()))
    total(C,*{22:(707,8009),23:(288,4780)}[n])
def strength(s,Y):
    if s=='A1':return Y[0]**2//M
    G,_=forestfeed.vectors(s)
    return max((Y[i]+Y[j])**2//(2*M+2*lower(sqrt(v,1))+2) for i,row in enumerate(G)for j,v in enumerate(row))
def idealprice(s):
    if s=='a2':return 0
    if s[0]=='H':return M
    g,B=forestfeed.vectors(s)
    vals=[pairprice(s,J(3,7))]
    for b in B:
        Y=auditdirs(s,None,Q(1,3),b,Q(3,7),Q(1,3))
        vals.append(strength(s,Y))
    return min(vals)
def jointpairs(F,L,V):
    pos=[i for i,t in enumerate(F)if t in ('E7','A7','X8')]
    for bits in product((0,1),repeat=len(pos)):
        chosen={i for i,b in zip(pos,bits)if b}
        W=[max(x,V.get(s,[0,0])[int(i in chosen)])for i,(s,x)in enumerate(zip(F,L,strict=True))]
        bound=sum(W)
        for i in chosen:
            if F[i]=='A7':continue
            for j in chosen-{i}:
                den=27 if F[j]=='A7'else 48
                bound=max(bound,sum(W)-W[i]-W[j]+lower((1-sqrt(Q(1,den),1))**2))
        assert bound>=M,(F,L,V,bits,bound)
def pair(n):
    C=Counter();N=str(n);book=data('pair'+N);left=[]
    assert p.weak=={'X8':1,'E7':1,'A7':3}
    for s,j,k,d in [('X8',4,48,Q(1,2)),('X8',5,27,Q(4,9)),('E7',2,48,Q(1,2)),('E7',1,27,Q(4,9)),('A7',2,None,Q(5,9))]:
        B=p.nlist(None,s)[p.weak[s]]
        assert max(B)==1 and d*3*B[j]==1
        w,_,R,c=ra.diagram(s)
        if k:assert w[j]*R[j][j]==k*d*c
    for z,F,P,line in lines('force'+N):
        if 'a2'not in F:left.append(line);continue
        cert=book.pop('+'.join(F))
        if cert is None:left.append(line);continue
        assert F.count('a2')==1 and 'E8'not in F and all(s=='a2'or s.isupper()for s in F)
        G=[max(x,333330000)if s=='X8'else x for s,x in zip(F,P)]
        assert sum(G)-G[F.index('a2')]+max(G[F.index('a2')],150000000)>=M
        W=[max(x,p.be(s,p.J2(59,100)))for s,x in zip(F,G)]
        assert all(w<=max(x,pairprice(s,J(59,100)))for s,x,w in zip(F,G,W))
        if sum(W)<M:
            assert u.take(F,0)
            b=u.apply7(F,W,0)
            prove(C,F,W,0,b,M-sum(W)+W[0],cert.pop('7'),plain=True,seven=True,dirs=[J(59,100)]*b.r)
        L=u.iL(F,P);V={}
        assert all(x<=max(w,idealprice(s))for s,w,x in zip(F,P,L)),(F,L,P)
        for t,cases in cert.items():
            i=F.index(t)
            assert t!='a2'and all(w==L[i]for s,w in zip(F,L)if s==t)
            _,S=forestfeed.vectors(t)
            assert sorted(map(tuple,p.nlist(None,t)[1:]))==sorted(map(tuple,S))
            vals=[M,M]
            for j,(B,(v,h))in enumerate(zip(p.nlist(None,t),cases,strict=True)):
                if h is None:assert v==L[i]
                else:
                    assert L[i]<v<=M
                    b=p.icTree(F,L,i,B)
                    Y=auditdirs(t,None,Q(1,3),B,Q(3,7),Q(1,3))
                    prove(C,F,L,i,b,v,h,plain=True,ideal=B is not None,dirs=Y)
                k=int(j==p.weak.get(t))
                vals[k]=min(v,vals[k])
            V[t]=vals
        jointpairs(F,L,V)
    assert not book and left==tab('pair'+N)and len(left)=={22:970,23:235}[n]
    print(n,'pair',len(left))
    total(C,*{22:(230,500),23:(120,270)}[n])
def run():
    r.configure()
    _,full,tag=initial()
    assert a.priced<=tag and all(full[s][0]<full[s][1]for s in a.priced)
    j25.check20()
    for k in j25.sets:j25.bound(*k)
    for n in (23,22):
        twins(n);force(n);pair(n)
if __name__=='__main__':run()
