"""Rank 26. Second check of the disconnected finite cases, all exterior supports."""
from branch27 import *
import reduce26 as r26,blocks26,forest26,lengths26
def pairprice(s,j):
    if s.islower():return 0
    if s[0]in'HI'or s=='A1':return j*j//M
    d,e,R,k=ra.diagram(s)
    c=min(Q(R[i][l]**2,R[i][i]*R[l][l])for i in range(len(R))for l in range(i+1))
    return 2*j*j//(M+lower(sqrt(c,1))+1)

def boostbounds(L,U,V):
    a=L*L/(1+L*L);b=U*U/(1+U*U)
    t=1/(1+4*U*U)
    g=price(t)
    if t>=Q(1,4)and t+a<1:
        g=max(g,lower((1-sqrt(1-t-a,1)-sqrt(b,1)*V)/sqrt(t,1)))
    return a,b,min(g,price(t*(1+U*U)),price(1-b))
class Test26(Further):
    def __init__(self,G,out,lo,p,C,o):
        super().__init__(G,out,lo,p,C,'',o)
        if 'finite'in o:
            self.single=o['finite'][0]>Q(1,2) and o['finite'][1]<Q('.707')
        if 'hold'in o:
            self.fixed=o['hold']
    def verify(self,b,amount,cert):
        if not self.opt.get('super'):return super().verify(b,amount,cert)
        assert not b.exception and self.out==['D17'] and self.opt['Y']==J(1,2)
        # Here only the final tree uses the stronger initial direction
        # bounds and drops small pure walls. Do not assume an exceptional exterior.
        _,Y=self.start()
        S,m,n=ra.probe(self,b,0,self.boxes)
        safe=ra.CheckPairs(b,self,S,self.count)
        self.count.update(ra.walk(self,safe,set(),True,amount,cert,Y,{}))
        self.count.update(trees=1,cases=m,active=n)
    def necessary(self,facts,edges,q,z,one,status,ell):
        tmp=super().necessary(facts,edges,q,z,one,status,ell)
        if not tmp:return
        x,y,Y,T=tmp
        o=self.opt
        s=self.nameof[id(facts)];H=self.H
        if not q:
            if y*o.get('upto',0)<=H and 'upto'in o:return
            if Q(y,H)<o.get('atleast',0):return
            if s in o.get('absent',()):return
        if 'hold'in o:
            tag,e=self.fixed
            if (s,q)!=self.fixed:
                assert self.out==['A1']
                lo,hi=self.outer[q,e]
                a=sqrt(Q(x,H)*Q(e,24))-Q(hi,Z)-Q(self.G.product(s,1,tag),H)
                b=sqrt(Q(y,H)*Q(e,24),1)-Q(lo,Z)-Q(self.G.product(s,0,tag),H)
                if not valid(a,b):
                    self.count['known conflict']+=1
                    return
        if o.get('sphere'):
            if not q and s in [((23,3),(24,3)),((22,4),)]:return
            if q in (0,6)and s in [((i,3),)for i in [20,21,22]]:return
        if o.get('super')and y<H and z<12:return
        if 'finite'in o:
            D,U,V=o['finite']
            l0=D*sqrt(Q(x,H))-sqrt(Q(z,24)*(1+U*U),1)
            u0=U*sqrt(Q(y,H),1)-sqrt(Q(q,24)*(1+D*D))
            if not valid(l0,u0) or (not q and u0<Q(1,2)):
                self.count['parameter conflict']+=1
                return
            if not q:
                _,_,_,l,r,_=facts
                lo,hi,_=boostbounds(D,U,V)
                for i in self.I:
                    p=Q(x*self.D[i],r[i]);w=Q(y*self.D[i],l[i])
                    if w+hi<1:
                        val=1-sqrt(1-lo-p,1)-sqrt(hi,1)*V
                        if val>0:strengthen(Y,i,lower(val/sqrt(w,1)))
                    elif w<1:strengthen(Y,i,price(p))
                if D==Q('.499')and s==((3,3),):
                    for i in range(3,7):strengthen(Y,i-1,joint(Q(2*i,min(i,4)**2),Q(1,5),Q('.42')))
        return x,y,Y,T
    def start(self):
        normal,Y=super().start()
        o=self.opt;G=self.G;r=G.n
        if 'Y'in o:Y=[max(z,o['Y'])for z in Y]
        if 'long'in o and o.get('y4'):strengthen(Y,3,lower(1-sqrt(Q(1,8),1)))
        if 'joint'in o:
            for i in range(1,8):
                l=Q(1,2)if i==1 else Q(i,8)
                for u,c in o['joint']:
                    if l+u<1:strengthen(Y,i-1,joint(l,u,c))
        if 'finite'in o:
            D,U,V=o['finite']
            _,_,g=boostbounds(D,U,V)
            for i in G.I:
                a=1-sqrt(Q(G.k,G.d[i]*G.D[i]),1)
                strengthen(Y,i,min(g,lower(max(a,1-U))))
        if 'hold'in o:
            s,q=self.fixed
            f,e=G.cover[s]
            x,y,L,_=ra.View.necessary(self,f,e,q,q,True,0,0)
            assert x==y==G.H*q//24
            Y=list(map(max,Y,L))
        if 'top'in o:
            j,v=o['top']
            a=1-v
            assert r==25 and not normal
            strengthen(Y,3,lower(1-sqrt(Q(1,8),1)))
            for k in range(2,26):
                i=25 if k==24 and G.name[0]=='D'else k
                l=Q(i,4)
                strengthen(Y,k-1,lower((a*a*l-v*v)/(2*a*sqrt(l,1))))
                if i==j:
                    bound=sqrt(2,1)-a/2 if j==25 else sqrt(Q(1,2),1)
                    strengthen(Y,k-1,lower((1+l+(1-l)*v-bound)/(2*sqrt(l,1))))
        return normal,Y
def prove(F,P,b,cert,C,amount,goal,idx=0,**o):
    assert amount>=goal,(F,o,amount,goal)
    v=Test26(geom(F[idx].upper()),F[:idx]+F[idx+1:],P[:idx]+P[idx+1:],P[idx],C,o)
    v.verify(b,amount,cert)
def reduceplan(z,F,P):
    T,*out=F;cap=M-sum(P[1:])
    if z=='low'and 'E8'not in F:
        assert T in ('D17','B17')and out[0]in ('a9','d9')
        yield cap,dict(short=out[0])
    elif set(F)&{'a10','d10'}:
        j=next(i for i,k in enumerate(F)if k in ('a10','d10'))
        k=F[j]
        yield M-sum(P)+P[j],dict(idx=j,upto=8 if k=='a10'else 4)
        if sum(max(p,pairprice(s,J(2,5)))for p,s in zip(P,F))>=M:return
        i=0 if T=='D16'else 1
        target=M-sum(P)+P[i]
        assert out==[k] or out in (['D8','D8'],['X8','X8'])
        if k=='a10':yield target,dict(idx=i,Y=J(5,11),atleast=Q(11,4))
        else:
            o=dict(idx=i,Y=J(1,2),atleast=1)
            if T=='D16':
                yield target,dict(o,nos=True)
                yield target,dict(o,absent=[((3,3),)])
            else:
                assert P[2]>=300010000
                yield target,dict(o,absent=[((3 if F[i]=='D8'else 0,3),)])
    elif T=='D12':
        assert out[0]=='D12' and sum(P[:2])+171570000>=M
        yield cap,dict(nos=True)
    elif T=='D17'and z=='all':
        yield cap,dict(nos=True)
        yield cap,dict(absent=[((2,3),)])
        if P[0]+sum(max(p,pairprice(s,J(1,2)))for p,s in zip(P[1:],out))<M:
            assert out in (['A9'],['D9'])
            yield M-P[0],dict(idx=1,Y=J(1,2),super=True)
    elif 'E8'in F and T in ('D9','D15','D17'):
        assert F.count('E8')==1 and 'a1'in F
        if T=='D9':assert P[1]+P[2]+M//2>M
        if T=='D15':yield cap,dict(mode='small')
        if T=='D17':
            yield 785000000,dict(mode='small')
            e=geom('X8')
            l=[Q(e.D[i]*e.k,e.C[i][6]**2)for i in e.I]
            assert list(r26.spec)==l
            yield cap,dict(mode='small',joint=[(v,sqrt(Q('.215'),1))for v in l])
        assert sum(P)+42**2*100000>=M
        for a in range(0,42,3):
            if sum(P)+a*a*100000>=M:break
            yield cap-a*a*100000,dict(long=Q(a+3,100))
    elif T=='D16':
        if 'a1'not in out:
            assert set(out)&{'a3','a2','b2','i2','a9','d9'}
            if 'a9'in out:assert 'A1'in out and sum(P[:2])+127010000>=M
            yield cap,dict(nos=True)
        elif 'E8'in out:
            assert out==['E8','A1','a1']
            yield 739000000,dict(nos=True)
        else:
            yield cap,dict(nos=True)
            assert sum(P)>=959000000
            if out!=['D8','A1','a1']:
                yield cap,dict(mode='small')
                yield cap,dict(long=Q(1,4))
    else:raise ValueError(F)
def stage1():
    C=Counter();proof=data('reduce26');keep=[]
    r26.quick()
    for z,F,P in r26.rows26():
        k='+'.join(F)
        cert=proof.pop(z+':'+k)
        if cert is None:
            keep.append(z+'\t'+k+'\t'+','.join(map(str,P)))
            continue
        for (b,flag,amount),p,(goal,o)in zip(r26.branch26(z,F,P),cert,reduceplan(z,F,P),strict=True):
            prove(F,P,b,p,C,amount,goal,**o)
    assert not proof and keep==tab('reduce26')and len(keep)==36
    assert C['trees']==165 and C['leaves']+C['splits']==2873
    print('second',sorted(C.items()),flush=True)
def ordinary(F,P):
    T,S,*extra=F
    if T=='D22':
        assert S in ('A2','B2','I2') and extra==['A1','a1']and P[1]>=95000000
        yield 819000000,{}
    elif T[1:]=='23'and extra:
        if S=='A1':
            assert extra==['A1','a1']
            yield 836000000,{}
        else:
            assert extra==['a1']and P[1]>=101000000
            yield 869000000,{}
            if S=='I2':yield 899000000,dict(mode='small',joint=[(Q(1,3),Q('.362'))])
    elif T=='D24'and S in ('A1','A2','B2','I2'):
        assert extra==(['A1'] if S=='A1'else [])
        yield 846000000,{}
    else:
        assert not extra and ((S=='a3' and T[1:]=='23')or(S in ('a2','b2','i2')and T[1:]=='24'))
        o=dict(mode='no34_regular',label4=True,nohalf=True)
        if T[0]=='D':
            yield 885000000,o.copy()
            o['nos']=True
        if S=='a2':
            yield 916000000,o.copy()
            o['external']=(((0,4),),8)
        yield M-P[1],o
def stage2():
    # The ten small cases depend on the geometric joint steps in blocks26.
    blocks26.certify()
    C=Counter()
    book=data('blocks26');used=0
    for z,F,P in blocks26.inputs():
        if max(int(s[1:])for s in F)>8:continue
        cert=book.pop(z+':'+'+'.join(F))
        if not cert:continue
        assert F==['D8','X8','X8','a2']and P[1]==P[2]==268640000
        P[2]=333330000
        b=r26.choose27(F,P,0)
        prove(F,P,b,cert,C,M-sum(P[1:]),M-sum(P[1:]))
        used+=1
    assert not book and used==1 and C['leaves']+C['splits']==5
    print('small',sorted(C.items()))
    # Unit inverse Gram for B2. m_min=1+1/sqrt(2), both beta=1/2.
    d,_,R,k=ra.diagram('B2')
    assert all(d[i]*R[i][i]==2*k for i in (0,1))and R[0][1]**2*d[0]*d[1]==2*k*k
    assert Q(3,2)<1+sqrt(Q(1,2))<1+sqrt(Q(1,2),1)<Q(15,8)
    assert Q(15,16)<1 and sqrt(Q(1,2))/(sqrt(Q(1,2),1)+Q(3,4))>Q(7,15)
    assert J(7,15)**2>154000000*M
    forest26.rank2verify();forest26.extverify()
    C=Counter();remain=[];proof=data('forest26')
    for F,P in forest26.tailrows26():
        name='+'.join(F)
        cert=proof.pop(name)
        if cert is None:
            remain.append('all\t'+name+'\t'+','.join(map(str,P)))
            continue
        for (b,amount),p,(goal,o)in zip(forest26.forest26(F,P),cert,ordinary(F,P),strict=True):
            prove(F,P,b,p,C,amount,goal,**o)
    assert not proof and len(remain)==6 and remain==tab('forest26')
    assert C['trees']==28 and C['leaves']+C['splits']==13570
    print('large',sorted(C.items()),flush=True)
def params(F,P):
    T,*out=F
    r=int(T[1:])
    if r==24:
        assert out==['A1','a1']and P[1]>=71796000
        yield 'base',855000000,{}
        yield 'long',M-P[1],dict(long=Q('.28'),y4=True)
        return
    assert r==25
    if out==['A1']:
        yield 'base',878000000,{}
        yield 'root',914214000,dict(hold=(((0,4),),6))
        assert (1-sqrt(Q(1,2),1))>Q('.292')
        for a,b in [(292,310),(310,325),(325,350)]:
            for j in ([25,21,22,23,17]if T=='D25'else [25,21,22,23]):
                yield f'j{j}_{a}',M-max(85786000,a*a*1000),dict(hold=(((1,3),),12),top=(j,Q(b,1000)),sphere=j==17)
        X=[707,708,720,740,760,780,800]
        lim=350
    else:
        assert out==['a1']
        yield 'base',898000000,{}
        lo=[0,24,26,28,30,31,32]
        for a,b in zip(lo,lo[1:]):
            yield f'long{a}',M-a*a*100000,dict(long=Q(b,100))
        X=sorted(set(last.grid+[332,334,340,342,343,345,385,390,395,400,405,553,556,558,565,575,580,585,594,595,600,605,615,620,705,707]+list(range(535,550))))
        assert X[0]==0 and X[-1]==708
        lim=320
    for a,b in zip(X,X[1:]):
        assert a<b
        D,U=Q(a,1000),Q(b,1000)
        floor=price(D*D/(1+D*D))**2//M
        piv=[0,lim]
        if lim==320 and a in [342,380,385,390,395,400,405,499,550,553,556,558,565,575,580,585,590,594,595,600,605,610,615,620,622,642,660,680,700,705,707]:
            piv=[0,170,180,185,200,210,230,245,260,275,290,305,320]
        assert piv[0]==0 and piv[-1]==lim
        for l,v in zip(piv,piv[1:]):
            assert l<v
            if v*v*1000<floor:continue
            goal=M-max(floor,l*l*1000)
            opt=dict(finite=(D,U,Q(v,1000)))
            if T=='D25'and a==594:
                assert b==595
                yield f'f{a}n{l}',goal,dict(opt,nos=True)
                yield f'f{a}s{l}',goal,dict(opt,absent=[((0,7),)])
            else:yield f'f{a}_{l}',goal,opt
def stage3(which=None):
    lengths26.bounds26()
    for r,a in [(24,Q('.28')),(25,Q('.32'))]:
        z=r*(3+sqrt(5))/64
        assert a*a+(1-a)**2*z>1 and (1-a)*z>a
    assert Q(17,8)*Q('.595')**2<Q('.9009')**2
    assert Q('.707')**2<Q(1,2)<Q('.708')**2
    proof=data('lengths26');C=Counter()
    for F,P in forest26.tailrows26('forest26'):
        name='+'.join(F)
        if which and which!=name:continue
        count=0
        for (tag,b,value),(k,need,o)in zip(lengths26.lengths26(F,P),params(F,P),strict=True):
            assert tag==k,(tag,k)
            prove(F,P,b,proof.pop(name+'_'+tag),C,value,need,**o)
            count+=1
        print(name,count,flush=True)
    if which:return
    assert not proof and C['trees']==443 and C['leaves']+C['splits']==52465
    print('rays',sorted(C.items()),flush=True)
if __name__=='__main__':
    stage1();stage2();stage3()

