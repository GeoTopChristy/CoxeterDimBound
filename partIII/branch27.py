"""Check 27-dimensional residual forests and the independent branch schedule."""
from branch28 import *
import reduce27 as first, close27 as second, finish27 as last
def joint(t,f,u):
    assert 0<t<1-f
    a=1-sqrt(1-f-t,1)-sqrt(f,1)*u
    return 0 if a<=0 else lower(a/sqrt(t,1))
class Further(Augmented):
    def __init__(self,G,out,lo,p,C,tag,opt):
        self.case=tag
        self.opt=opt
        mode=opt.get('mode','')
        super().__init__(G,out,lo,M-p,C,mode,opt.get('short',''),opt.get('bounds',None))
        self.eight=self.special
        self.special=False
        if out==['A1']and self.bound:self.single=False
        self.single|=opt.get('single',False)
    def necessary(self,facts,edges,q,z,one,status,ell):
        ans=super().necessary(facts,edges,q,z,one,status,ell)
        if ans is None:return
        x,y,Y,T=ans
        s=self.nameof[id(facts)]
        r=self.n;H=self.H
        o=self.opt
        if self.eight:
            if not q and not valid(sqrt(Q(x,H))/2,sqrt(Q(y,H),1)/2):return
            if q and y<H and q<10 and(q!=6 or 4*x>H):return
        if not q:
            if o.get('no38')and 8*y<=3*H:return
            if o.get('nohalf')and s in (((0,6),),((2,3),)):return
            if o.get('nos')and s in (((r-2,3),),((r-1,3),)):return
            if o.get('one')and y<H:return
            if 'long'in o and y<H:return
            if o.get('label4')and s==((1,4),):return
            if o.get('gap4')and s==((3,4),):return
            if o.get('c4out')and s==((3,3),):return
            if 'c4'in o:
                f,u=o['c4']
                if s==((0,7),(1,4)):return
                if s==((0,7),):strengthen(Y,0,joint(Q(1,2),f,u))
                if s==((0,7),(1,3)):strengthen(Y,0,J(8,9))
                if s==((3,3),) and f==Q(1,5):
                    for i in range(3,7):
                        strengthen(Y,i-1,joint(Q(2*i,min(i,4)**2),f,u))
            if o.get('short372')and s in (((2,3),),((3,3),)):
                k=1+s[0][0]
                for i in range(2,6):
                    t=Q(i*(k-2),min(k,i)**2)
                    if 3*t<2:strengthen(Y,i-1,joint(t,Q(1,3),Q('.372')))
            if o.get('remove10')and s==((9,3),):return
        if self.bound is not None and self.bound[0]==Q(499,1000) and not q and s==((3,3),):
            # The base class uses .285 for the earlier rank. Rebuild all
            # directions without those improvements and add the current ones.
            assert 'c4'in o
            _,_,Y,_=ra.View.necessary(self,facts,edges,q,z,one,status,ell)
            for i in range(3,7):strengthen(Y,i-1,joint(Q(2*i,min(i,4)**2),*o['c4']))
        if o.get('external')==(s,q):return
        if 'mv'in o and q==12 and s==((1,3),):
            assert one and z==12
            v=o['mv'];a=1-v
            for j in range(2,r+1):
                i=r if self.G.name[0]=='D'and j==r-1 else j
                L=Q(q*i,48)
                val=(a*a*L-v*v)/(2*a*sqrt(L,1))
                assert val>0
                strengthen(Y,j-1,lower(val))
        return x,y,Y,T
    def start(self):
        normal,Y=super().start()
        r=self.n;o=self.opt
        if 'long'in o:
            for j in range(2,r+1):
                i=r if self.G.name[0]=='D'and j==r-1 else j
                strengthen(Y,j-1,lower(sqrt(i)*(1-o['long'])/4))
            if self.out==['a1']:strengthen(Y,3,lower(1-sqrt(Q(1,8),1)))
        if 'c4'in o:strengthen(Y,3,joint(Q(1,2),*o['c4']))
        if o.get('spin33'):
            V=min(J(10,13),joint(Q(9,13),Q(1,10),Q('.2')))
            Y=[max(z,V)for z in Y]
        if o.get('i2'):
            for i in range(2,6):strengthen(Y,i-1,joint(Q(i,8),Q(1,3),Q('.362')))
        if 'far'in o:
            for j,z in o['far']:
                L=Q(j,8)
                v=lower((1+L+(1-L)*Q('.07')-z)/(2*sqrt(L,1)))
                strengthen(Y,j-1,v)
                if self.G.name[0]=='D' and j==r:strengthen(Y,r-2,v)
        return normal,Y

def check(F,P,kind,C,b,price0,proof,cap,idx=0,**o):
    assert price0>=cap,(kind,price0,cap)
    view=Further(geom(F[idx].upper()),F[:idx]+F[idx+1:],P[:idx]+P[idx+1:],P[idx],C,kind,o)
    view.verify(b,price0,proof)

def inc(F,V):
    P=[]
    for j,s in enumerate(F):
        out=set(F[:j]+F[j+1:])
        y=V[j]
        small={w for w in out if int(w[1:])<4}
        if not small:
            y=max(y,dict(A2=127010000,B2=127010000,I2=127010000,A3=151520000,H3=145890000,
                         A1=101000000 if any(t.islower()for t in out)else 0).get(s,0))
        if small=={'a1'}:
            y=max(y,dict(A2=127010000,B2=127010000,I2=101000000).get(s,0))
        if s=='A4' and out=={'D17','A6'}:y=max(y,161600000)
        P.append(y)
    w=sum(P);m=F.count('E8');k=F.count('X8')
    if m>=2:w+=sum(310344827-u for s,u in zip(F,P)if s=='E8')
    if k>=2:
        assert 'a2'in F
        w+=min(268640000+(k-1)*333330000,k*332000000)-sum(u for s,u in zip(F,P)if s=='X8')
    return None if w>=M else P

def plan1(F,P,z):
    T,*out=F
    cap=M-sum(P[1:])
    if z=='low' and set(out)&{'a9','d9'}:
        assert len(out)==1
        yield cap,dict(short=out[0])
    elif set(F)&{'a10','d10'}:
        i=next(i for i,s in enumerate(F)if s in ('a10','d10'))
        assert 'A1'in F and sum(P)-P[F.index('A1')]+127010000>=M
        yield M-sum(P)+P[i],dict(idx=i,no38=True)
    elif 'E8'in F:
        if T=='D16':
            assert sum(P[2:])>=130070000 or out==['E8','I2','a1']
            yield cap,dict(nos=True)
        else:
            assert T in ('D17','D18')
            yield cap,dict(mode='small')
            assert sum(P)+160000000>=M
            a=0
            while sum(P)+a*a*100000<M:
                yield cap-a*a*100000,dict(long=Q(a+3,100))
                a+=3
    elif T=='D16':
        if out==['A6','A4','a1']:
            assert sum(P)>=999410000 and sum(P[:2])+161600000>=M
            return
        if out==['D8','I2','a1']:assert sum(P)>=988890000 and sum(P[:2])+127010000>=M
        else:assert set(out)&{'a3','a11','d11'}
        yield cap,dict(nos=True)
    elif (T=='B24'and out==['a3'])or(T=='B25'and out in (['b2'],['i2'])):
        yield 850000000 if T=='B24'else 861100000,{}
        yield cap,dict(mode='no34_regular')
        yield cap,dict(mode='no34_parallel')
    else:yield cap,{}
def step1():
    first.constants()
    C=Counter();kept=[];proof=data('reduce27')
    for z,F,V in first.rows27():
        name='+'.join(F)
        cert=proof.pop(z+':'+name)
        P=inc(F,V)
        assert P==first.inc(F,list(V))
        if cert is None:
            assert P is not None
            kept.append(z+'\t'+name+'\t'+','.join(map(str,P)))
            continue
        if P is None:
            assert cert==[]
            continue
        for (b,flag,cap),p,(need,args) in zip(first.cases27(z,F,P),cert,plan1(F,P,z),strict=True):
            check(F,P,name,C,b,cap,p,need,**args)
    assert not proof and len(kept)==17 and kept==tab('reduce27')
    assert C['trees']==57 and C['leaves']+C['splits']==5079
    print('second',sorted(C.items()),flush=True)
def plan2(F,P):
    T,S,*rest=F
    cap=M-sum(P[1:])
    if T=='D24':
        if S=='A1':
            assert rest==['A1','a1']and sum(P[1:])+55700000>=150000000
            yield 850000000,{}
            yield cap,dict(mode='no34_regular')
            yield cap,dict(mode='no34_parallel')
        elif S in ('A2','B2','I2'):
            assert rest==['a1']and P[1]>=101000000
            yield 859000000,{}
            yield cap,dict(long=Q('.21'))
            yield 869500000,dict(mode='small')
            if S=='I2':yield cap,dict(mode='small',i2=True)
        elif S=='H3':yield 846000000,{}
        elif S=='A3':
            yield 846000000,{}
            yield cap,dict(single=True,label4=True,mv=Q('.315'))
            yield cap,dict(mode='parallel')
        else:
            assert S=='a3'
            yield 885000000,{}
            yield 899000000,dict(mode='no34_regular',nohalf=True,label4=True,external=(((1,3),),12))
    elif T[1:]=='25':
        if S=='A1':
            assert rest==['a1']
            yield 871000000,{}
            for i in [25,21,22,23]:yield cap,dict(mode='ideal'+str(i))
        else:
            assert S in ('a2','b2','i2')and not rest
            yield 861100000,{}
            if T=='B25':
                yield cap,dict(mode='no34_regular',nohalf=True)
                yield cap,dict(mode='no34_parallel')
            else:
                if S=='a2':
                    yield 916000000,dict(mode='no34_regular',nohalf=True)
                    yield cap,dict(mode='no34_regular',nohalf=True,nos=True,external=(((0,4),),8))
                else:yield cap,dict(mode='no34_regular',nohalf=True,nos=True)
    else:
        assert T[1:]=='26'and S=='A1'
        q=sqrt(Q(1,2)),sqrt(Q(1,2),1)
        if T=='D26':
            yield 862000000,{}
            yield 893000000,dict(short372=True,bounds=q)
            yield 876000000,dict(bounds=(Q('.809'),Q('.810')),c4=(Q('.395'),Q('.372')))
        else:yield 890000000,{}
        yield 899000000,dict(mode='short',bounds=q)
        yield 906000000,dict(mode='no34_regular')
        yield 914214000,dict(mode='no34_regular',label4=True,mv=Q('.307'))
        yield 914214000,dict(mode='no34_parallel')

def step2():
    second.scalar27()
    proof=data('close27')
    C=Counter();kept=[]
    for z,F,P in second.rem():
        assert z=='all'
        name='+'.join(F)
        cert=proof.pop(name)
        if cert is None:
            assert F[0]in ('B26','D26')and F[1:]==['a1']
            kept.append(z+'\t'+name+'\t'+','.join(map(str,P)))
            continue
        for (b,cap),p,(need,o)in zip(second.close27(F,P),cert,plan2(F,P),strict=True):
            check(F,P,name,C,b,cap,p,need,**o)
    assert C['trees']==51 and C['leaves']+C['splits']==19539
    assert not proof and kept==tab('close27')and len(kept)==2
    print('third',sorted(C.items()),flush=True)
def plan3(t):
    yield 'base',862000000,{}
    for a in range(23,38,2):
        yield 'long'+str(a),M-max(56600000,a*a*100000),dict(long=Q(a+2,100))
    yield 'small',M,dict(mode='small',far=[(26,Q('.71'))])
    for i in [23,24]:
        yield 'gap'+str(i),M,dict(mode='small',far=[(i,Q(1,2))])
    done=[]
    for j in [22,18,14,10]:
        yield 'left'+str(j),M,dict(mode='small',far=done+[(j,Q(1,4))],remove10=j==10)
        done.append((j,Q(1,2)))
    grid=sorted(set(last.grid+[332,334]+list(range(535,550))))
    assert grid[0]==0 and grid[-1]==708 and Q(708,1000)**2>Q(1,2)
    for l,u in zip(grid,grid[1:]):
        tag='f'+str(l)
        A=Q(l,1000);B=Q(u,1000)
        assert 0<=A<B and (l<500 or A>Q(1,2))
        amount=M-price(A*A/(1+A*A))**2//M
        o=dict(bounds=(A,B),c4out=l>=700)
        if l==499:
            assert u==501
            yield tag+'none',amount,dict(o,c4out=True)
            marks=[236,280,300,318,342,372]
            for p,w in zip(marks,marks[1:]):
                yield tag+'c'+str(w),M-max(55700000,1000*p*p),dict(o,c4=(Q(1,5),Q(w,1000)))
        elif t=='D'and l==332:
            assert u==334
            yield tag+'no',amount,dict(o,nos=True)
            yield tag+'big',960000000,o
            yield tag+'spin',amount,dict(o,spin33=True)
        elif t=='D'and l==539:
            assert u==540
            yield tag,amount,dict(o,gap4=True)
        else:yield tag,amount,o
def step3():
    last.local27()
    proof=data('finish27')
    C=Counter()
    for row in tab('close27'):
        z,name,v=row.split()
        F=name.split('+')
        P=list(map(int,v.split(',')))
        assert z=='all'and F[1:]==['a1'] and P[1]==0
        for (tag,b,cap),(k,need,o)in zip(last.cases(F,P),plan3(F[0][0]),strict=True):
            assert tag==k
            cert=proof.pop(name+'_'+k)
            check(F,P,k,C,b,cap,cert,need,**o)
        print(name,C['trees'],flush=True)
    assert not proof and C['trees']==146 and C['leaves']+C['splits']==21624
    print('last',sorted(C.items()),flush=True)
def thresholds():
    scalars()
    # Pure walls at A11 and D11 and the strict-exception spin tests.
    c5=(3+sqrt(5))/8;C5=(3+sqrt(5,1))/8
    c7=Q('.9009')**2;C7=Q('.902')**2
    for s in ['A11','D11']:
        g=geom(s)
        for i in g.I:
            d=Q(g.D[i]*g.d[i],g.k)
            u=Q(5,4)/d
            assert u<Q(1,4)or Q(1,4)<u<Q(1,2)or Q(1,2)<u<c5 or C5<u<Q(3,4)
            for j in range(i):
                if s=='A11'and i==10 and not j:
                    assert Q(g.D[i]+2*g.C[i][j]+g.D[j],4*g.k)==1 and d/4>Q(1,4)
                else:assert g.D[i]+g.D[j]>5*g.k
    assert Q('.62')*sqrt(12)>1+sqrt(1+Q('.38')**2,1)
    assert (1-Q('.29'))*sqrt(Q(25,3))>1+sqrt(1+Q('.29')**2,1)
    assert J(3,10)**2>84000000*M and 4-3/c7>Q('.30')
    for lo,hi in [((sqrt(5)-1)/4,(sqrt(5,1)-1)/4),(1/(4*(1-c7))-1,1/(4*(1-C7))-1),(Q(1,3),Q(1,3))]:
        assert C5<Q(17,8)*lo<=Q(17,8)*hi<Q(3,4)
    v=Q(3,13)
    assert 1-(v-v**3/6)**2<Q(17,8)/sqrt(5,1)<Q(17,8)/sqrt(5)<(1+Q('.9009'))/2
    assert sqrt(Q(1,3),1)<Q('.58')
    assert Q(2,5)<Q(1,2) and J(2,5)**2>127010000*M
    assert (1-sqrt(Q(3,8),1))**2>Q('.12701')
    assert 3*J(1,3)**2>2*151520000*M and 8*J(1,3)**2>5*161600000*M
    assert Q(1,2)<Q(15,22)<Q(3,4) and Q(15,22)>C5
    assert J(43,44)**2+300010000*M>M*M and J(5,6)**2+587880000*M>M*M
    assert 1-Q('.43')>Q(1,2)and price(1/(1+4*Q('.43')**2))**2>141000000*M
    assert Q('.205')**2>Q('.04') and 2*Q('.205')/(1-Q('.205')**2)<Q('.43')
    assert (Q('.76')**2*Q(25,16)+Q('.24')**2+Q('.071796'))>1
    assert Q('.129')-Q('.071796')<Q('.24')**2
    assert 3*Q('.3178')**2/2+2*(Q('.315')-sqrt(Q(3,4),1)*Q('.3178'))**2>Q('.154')
    for v,r in [(Q('.315'),24),(Q('.307'),26)]:
        assert (1-v)*sqrt(r)>1+sqrt(1+v*v,1)
    assert 1-Q(1,2)/Q('1.6')>sqrt(Q('.115'),1)
    assert Q(1,2)/(sqrt(Q(1,2),1)*(1-sqrt(Q(1,3))))>Q('1.6')
    assert 3*(2*c5-1)/(2*c5)>Q(1,3) and 3*(2*C5-1)/(2*C5)<1
    assert Q('.9')/sqrt(Q('.9')-Q(9,13),1)>1
    assert Q(1,8)+Q(1,5)>Q(1,4)
    assert 2*sqrt(Q(1,5),1)-Q('.93')/5<Q('.71')
    assert Q(1,2)<Q(26,16)-1<sqrt(Q(1,2))and 2/(3+sqrt(5))<Q(7,16)
    for i in [22,18,14,10]:
        L=Q(i,8)
        assert 1-L+(8*L-1)/4>0 and 2+8*(1-L)+(32*L-8)/4==8
        G=geom('D'+str(i))
        assert [j for j in G.I if G.D[j]<=4*G.k]==[0,1]
        assert (G.D[0],G.D[1])==(2*G.k,4*G.k)
    print('angle gaps and inversions checked')
if __name__=='__main__':
    thresholds();step1();step2();step3()

