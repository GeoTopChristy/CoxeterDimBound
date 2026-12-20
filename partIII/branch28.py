"""Second calculation for the actual rank-28 exterior diagrams and all tails."""
from startaudit import *
from forestgeom import Z,root,angles
import low28,part28,tail28,end28
from fractions import Fraction
if not __debug__:raise RuntimeError('enable assertions')
ra.verify_outside=lru_cache(None)(outside)
@lru_cache(None)
def geom(name):return Geometry(name)
def sqrt(q,up=0):
    q=Q(q)
    return Q(root(q.numerator*Z**2,q.denominator)[up],Z)
def lower(q):return int(q*M)
def price(q):
    q=Q(q)
    return J(q.numerator,q.denominator)
def valid(a,b):
    return b>=0 and (a<=0 or b>=1 or any(2*b*Z>=l and 2*a*Z<=u for l,u in angles(1).values()))
def strengthen(Y,i,x):
    Y[i]=max(Y[i],x)
def fits_short(k,q,z,x,y,H):
    if not q:return y>=(5 if k=='a9'else 2)*H
    if y>=2*H:return True
    for u,v in ([(9,9),(18,18),(16,36)]if k=='a9'else [(10,10)]):
        if 20*x<=v*H<=20*y and (20*q<=24*u<=20*z or 20*z>=24*(u+5)):return True
    return False
class Augmented(ra.View):
    def __init__(self,G,out,lo,limit,C,mode='',short='',bounds=None,parallel=False):
        super().__init__(G,out,lo,limit,'all',C)
        self.tag=mode
        self.short=short
        self.bound=bounds
        self.strip='no34'in mode
        self.force=mode.startswith(('ideal','small'))
        self.para=parallel or mode.endswith('parallel')
        self.single=mode.endswith('regular') or bounds is not None and bounds[0]>Q(1,2) and mode!='short'
        self.special='E8'in out
        self.out=out
    def necessary(self,facts,edges,q,z,one,status,ell):
        line=super().necessary(facts,edges,q,z,one,status,ell)
        if line is None:return
        x,y,Y,T=line
        s=self.nameof[id(facts)]
        H=self.H
        h,g=Q(x,H),Q(y,H)
        if self.short and not fits_short(self.short,q,z,x,y,H):return
        if self.special:
            if not q and not valid(sqrt(h)/2,sqrt(g,1)/2):return
            if q and q<10 and y<H:
                assert q==6
                if 4*x>H:return
        if self.tag=='long'and not q and y<H:return
        if self.force:
            if not q and y<H:return
            if not(s==((1,3),)and q==6):
                # Pair with (p-f)/2-omega_2/2, at q=1/4.
                key=((1,3),)
                l,u=self.outer[q,6]
                a=sqrt(h)/2-Q(u,Z)-Q(self.G.product(s,1,key),H)
                b=sqrt(g,1)/2-Q(l,Z)-Q(self.G.product(s,0,key),H)
                if not valid(a,b):
                    self.count['forced conflict']+=1
                    return
        if self.strip and not q and s in (((2,3),),((3,3),)):return
        if self.para and not q and s==((3,4),):return
        if self.single and not q and s==((0,7),):
            strengthen(Y,0,J(31,81))
            strengthen(Y,1,J(62,81))
        if self.bound is not None:
            a,b=self.bound
            assert self.out in (['A1'],['a1'])
            lo=a*sqrt(h)-sqrt(Q(z,24)*(1+b*b),1)
            hi=b*sqrt(g,1)-sqrt(Q(q,24)*(1+a*a))
            if not valid(lo,hi)or(not q and hi<Q(1,2)):
                self.count['interval conflict']+=1
                return
            if not q and (self.tag=='short'and s in (((2,3),),((3,3),))or a==Q(499,1000)and s==((3,3),)):
                k=s[0][0]+1
                if self.tag=='short':
                    d=Q(1,3);c=Q('.332');positions=range(2,6)
                else:
                    d=Q(1,5);c=Q('.285');positions=range(3,7)
                for j in positions:
                    t=Q((k-2)*j,min(k,j)**2)
                    if t+d>=1:continue
                    num=1-sqrt(1-t-d,1)-sqrt(d,1)*c
                    assert num>0
                    strengthen(Y,j-1,lower(num/sqrt(t,1)))
        return x,y,Y,T
    def start(self):
        normal=any(s.islower()for s in self.out)
        G=self.G
        r=G.n
        A=G.base[:] if not normal else [J(1,4)]*r
        if self.short:
            assert normal
            A=[J(9,20)if self.short=='a9'and Q(G.D[i]*G.d[i],G.k)in(4,2,Q(4,3))else J(1,2)for i in G.I]
        def index(i):return r if G.name[0]=='D' and i==r-1 else i
        if self.force:
            assert normal
            f,e=G.cover[((1,3),)]
            a=ra.View.necessary(self,f,e,6,6,True,2,6)
            assert a is not None
            x,y,Y,_=a
            assert x*4==y*4==G.H
            A=list(map(max,A,Y))
            for i in range(2,r+1):
                p=index(i)
                assert 8*G.D[i-1]*G.k==p*G.C[i-1][1]**2
                strengthen(A,i-1,lower(sqrt(Q(p,8))*Q(93,200)))
            strengthen(A,7,750000000)
            if self.tag.startswith('ideal'):
                j=int(self.tag[5:])
                assert j in (r,r-4,r-3,r-2)
                L=Q(j,8);v=Q(7,100)
                cap=1-(1-v)/4 if j==r else Q(1,2)
                u=lower((1+L+(1-L)*v-cap)/(2*sqrt(L,1)))
                for i in range(2,r+1):
                    if index(i)==j:strengthen(A,i-1,u)
        if self.tag=='long' or self.tag.startswith('large'):
            start=1 if self.tag=='long'else 2
            y=Q(285,1000) if start==1 else Q(int(self.tag[5:])+2,100)
            for i in range(start,r+1):strengthen(A,i-1,lower(sqrt(index(i))*(1-y)/4))
            if start==1:strengthen(A,3,lower(1-sqrt(Q(1,8),1)))
        if self.para:
            strengthen(A,0,J(1,2));strengthen(A,1,M//2)
        if self.bound and self.tag!='short':
            a,b=self.bound
            u=min(lower(1-b),price(1/(1+4*b*b)))
            A=[max(x,u)for x in A]
        return normal,A
    def verify(self,b,target,proof):
        normal,Y=self.start()
        assert b.exception==normal
        S,m,n=probe(self,b,2 if normal else 0,self.boxes,6 if normal else 0)
        safe=ra.CheckPairs(b,self,S,self.count)
        self.count.update(walk(self,safe,set(),normal,target,proof,Y,{}))
        self.count.update(trees=1,cases=m,active=n)
def scalars():
    # Check the angle gaps, the switch at 1/2 and all thresholds separately.
    rt=lambda a:sqrt(a,1)
    c5=(3+sqrt(5))/8
    C5=(3+rt(5))/8
    c7=Q(9009,10000)**2
    C7=Q(902,1000)**2
    assert 8*Q('.902')**3-4*Q('.902')**2-4*Q('.902')+1>0
    c8=(2+sqrt(2))/4
    c12=(2+rt(3))/4
    assert c12<Q(15,16)<(1-Q(5,169))**2
    assert Q(1,2)<Q(5,8)<c5 and C7<Q(5,6)<c8
    assert Q(3,4)<Q(4,5)<c7 and Q(1,2)<Q(2,3)<Q(3,4)and C5<Q(2,3)
    # Norm of the two ends at beta=1/2, cos(pi/k) in A2 and A3.
    def pair(a,b,r):return Q(2*r,r+1)*(a*a+b*b)+Q(4,r+1)*a*b
    assert Q(5,4)<pair(Q(1,2),sqrt(Q(1,2)),2)<Q(3,2)
    assert Q(5,4)<pair(Q(1,2),sqrt(Q(1,2)),3)
    assert pair(Q(1,2),sqrt(c5),2)>1+C5
    assert 1/(2-2*sqrt(Q(1,2)))>1+C5
    assert Q('.62')*sqrt(Q(25,2))>1+rt(1+Q('.38')**2)
    assert J(19,50)**2>118180000*M and J(3,7)**2>138900000*M
    assert J(4,9)**2>145890000*M and (1-rt(Q(3,8)))**2>Q('.11818')
    assert (1-rt(Q(1,2)))**2>Q('.085786')
    assert 3*J(1,3)**2>2*151520000*M and 2*J(1,3)**2>2*101000000*M
    assert J(1,5)**2>55700000*M and Q('.095')+Q('.0557')>Q('.15')
    assert Q(1,2)<Q(5,8)<c5 and c5/(c5+Q(3,4))>Q(3,7)
    assert c5/(1+c5)>Q('.39') and J(39,100)**2>115000000*M
    assert Q(1,2)<Q(2,3)<Q(3,4) and Q(5,6)>C7
    assert rt(Q(1,2))<Q(3,4)<sqrt(c5)
    assert 0<sqrt(3)-rt(2) and rt(3)-sqrt(2)<Q(1,2)
    assert Q('.375')**2>Q('.14') and Q('.14')-Q('.101')<Q('.198')**2
    assert 2*Q('.198')/(1-Q('.198')**2)<Q(1,2)
    assert min(J(1,2)**2,J(7,16)**2,J(3,7)**2+J(1,4)**2)>140000000*M
    assert Q('1.5')-rt(Q(7,12))>Q('.5')
    assert Q('.14')-Q('.071796')<Q('.262')**2
    v=Q('.262')
    assert (1-v)**2*Q(26,16)+v*v+Q('.071796')>1 and (1-v)*Q(26,16)>v
    v=Q('.285')
    assert v*v>Q('.081') and 2*v/(1-v*v)<Q('.622')
    assert Q(1,2)/(1-v)<sqrt(Q(1,2)) and Q(11,43)**2>Q('.0654')
    assert Q('.64644')<1-rt(Q(1,8))
    assert Q('.11')<Q('.332')**2 and (6*rt(2)-8)/7<Q('.07')
    for n in (26,27,28):
        q=Q(n,16)-1
        assert Q(1,2)<q<sqrt(Q(1,2))or rt(Q(1,2))<q<sqrt(c5)
    assert Q(1,2)<1-Q(93,400) and rt(Q(1,2))<1-Q(93,400)
def tab(k):return (base/(k+'.tsv')).read_text().splitlines()[1:]
def run(npart=0):
    scalars()
    ds,_,_=initial()
    A=list(low28.redB(ds))
    low={'+'.join(F):(list(F),list(P),z) for F,P,z in A if z=='low'}
    rest={'+'.join(F):(list(F),list(P),z) for F,P,z in A if z!='low'}
    assert len(low)+len(rest)==len(A)==387 and len(low)==64
    assert len(set(low)&set(rest))==3
    rows=low
    def check(name,b,target,proof,C,mode='',i=0,short='',bounds=None):
        F,P,z=rows[name]
        out=F[:i]+F[i+1:]
        lo=P[:i]+P[i+1:]
        G=geom(F[i].upper())
        assert G.n==b.r and (mode!='short'or G.n==27)
        if short and F[i] in ('B19','D19'):
            assert out==[short] and lo[0]>=172720000
            lo=[172720000]
            w=(760000000 if F[i]=='B19'else 715910000)
            assert w<=P[i]
        else:w=P[i]
        view=Augmented(G,out,lo,M-w,C,mode,short,bounds)
        view.verify(b,target,proof)
    if npart in (0,1):
        proof=data('low28')
        C=Counter();tested=set()
        for key,b,target in low28.items(ds):
            name,_,mode=key.partition('_')
            F,P,z=rows[name]
            assert z=='low'
            tested.add(name)
            cert=proof.pop(key)
            cap=M-sum(P[1:])
            if 'E8'in F:
                assert F in (['D18','E8','A1','a1'],['D19','E8','a1'],['B19','E8','a1'])
                assert target==cap-(int(mode[5:])**2*100000 if mode.startswith('large')else 0)
                check(name,b,target,cert,C,mode)
            else:
                k='a9'if 'a9'in F else 'd9'
                i=next(l for l,t in enumerate(F)if t!=k)
                assert k in F and target==M-sum(P)+P[i] and F[i].isupper()
                if F[i]in ('B19','D19'):check(name,b,target,cert,C,i=i,short=k)
                elif F[i]=='A19':
                    G=geom(F[i])
                    boxes=[(q,z,0<q<12)for q,z in ((0,0),(6,6),(8,8),(9,10),(10,12),(12,16),(16,20),(20,24))]
                    S,m,n=probe(G,b,2,boxes,10,lambda s,q,z,x,y:not fits_short(k,q,z,x,y,G.H))
                    Y=[J(9,20)if k=='a9'and Q(G.D[j]*G.d[j],G.k)in(4,2,Q(4,3))else J(1,2)for j in G.I]
                    C.update(walk(G,b,S,True,target,cert,Y,{}))
                    C.update(trees=1,cases=m,active=n,short=1)
                else:check_alt(geom(F[i]),b,k,target,cert,C)
        assert len(tested)==64 and not proof
        assert [z+'\t'+s+'\t'+','.join(map(str,P))for s,(F,P,z)in rest.items()]==tab('finite28')
        print('short and E8',sorted(C.items()),flush=True)
    rows=rest
    if npart in (0,2):
        proof=data('part28')
        C=Counter();remain=[];seen=set()
        for name,b,target in part28.direct(ds):
            F,P,z=rows[name]
            assert target==M-sum(P[1:])and z!='low'
            seen.add(name)
            cert=proof.pop(name)
            if cert is None:remain.append(name)
            else:check(name,b,target,cert,C)
        special=[(F,P)for name,(F,P,z)in rows.items()if z!='low'and name not in seen]
        assert len(special)==3
        for F,P in special:
            assert F[:3]==['X8']*3 and F[3]in ('A2','B2','I2')and F[4]=='a2'
            assert min(P[:3])>=268640000 and sum(P[3:])>=166796000
            assert min(2*268640000+333330000,3*J(25,27)**2//(2*M))+sum(P[3:])>=M
        assert not proof and remain==tab('part28')and len(remain)==34
        print('first',sorted(C.items()),flush=True)
    if npart in (0,3):
        proof=data('tail28')
        C=Counter();remain=[]
        for name,cases in tail28.tail(ds):
            F,P,z=rows[name]
            cert=proof.pop(name)
            if cert is None:
                remain.append(name)
                continue
            if F[0]=='D16':
                assert not cases and not cert and F[1]in ('a10','d10')and F[2]in ('A2','B2','I2')
                assert P[0]+P[1]+118180000>=M
            elif F[0]in ('a10','d10'):
                assert F[1:3]==['D8','D8']and len(cases)==len(cert)==1
                b,target=cases[0]
                assert target==M-sum(P)+P[1]
                check(name,b,target,cert[0],C,i=1)
            elif F[0]=='D24':
                assert F[1:]==['H3','a1']and len(cases)==len(cert)==1
                b,target=cases[0]
                assert target==M-145890000
                check(name,b,target,cert[0],C)
            else:
                rank=int(F[0][1:])
                if rank==25:assert F[1:]==['a3']or(F[1]in ('A2','B2','I2')and F[2:]==['a1'])
                else:assert rank==26 and len(F)==2 and F[1].upper()in ('A2','B2','I2')
                for (b,target),p,(mode,cap)in zip(cases,cert,[('',850000000 if rank==25 else 861100000),('no34',M-sum(P[1:]))],strict=True):
                    assert target==cap
                    check(name,b,target,p,C,mode)
        assert not proof and remain==tab('tail28')and len(remain)==11
        print('tail',sorted(C.items()),flush=True)
    if npart in (0,4):
        C=Counter();proof=data('end28')
        history=defaultdict(list)
        last=defaultdict(int)
        for key,b,target in end28.tasks28(ds):
            name,mode=key.split('_',1)
            F,P,z=rows[name]
            assert z=='all'
            history[name].append(mode)
            r=int(F[0][1:])
            cap=M-sum(P[1:]);bounds=None
            if mode=='first':
                cap=860000000 if r==26 else 890000000 if F[1]=='A1'else 919000000
            elif mode=='34':cap=850000000 if r==25 else 861100000
            elif mode=='long':cap=934600000
            elif mode=='short':cap=899000000;bounds=(sqrt(Q(1,2)),sqrt(Q(1,2),1))
            elif mode=='no34':cap=914214000
            elif mode.startswith('finite'):
                a=last[name];u=int(mode[6:])
                assert 0<=a<u<=622 and (a!=499 or u==501)
                bounds=(Q(a,1000),Q(u,1000))
                cap=M-J(a*a,1000000+a*a)**2//M
                last[name]=u
            assert target>=cap,(mode,target,cap)
            check(name,b,target,proof.pop(key),C,mode,bounds=bounds)
        assert set(history)==set(tab('tail28'))and not proof
        for name,L in history.items():
            F,P,z=rows[name]
            r=int(F[0][1:])
            modes=[q for q in L if not q.startswith('finite')]
            if r==25 or (r==26 and len(F)==2):assert modes==['34','no34_regular','no34_parallel']
            elif F[1:]==['A1']:
                assert modes==['no34','first','short'] and P[1]>=71796000 and (1-sqrt(Q(1,2),1))**2>Q('.085786')
            else:
                if r==27:assert last[name]==622 and F[1:]==['a1']
                else:assert r==26 and F[1:]==['A1','a1']and P[1]>=71796000
                assert modes==['first']+(['long']if r==27 else [])+['ideal'+str(i)for i in (r,r-4,r-3,r-2)]
        assert C['trees']==101 and C['leaves']+C['splits']==21433
        print('last',sorted(C.items()),flush=True)
if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else 0)
