"""Direction saturation and subsequent trees in dimension 24, with actual outer diagrams."""
from late25 import *
import axis24 as a,joint24,link24,side24,rays24,mix24
from itertools import product
a.setup()
@lru_cache(None)
def matrix(s):
    d,e,C,k=ra.diagram(s)
    a0,R,k0,D,H,G,rec=a.angular(s)
    assert d==a0 and len(R)==len(C) and all(x*k0==y*k for u,v in zip(C,R,strict=True)for x,y in zip(u,v,strict=True))
    assert H==4*k0*a.Z*a.Z
    for i,row in enumerate(C):
        for j,t in enumerate(row):
            assert G[i][j]**2*C[i][i]*C[j][j]>=M*M*t*t
        assert D[i]*d[i]*3>=4*k0
        lo,hi=a.rt(d[i])
        assert lo**2<=d[i]*a.Z**2<=hi**2
        for m in range(3,7):
            x,y=a.wt(d[i])[m];l,r=angles(d[i])[m]
            # independently regenerate the four discrete contact squares
            square={3:1,4:2,5:(3+sqrt(5))/2,6:3}[m]
            assert x*x<=square*d[i]*a.Z*a.Z
            assert y*y>=(square if m!=5 else(3+sqrt(5,1))/2)*d[i]*a.Z*a.Z
    return G
@lru_cache(None)
def sat(s,status,out,cap):
    G=matrix(s)
    C,W=a.single24(s,status,out)
    # Parallel deletion of impossible entries; repeat until the direction bounds stop changing.
    Y=[0]*len(G)
    while True:
        new=C[:]
        for sparse,U in W:
            B=[max(x,y)for x,y in zip(U,Y,strict=True)]
            if any((x+B[j])**2>=cap*2*(M+G[i][j])for i,x in enumerate(B)for j in range(i+1)):continue
            for i,t in sparse.items():new[i]=min(new[i],max(t,U[i]))
        if Y==new:break
        assert all(x<=y for x,y in zip(Y,new))
        Y=new
    return Y
class View24(Late):
    def start(self):
        normal,Y=super().start()
        o=self.opt
        if 'sat'in o:Y=list(map(max,Y,o['sat']))
        if o.get('flag')==2:
            for k,q in o.get('known',()):
                f,e=self.G.cover[k]
                x,y,L,_=ra.View.necessary(self,f,e,q,q,bool(q),2,6)
                assert x==y
                Y=list(map(max,Y,L))
        if o.get('flag')==1:Y=[max(y,J(1,4))for y in Y]
        if 'link22'in o:
            w=o['link22']
            for i in range(6,23):
                v=Q(22 if self.name=='D22'and i==21 else i,8)
                for c in [Q(0),Q(1,4)]:
                    d=v+c
                    if d<1:continue
                    g=min(1,d-1)
                    t=Q(3,4)if d==1 else (1+d+g)/2-sqrt(g,1)-Q('.035')*(d-1+g)
                    strengthen(Y,i-1,lower((t-w*sqrt(c,1))/sqrt(v,1)))
            if o['spin']:
                strengthen(Y,15,lower(Q('2.43')/(2*sqrt(2,1))))
                strengthen(Y,20,lower(Q('2.86')/(2*sqrt(Q(11,4),1))))
        return normal,Y
    def necessary(self,facts,edges,q,z,one,status,ell):
        line=super().necessary(facts,edges,q,z,one,status,ell)
        if not line:return
        x,y,Y,T=line;s=self.nameof[id(facts)];H=self.H;o=self.opt
        if 'sole'in o and y<H and (s,q)!=o['sole']:return
        if 'link22'in o and len(s)==1 and s[0][1]==3:
            j=s[0][0]+1
            if q==6 and(j==20 or self.name=='D22' and j in (21,22)):return
            if q==12 and(j in (13,14,16,19,20)or j==21 and self.name=='B22'):return
            if q==12 and j>=21 and self.name=='D22'and not o['spin']:return
        if o.get('side') and len(s)==1:
            t,j=s[0];j0=t+1
            for i in range(1,23):
                r=22 if self.name=='D22'and i==21 else i
                if q==8 and s==((0,4),):
                    L=Q(r,3);v=Q('.296')
                    strengthen(Y,i-1,lower(((1-v)**2*L-v*v)/(2*(1-v)*sqrt(L,1))))
                if j!=3:continue
                if not q and 3<=j0<=20:d=Q(r*(j0-2),min(r,j0)**2)
                elif q==8 and self.name=='D22'and j0>=21:d=Q(27*r,2*(r if r<22 or i==j0 else 20)**2)
                else:continue
                if 0<d<Q(3,4):strengthen(Y,i-1,joint(d,Q(1,4),Q('.326')))
        return x,y,Y,T
    def verify(self,b,t,h):
        if self.opt.get('flag')!=1:return super().verify(b,t,h)
        normal,Y=self.start()
        assert not normal and not b.exception
        S,m,n=probe(self,b,1,self.boxes)
        safe=ra.CheckPairs(b,self,S,self.count)
        self.count.update(walk(self,safe,set(),True,t,h,Y,{}))
        self.count.update(trees=1,cases=m,active=n)
def checked(C,F,P,i,b,flag,amount,cert,**o):
    if not o.get('nosat'):
        s,status,out=a.params24(F,i)
        assert status==(2 if any(t.islower()for j,t in enumerate(F)if i!=j)else int(F[i]in a.priced))
        assert bool(status)==flag
        cap=o.pop('limit',M-sum(P)+P[i])
        assert cap<=M-sum(P)+P[i]
        o.update(sat=sat(s,status,out,cap),flag=status)
    v=View24(geom(F[i].upper()),F[:i]+F[i+1:],P[:i]+P[i+1:],P[i],C,o)
    try:v.verify(b,amount,cert)
    except Exception:
        print(F,i,o,amount,flush=True)
        raise
def axes():
    _,full,tag=initial()
    assert a.priced<=tag and all(full[s][0]<full[s][1]for s in a.priced)
    C=Counter();book=data('axis24');left=[]
    for z,F,P,line in lines('pair24'):
        for i,t,h in book.pop(z+':'+'+'.join(F)):
            cap=M-sum(P)+P[i]
            assert P[i]<t<=cap
            b,w=a.enhance(F,P,i,cap)
            checked(C,F,P,i,b,w,t,h)
            assert {x for s,x in zip(F,P)if s==F[i]}=={P[i]}
            P=[t if s==F[i]else x for s,x in zip(F,P)]
        if sum(P)<M:left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
    assert not book and left==tab('axis24')and len(left)==154
    total(C,703,22639)
def doubles():
    C=Counter();book=data('joint24');left=[]
    for z,F,P,line in lines('axis24'):
        if F[0]not in ['D12','D16','D17','D20']:left.append(line);continue
        cert=book.pop('+'.join(F))
        if cert is None:left.append(line);continue
        n=int(F[0][1:]);cap=M-sum(P[1:])
        if F.count('D12')==2:
            assert F==['D12','D12']and P[0]==P[1]
            cap=M//2
        cuts=[]
        for j,m,q in {12:[(2,3,12),(2,4,0),(1,4,6)],16:[(4,3,0),(2,3,6)],17:[(3,3,0),(6,3,0)],20:[(4,3,12),(4,4,0)]}[n]:
            if j25.sets[n,j][3]<cap:continue
            if q==12 and any(x<=12<y for x,y,h,u in a.outer24(tuple(sorted(s.upper()for s in F[1:])))):continue
            cuts.append((((j-1,m),),q))
        for (b,flag,t),h,o in zip(joint24.cases24(F,P),cert,[dict(nos=True),dict(skip=cuts,twenty=n==20)],strict=True):
            assert t==cap
            checked(C,F,P,0,b,flag,t,h,limit=cap,**o)
    assert not book and left==tab('joint24')and len(left)==62
    total(C,184,4890)
def crossplan(F,P):
    s,t=F[:2]
    def cut(i,**opt):
        if not opt:opt['skip']=link24.drops(F[i])
        return i,M-sum(P)+P[i],opt
    if s=='D8':
        yield cut(0)
        if t!='D8':yield cut(F.index('F4') if 'F4'in F else 1)
    elif s=='X8':
        yield cut(0)
        if F[2]=='a8':yield cut(2,atleast=Q(1,4))
        elif F[2]!='X8':yield cut(2)
    elif s in ('d10','d11'):
        yield cut(0)
        yield cut(2 if t=='D8'else 1)
    elif s=='D15':
        if t=='D8':
            yield cut(1)
            yield cut(0,atleast=1)
        else:
            assert t=='d9'
            for B in p.nlist(t,s):
                yield cut(0,nosat=True,short=t,noshort=B is None,absent=[((10,3),)],
                          dirs=auditdirs(s,t,Q(1,2),B,Q(2,3),Q(1,8)))
    elif s in ('D17','D18','D19'):
        yield cut(1)
        if s=='D18':yield cut(0,skip=[(((i,3),),6)for i in (16,17)])
        else:yield cut(0)
    else:
        assert s=='D16'
        if t=='F4':yield cut(1)
        if 'H3'in F:return
        yield cut(0)
        yield 0,M-sum(P[1:])-55720000,dict(c4out=True,Y=J(1,2),atleast=1,mixed=1)
        if t=='E7':yield 1,380090000,dict(Y=J(1,2),atleast=1,mixed=Q(1,2))
def sides(F,P):
    t,s=F
    if s in ('B2','I2'):
        assert P[0]+164000000>=M
        return
    if s.isupper():
        if s=='A3':P[1]=max(P[1],171570000)
        cap=M-P[1]
        yield 0,cap,dict(absent=[((2,3),)])
        if s!='H3':
            yield 0,cap,dict(absent=[((10,3),)])
            yield 0,cap,list(triplan(F,P))[-1][1]
        return
    o=dict(mode='no34_regular',label4=True,nohalf=True,nos=t[0]=='D')
    cap=M-P[1]
    if s in ('b2','i2') or t=='B21':
        yield 0,cap,o
        return
    yield 0,894000000,o
    if s=='a3':
        yield 0,899000000,dict(o,absent=[((10,3),)])
    else:
        assert s=='a2'
        yield 0,920000000,dict(o,mixed=1,atleast=Q('2.67'))
        yield 0,cap,dict(o,side=True,absent=[((0,7),)])
def rays(F,P):
    t,s=F[:2];r=int(t[1:])
    def small(q,u):
        return dict(mode='small',sole=(((1,3),),6),joint=[(q,Q(u,1000))]if q else [])
    if r==20:
        if s!='A1':yield 0,784570000,small(Q(1,3),393)
        return
    if r==21 and s=='A1':
        yield 0,828430000,small(Q(1,4),359)
        return
    if r==21:
        yield 0,899000000,small(Q(1,3),381)
        pts=[0,21];price=101000000
    else:
        assert r==22
        yield 0,828430000,small(0,0)
        if t=='D22':yield 0,858000000,dict(nos=True,skip=[(((i,3),),6)for i in [20,21]])
        bars=[267,276,285,295,305,315,328,345,365,390,426]
        for spin in range(1+(t=='D22')):
            for l,u in zip(bars,bars[1:]):
                yield 0,M-max(l*l*1000,71796000),dict(small(Q(1,4),u),link22=Q(u,1000),spin=spin,nosat=True)
        pts=[0,21,24,27];price=71796000
    for l,u in zip(pts,pts[1:]):
        for sq in [(((0,4),),6),(((1,3),),12)]:
            yield 0,M-price-l*l*100000,dict(known=[sq],sole=sq,long=Q(u,100),y4=True)
def mix(F,P):
    if F[0]=='D22':
        yield 0,828428000,dict(external=(((1,3),),6))
    elif F[-1]=='a1':
        yield 1,M-P[0]-P[2],dict(skip=link24.drops(F[1]))
    else:
        assert F==['D14','X8','a2']
        yield 0,M-sum(P[1:]),dict(nos=True)
        yield 1,M-P[0]-P[2],dict(absent=[((0,3),)],external=(((6,3),),8))
def cross():
    for src,dst,original,plan,lenleft,nt,N in [
      ('joint24','link24',link24.tasks,crossplan,33,56,1474),
      ('link24','side24',side24.runs,sides,18,20,11046),
      ('side24','rays24',rays24.runs,rays,8,60,3226),
      ('rays24','mix24',mix24.runs,mix,4,5,1599)]:
        C=Counter();book=data(dst);left=[]
        if dst=='link24':
            for label in ['E7','I2','F4','B7']:book.pop(label)
        for z,F,P,line in lines(src):
            k='+'.join(F)
            if k not in book:left.append(line);continue
            for (i,t,o),(b,flag,cap),h in zip(plan(F,P),original(F,P),book.pop(k),strict=True):
                assert cap>=t,(k,cap,t)
                b.compat.clear()
                checked(C,F,P,i,b,flag,cap,h,**o)
        assert not book and left==tab(dst) and len(left)==lenleft
        total(C,nt,N)
if __name__=='__main__':
    axes()
    doubles()
    cross()

