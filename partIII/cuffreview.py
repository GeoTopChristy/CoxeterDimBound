"""Cuff and knot. Check every branch against actual exterior supports and
independently evaluated wall-pair intervals and conditional directions."""
from trussreview import *
import cuff as cf,knot as kn
lo7=Q('.90096');hi7=Q('.90097')
angles0=[(Q(),Q()),(Q(1,2),)*2,(sqrt(Q(1,2)),sqrt(Q(1,2),1)),((1+sqrt(5))/4,(1+sqrt(5,1))/4),(sqrt(Q(3,4)),sqrt(Q(3,4),1)),(lo7,hi7),(sqrt((2+sqrt(2))/4),sqrt((2+sqrt(2,1))/4,1)),(Q('.9396'),Q(1))]
def allowed(x,y):
    return y>=1 or any(x<=r and y>=l for l,r in angles0)
@lru_cache(None)
def grid(count,q,z):
    return [v for v in product(angles0,repeat=count)if 24*sum(x*x for x,y in v)<=z and 24*sum(y*y for x,y in v)>=q]
@lru_cache(None)
def spectral(q,z,L,U,kind,A,B,num,k,n):
    for (f,g),*other in grid(num,q,z):
        if kind=='finite':
            if allowed(L*A-sqrt(1+B*B,1)*g,U*B-sqrt(1+A*A)*f):return True
        elif kind=='light':
            u,v=(L-g)/2,(U-f)/2
            if v<Q(1,2)or not allowed(u-B,v-A):continue
            if k==2:u=max(0,u)*sqrt(2);v*=sqrt(2,1)
            if all(allowed(u-y,v-x)for x,y in other):return True
        elif kind=='ordinary':
            if all(allowed(max(Q(-1),min(0,L-y))if L<y else (L-y)*sqrt(Q(1,2)),(U-x)*sqrt(Q(1,2),1) if U>=x else -1)for x,y in ([(f,g)]+other)[:k]):return True
        else:raise ValueError(kind)
    return False
class Filter(Low):
    def necessary(self,facts,edges,q,z,one,status,ell):
        ans=super().necessary(facts,edges,q,z,one,status,ell)
        if ans is None:return
        x,y,Y,T=ans;o=self.opt;k=self.nameof[id(facts)]
        H=self.H
        if 'bound'in o and y*o['bound']<H:return
        L=sqrt(Q(x,H));U=sqrt(Q(y,H),1)
        if 'known'in o:
            key,s=o['known']
            if (k,q)==(key,s):return ans
            if y<H:return
            lo,hi=self.outer[q,s]
            a=Q(self.G.product(k,0,key),H);b=Q(self.G.product(k,1,key),H)
            h=Q(s,24)
            if not allowed(L*sqrt(h)-Q(hi,Z)-b,U*sqrt(h,1)-Q(lo,Z)-a):return
            if 'light'in o:
                assert s==6 and key==((1,3),)
                if not spectral(q,z,L,U,'light',a,b,len(self.lo),o['light'],self.n):return
        if 'finite'in o and not spectral(q,z,L,U,'finite',*o['finite'],2,0,self.n):return
        if 'ordinary'in o and not spectral(q,z,L,U,'ordinary',0,0,2,o['ordinary'],self.n):return
        if o.get('reduced')and not q:
            if k in [((0,6),),((2,3),),((3,3),),((1,4),)]:return
            if k==((0,7),):
                strengthen(Y,0,J(31,81));strengthen(Y,1,J(62,81))
        if o.get('label7'):
            if y<=H or not q and 100*y<=267*H:return
            if q==z and q in (0,8,16):
                a=L*sqrt(4*lo7*lo7/3-1);b=U*sqrt(4*hi7*hi7/3-1,1)
                if not any(allowed(a-hi7*j*sqrt(Q(q,72),1),b-lo7*j*sqrt(Q(q,72)))for j in (1,2)):return
        if 'parallel'in o:
            if not q and k==((0,7),):return
            if q==z and q in (0,8,16):
                if not any(allowed(L*sqrt(Q(1,3))-j*sqrt(Q(q,72),1),U*sqrt(Q(1,3),1)-j*sqrt(Q(q,72)))for j in (1,2)):return
            if len(k)==1:
                j,m=k[0];j+=1
                f=t.module(self.name);p=o['parallel']
                V=sqrt(3*p,1)-Q(J(1,4),M)
                for i in f.R:
                    if (k,q)==(((0,4),),8):
                        d=Q(f.D[i],3)
                        strengthen(Y,i-1,lower(((1-V)**2*d-V**2)/(2*(1-V)*sqrt(d,1))))
                    if q or m not in (3,4,6):continue
                    u=t.ff.lam2(f,j)*{3:1,4:2,6:3}[m]
                    d=(f.D[j]-2/u)*f.D[i]/f.A[j][i]**2
                    if 0<d<Q(3,4):
                        val=1-sqrt(Q(3,4)-d,1)-sqrt(p,1)/2
                        if val>0:strengthen(Y,i-1,lower(val/sqrt(d,1)))
        return x,y,Y,T
def cuffsituations(F,P):
    X=F[1:-1];T=Q(1)-Q(P[0],M);A=Q('.17157')
    assert X[0]in ('A1','A2','I2','B2')and X[1:]in ([],['A1'])
    if X[0]!='B2':
        D=[Q(1,4)if t=='A1'else Q(1,3)for t in X]
        yield D,max(Q(sum(P[1:]),M),Q(w.pr(sum(D)),M)),Q(0)
        assert w.pr(sum(D))<=L(sum(D))
    if len(X)==2:
        assert A+Q(P[1],M)>=T
        if X[0]=='A1':return
        assert A+Q('.101')>=T
    if A+Q(sum(P[2:]),M)<T:
        yield [Q(1,4)]*(len(X)-1),A+Q(sum(P[2:]),M),A
def boosted(F,P,m,ext,lo,hi,r0,r1,cut,h):
    s=F[0];G=fastgeom(s);key=None
    Y=[0]*G.n
    if m<3:
        key,q=[(((1,3),),6),(((0,4),),6),(((1,3),),12)][m]
        f,e=G.cover[key]
        x,y,Y,T=G.necessary(f,e,q,q,True,2,6)
        assert x==y==G.H*q//24
    ds={sum(v) for i in range(len(ext)+1)for v in combinations(ext,i)}
    for i,d2 in enumerate(fj.D(s)):
        j=G.n if s[0]=='D'and i==G.n-2 else i+1
        if m==3:
            strengthen(Y,i,max(J(1,2),lower((1-hi)*sqrt(Q(523*j,1600))/2)))
            continue
        d=[Q(1,2),Q(1,4),Q(1)][m] if not i else Q(j,8 if m==0 else 4)
        strengthen(Y,i,price(min(Q(1,2),d)))
        for a in ds:
            total=d+a
            if total<1:value=1-sqrt(1-total,1)
            elif total==1:value=1-min(Q(1,2),sqrt(d/d2,1),sqrt(a,1)if a else 1)
            else:
                g=min(total-1,1)
                value=(1+total+g)/2-sqrt(g,1)-(total-1+g)*hi/2
            value-=sqrt(a*r1/(2 if ext==[Q(1,4)]*2 and a==Q(1,4)else 1),1)
            if value>0:strengthen(Y,i,lower(value/sqrt(d,1)))
    cap=M-(lo**2+r0)*M//1
    o=dict(dirs=Y,nos=h.get(s,0)>=cap)
    if m<3:o['known']=(key,q)
    if cut:o['light']=cut
    return cap,o
def cuffplan(F,P,h):
    ends=[Q(k,100)for k in list(range(0,69,4))+[69,70,71]]
    for l,u in zip(ends,ends[1:]):
        j=min(cf.js(1/(1+4*u*u)),lower(1-u))
        assert j<=price(1/(1+4*u*u))
        p0=lower((l/(1+cf.high(1+u*u)))**2)
        assert p0<=lower((l/(1+sqrt(1+u*u)))**2)
        cap=M-p0
        for s,v in zip(F[1:-1],P[1:-1]):
            p1=cf.be(s,j)
            assert p1<=pairprice(s,j)
            cap-=max(v,p1)
        if cap<=P[0]:continue
        o=dict(skip=[(((1,3),),6)],dirs=[j]*int(F[0][1:]),bound=4*u*u,nos=h.get(F[0],0)>=cap)
        if F[1:]==['A1','a1']:o['finite']=(l,min(u,sqrt(Q(1,2),1)))
        yield 'fin',cap,o
    top=Q(M-P[0],M)
    for ext,q,deduction in cuffsituations(F,P):
        assert top>q
        v=cf.high(top-q)
        assert 0<v<Q('.4')and v*v>=top-q
        if F[1:]==['A1','a1']:
            assert top<Q('.226')
            step=7 if ext else 8
            assert ext or q==Q('.17157')
            l=71 if ext else 171
            assert Q(l,1000)<=q
            while Q(l,1000)<top:
                yield ('e'if ext else 'tall'),*boosted(F,P,0,ext or [Q(1,2)],0,Q('.07'),Q(l,1000),Q(l+step,1000),1 if ext else 2,h)
                l+=step
        else:
            yield 'short',*boosted(F,P,0,ext,0,min(v,Q('.07')),q,top-deduction,int(F[1:-1]==['A1','A1']),h)
        for m in range(1,4):
            step=Q(1,100)if m==1 and F==['D20','A1','a1']else Q(1,20)
            l=Q(0)
            while l<v:
                yield 'long'+str(m),*boosted(F,P,m,ext,l,min(v,l+step),q,top-l*l-deduction,0,h)
                l+=step
def cuffs(h):
    book=data('cuff')
    cf.constants()
    for n in (23,22):
        N=str(n);C=Counter();left=[]
        for z,F,P,line in lines('truss'+N):
            if F[-1]!='a1'or len(F)<3 or int(F[0][1:])<18:left.append(line);continue
            assert z=='all'and not P[-1]
            cert=book.pop('+'.join(F))
            for (k,b,c),(name,val,o),tree in zip(cf.tasks(F,P),cuffplan(F,P,h),cert,strict=True):
                assert k==name and c==val
                checkadv(C,F,P,0,b,True,c,tree,Filter,**o)
        assert left==tab('cuff'+N)and len(left)=={23:52,22:295}[n]
        stats(C,n,'cuff',len(left),*{23:(201,2899,1515,35,0),22:(303,6733,3434,84,0)}[n])
    assert not book
def knotplan(F,P,h):
    s,t0=F[:2]
    def dropped(v):
        assert s.startswith('B')or h[s]>=v
        return s.startswith('D')
    if t0=='A1':
        assert F[1:]==['A1','A1'] and P[0]>=770000000
        for j in range(3):
            v=M-101000000*(2-j)-85786000*j
            o=dict(nos=dropped(v),skip=[(((1,3),),6)])
            if j:o['ordinary']=j
            yield v,o
        return
    assert len(F)==2
    if t0 in ('A3','H3'):
        v=M-(171570000 if t0=='A3'else P[1])
        yield v,dict(nos=dropped(v),no3=t0=='H3')
        return
    def pure(*J):
        return [(((i-1,3),),0)for i in J]
    o=dict(reduced=True)
    if t0 in ('b2','i2'):
        assert t0!='b2'or P[1]>=90000000
        yield M-max(90000000,P[1]),dict(o,nos=True,skip=pure(5))
    elif t0=='a3':
        yield 830000000,dict(o,nos=dropped(830000000))
        skip=pure(5)+[(((0,7),),0)]
        yield 894000000,dict(o,nos=True,skip=skip)
        if s=='D19':skip=skip+[(((i,3),),9)for i in (17,18)]
        yield 899000000,dict(o,nos=True,skip=skip+pure(11),threshold=(2,0))
    else:
        assert t0=='a2'
        yield 859000000,dict(o,nos=dropped(859000000))
        yield 920000000,dict(o,label7=True)
        v=141000000
        for nxt in [106000000,90000000,82000000,75000000,71796000]:
            yield M-nxt,dict(o,parallel=Q(v,M))
            v=nxt
def knots(h):
    kn.constants()
    book=data('knot')
    for n in (23,22):
        N=str(n);C=Counter();left=[]
        for z,F,P,line in lines('cuff'+N):
            if F[0][0]not in 'BD'or int(F[0][1:])<19 or F[1:]in (['A1'],['a1']):left.append(line);continue
            assert z=='all'
            cert=book.pop('+'.join(F))
            for (b,flag,c),(val,o),tree in zip(kn.tasks(F,P),knotplan(F,P,h),cert,strict=True):
                assert val==c
                checkadv(C,F,P,0,b,flag,c,tree,Filter,**o)
        assert left==tab('knot'+N)and len(left)=={23:43,22:282}[n]
        stats(C,n,'knot',len(left),*{23:(27,11203,5379,236,0),22:(31,20809,9850,570,0)}[n])
    assert not book
if __name__=='__main__':
    r.configure()
    h=prices()
    cuffs(h)
    knots(h)
    print('raw coordinate checks',sorted(tc.stats.items()))
