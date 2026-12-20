"""Check every finite interval and every non-short2 ideal case at rank 24."""
from late25 import *
import finite24 as f,rim24 as r
class Last24(Late):
    def start(self):
        flag,Y=super().start()
        if 'type1'in self.opt:
            v=self.opt['type1']
            a=1-v
            for i in range(2,24):
                L=Q(23 if self.name=='D23'and i==22 else i,4)
                t=a*sqrt(L)/2 if flag else (a*a*L-v*v)/(2*a*sqrt(L,1))
                strengthen(Y,i-1,lower(t))
            strengthen(Y,3,lower(1-sqrt(Q(1,8),1)))
        if self.opt.get('fivewall'):
            t,e=self.G.cover[((1,3),)]
            _,_,W,_=ra.View.necessary(self,t,e,15,16,True,0,0)
            Y=list(map(max,W,Y))
        return flag,Y
    def necessary(self,facts,edges,q,z,one,status,ell):
        line=super().necessary(facts,edges,q,z,one,status,ell)
        if not line:return
        x,y,Y,T=line;s=self.nameof[id(facts)]
        H=self.H
        if self.opt.get('fivewall') and (s,q)!=(((1,3),),15):
            k=((1,3),)
            lo,hi=self.outer[q,15]
            l=sqrt(Q(x,H)*Q(15,24))-Q(hi,Z)-Q(self.G.product(s,1,k),H)
            g=sqrt(Q(y,H)*Q(16,24),1)-Q(lo,Z)-Q(self.G.product(s,0,k),H)
            if not valid(l,g):return
        if self.opt.get('parallel')and s==((0,7),)and not q:assert y<=H
        return line
def test(F,P,C,b,h,cap,o):
    view=Last24(geom(F[0]),F[1:],P[1:],P[0],C,o)
    try:view.verify(b,cap,h)
    except Exception:
        print(F,cap,o,flush=True)
        raise
def rows(b,seq):
    out=[]
    for raw,c in seq:
        d=p.high(sum(x*z*b.K[i][j]for i,x in raw.items()for j,z in raw.items())/M)
        out.append(({i:x/d for i,x in raw.items()},c*M//d))
    return out
def positive(b,large,v=None):
    seq=[]
    for raw,y in f.stock24(large):
        if v!=None:
            u=max(0,1-p.low(Q(17,15))+p.high(Q(2,15))*v)
            y-=u*(300 if large else 60)
        seq.append((raw,y))
    return rows(b,seq)
def adds(b,ideal=False):
    A=[]
    for i,j,a,c,t in ([(2,10,Q(1,4),Q(1,4),1-p.high(Q(1,32))),(3,12,Q(1,3),Q(1,6),1-p.high(Q(1,72)))]if ideal else
                       [(1,7,Q(1,2),Q(1,4),Q(3,4)),(3,11,Q(1,3),Q(1,6),Q(5,6))]):
        assert i*a+6*c==2
        if ideal:
            assert i*a+j*c==3 and i*(a+c)**2+(j-i)*c*c==1
        else:assert min(2,i)*a+2*c==1 and i*(a+c)**2+(j-i)*c*c==1-(1-t)**2
        A.append(({i-1:a*p.high(i),j-1:c*p.high(j)},t))
    return rows(b,A)
def options(F,b,a,u,k,v):
    o=dict(finite=(Q(a,1000),Q(u,1000),Q(v,1000)))
    if F[0]=='B23':return o
    o['nos']=True
    if a==360:
        assert u==370
        if k==0:o['skip']=[(((i,3),),6)for i in (21,22)]
        else:o.update(known=[(((22,3),),6)],added=positive(b,k==2,Q(v,1000)))
    if a in (499,500):
        assert u==a+1
        if k==0:o['c4out']=True
        else:o['skip']=[(((19,3),),6)]
        if k==1:o.update(absent=[((0,7),)])
        if k==2:
            raw={0:p.high(Q(2,9)),5:p.high(Q(1,3))}
            w=1-p.high(Q(1,45))-p.high(Q(1,5))*Q(v,1000)
            o.update(added=rows(b,[(raw,w)]),parallel=True)
    if a==707:
        assert u==708
        if k<2:o['absent']=[((5,3),) if not k else ((1,4),)]
        else:o['added']=adds(b)
    return o
def finite():
    book=data('finite24');C=Counter()
    for z,F,P,line in lines('mix24'):
        key='+'.join(F)
        n=f.creator(F,P)
        v,end=f.details(F)
        a0=0 if F[1]=='a1'else 707
        assert v*v*1000+P[0]>M and v<=388
        if a0:assert Q(2*10**6*v,10**6-v*v)<end
        else:assert end>=708
        A=list(f.early(F,P,n))
        assert len(A)==(0 if F[0]!='D23'else 2 if a0 else 4)
        for i,(b,cap)in enumerate(A):
            large=bool(i if a0 else i//2)
            K=[(((22,3),),0)]
            if not large:K.append((((0,3),(13,3)),0))
            o=dict(known=K,added=positive(b,large))
            if not a0 and i%2:
                o.update(Y=J(15,23),atleast=Q(15,8),mixed=Q(15,8))
                assert cap>=969000000
            else:assert cap>=(914214000 if a0 else 941000000)
            test(F,P,C,b,book.pop(key+'spin'+str(i)),cap,o)
        pts=sorted({t for t in f.grid+[a0,end]+list(range(0,end,10))if a0<=t<=end})
        assert pts[0]==a0 and pts[-1]==end
        for a,u in zip(pts,pts[1:]):
            pr=J(a*a,1000000+a*a)
            if pr//1000000>v:continue
            for k in range(3 if F[0]=='D23'and a in (360,499,500,707)else 1):
                l=pr//1000000
                group=book.pop(key+'_'+str(a)+'_'+str(k))
                assert group
                for w,h in group:
                    assert l<=w<=v
                    b=f.sharpen(f.newfin(n,a,u,w),a,u,w,k)
                    test(F,P,C,b,h,M-max(pr*pr//M,l*l*1000,P[1]),options(F,b,a,u,k,w))
                    l=w
                assert l==v
        print(key,C['trees'],flush=True)
    assert not book
    total(C,253,80137)
def cases(F,P):
    if F[1]=='A1':
        assert P[1]>=85786000
        yield 914214000,dict(fivewall=True)
        yield 914214000,dict(type1=Q('.388'),known=[(((1,3),),12)],absent=[((5,3),)])
    for i in list(range(290 if F[1]=='A1'else 200,390,10))+([0]if F[1]=='a1'else []):
        for j in [0,1]:
            o=dict(type1=Q(i+10 if i else 200,1000),known=[(((0,4),),6)])
            if j:o.update(ideal=True)
            else:o.update(absent=[((5,3),)])
            yield M-max(i*i*1000,P[1]),o
def ideal():
    book=data('rim24');C=Counter();left=[]
    for z,F,P,line in lines('mix24'):
        if F[1]=='a1':left.append('short'+line[3:])
        for (b,c),(cap,o),h in zip(r.cases(F,P),cases(F,P),book.pop('+'.join(F)),strict=True):
            assert c>=cap
            if o.get('ideal'):o.update(added=adds(b,True))
            o['nos']=F[0]=='D23'
            b.compat.clear()
            test(F,P,C,b,h,c,o)
    assert not book and len(left)==2 and left==tab('rim24')
    total(C,124,428)
if __name__=='__main__':
    ideal()
    finite()

