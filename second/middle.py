"""Shared tracing. Keys and bounds are compared at every boundary."""
from core import *
from forest import kernel as K
from forest.kernel import make
from initials import wall,spec
out=here/'middle'
out.mkdir(exist_ok=True)
def cap(P,i):return M-sum(P)+P[i]
def normal(b,Y):
    if isinstance(Y,int):Y=[Y]*b.r
    b.normal=[max(a,v)for a,v in zip(b.normal,Y,strict=True)]
    return b
def cut(b,rule):
    b.V=[v for v in b.V if rule(v[0],v[1],R(v[2],b.H),R(v[3],b.H),v[-1].q,v[-1].z)]
    return b
def excise(b,*ids):
    ban={((i,3),) for i in ids}
    b.V=[v for v in b.V if v[1] or v[0] not in ban]
    return b
def ninecost(k,v):
    t=R(9,20)if k=='a9' else R(1,2)
    if v>t:return j(t/v)
    if v==t:return M-hi(R(1,20) if k=='a9' else R(1,8))
    return max(j(R(2,3)),min(j(v/t),M-hi(t)+lo(v)))
def options(s):return [b for _,x,b in completion(s)]
def nineprice(k,s):
    if s[0]=='H':return M
    return min([wall(s,j(R(2,3)))]+[paircost(gram(s)[1],[ninecost(k,t)for t in b]) for b in options(s)])
def short9(b,k):
    ab=k=='a9'
    bands=[(9,9),(18,18),(16,36)]if ab else [(10,10)]
    diag=gram(b.t+str(b.r))[0]
    normal(b,[j(R(9,20))if ab and x in (2,4,R(4,3)) else j(R(1,2)) for x in diag])
    return cut(b,lambda s,m,x,y,q,z:y>=(5 if ab else 2)if not m else
               y>=2 or any(20*x<=h<=20*y and (20*q<=24*a<=20*z or 24*(a+5)<=20*z)for a,h in bands))
class Trace:
    def __init__(self,dst):
        self.stage=dst
        self.f=(out/(dst+'.tsv')).open('w',newline='')
        self.w=csv.writer(self.f,delimiter='\t',lineterminator='\n')
        self.w.writerow(['id','outcome','trees','nodes','note'])
        self.tot=Counter()
    def start(self,k):
        self.key=k;self.n=0;self.t=0;self.msg=[]
    def check(self,b,f,target,h,*args):
        assert 0<target<=M
        try:r=b.check(f,target,h,*args)
        except Exception:
            print('FAIL',self.stage,self.key,self.t,b.t,b.r,len(b.V),target,flush=True)
            raise
        self.n+=r
        self.t+=1
        return r
    def row(self,desc):
        self.tot.update({'trees':self.t,'nodes':self.n,desc:1})
        self.w.writerow([self.key,desc,self.t,self.n,' '.join(map(str,self.msg))])
    def end(self):
        self.f.close();print(self.stage,dict(self.tot),flush=True)
def audit(src,dst,func,book=None):
    rows=table(src)
    claimed=table(dst)
    rec=Trace(dst)
    if book is None:book=read(dst)
    for k,P in rows.items():
        rec.start(k)
        z,label=k.split(':')
        V=func(rec,z,label.split('+'),P.copy(),book)
        if V is not None:
            assert claimed.pop(k)==V,k
            rec.row('keep' if P==V else 'change')
        else:
            assert k not in claimed,k
            rec.row('drop')
    assert not book and not claimed,(list(book)[:4],list(claimed)[:4])
    rec.end()
