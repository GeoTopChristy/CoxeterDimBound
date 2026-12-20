"""Independent generation of fifth and middle26 from one family of frames."""
from fanremote import *
class Form(dict):
    def __add__(self,x):
        out=Form(self)
        for k,y in x.items():out[k]=out.get(k,0)+y
        return out
    def __mul__(self,z):return Form({i:v*z for i,v in self.items()})
    __rmul__=__mul__
    def __sub__(self,x):return self+x*(-1)
class Slice:
    def __init__(self,t,n,r):
        self.n=n;self.t=t;self.r=r;self.N=n-r
        self.pos={1:0,2:1,3:0}[r]
        self.alpha=Form({0:Q(1),r:Q(-1,2)})
        self.sigma=sq(Q(r,2))
    def le(self,F,limit=0):
        return line({i:-v for i,v in F.items()if i},self.sigma*F.get(0,0)-limit)
    def V(self,j,l=None):
        if l is None:l=self.pos
        # displacements P_left=-d*(T_p-p/r*T_r)/sqrt(2);
        # P_right=-(T_(r+j)-T_r)/sqrt(2).
        r=self.r
        p=(2-l)if r==3 else l if r==2 else 0
        B=Form({0:Q(2,r),r:Q(1,r)})
        d=2*p if r==2 else p
        if p:
            B=B+Form({p:-d,r:Q(d*p,r)})
        L=Q(d*d*p*(r-p),2*r)
        if r==2:assert L==l
        if r==3:assert L==(Q(4,3),Q(1,3),0)[l]
        if j==0:return B+self.alpha*L
        n=self.n
        k=self.N if j in ('+','-')else j
        assert 2<=k<=self.N and (self.t=='B'or k!=self.N-1)
        if j in ('+','-'):axis=Form({n-int(j=='-'):1})
        elif k==self.N and self.t=='D':axis=Form({n-1:Q(1,2),n:Q(1,2)})
        else:axis=Form({k+r:1})
        return B+Form({r:1})-axis+self.alpha*(L+Q(k,2))
    def move(self,i,h,T2,j=None,k=None,w=1):
        # Exchange the ideal origin and the null vector over W_i.
        if k is None:k=self.N
        L=Q((self.N if k in ('+','-')else k)-i,2)
        X=self.V(i)
        R=2*self.alpha+h*(self.V(k)-X-L*self.alpha)+Q(h*h,2)*L*X
        if j is not None:
            m=Q(i-j,2)
            R=R+w*(self.V(j)-X-m*self.alpha)+Q(w*w,2)*m*X
        # Bound by 2*sqrt(T2)-T2*V_i/2, or by 1.
        return self.le(R+Q(T2,2)*X,2*sq(T2)if T2 else 1)
    def slope(self,i,h,k=None):
        if k is None:k=self.N
        L=Q((self.N if k in ('+','-')else k)-i,2)
        return self.le(self.V(k)-L*self.alpha+(h*L-1)*self.V(i))
    def five(self,i):
        ends=[self.N]if self.t=='B'else ['+','-']
        top=self.move(i,2,1,j=6)
        for k in ends:yield [top,self.slope(i,2,k)]
        for loc in product(range(4,9),repeat=len(ends)):
            yield [top]+[self.move(i,2,0,j=j,k=k)for k,j in zip(ends,loc)]
    def c3(self,key):
        assert self.r==1 and '3'in key
        if '11'not in key:
            yield [self.move(8,2,2)]
        elif '1.15'not in key:
            # The stored certificates divide the two inequalities by two.
            for group in self.five(12):
                L=[]
                for w in (0,1):
                    X=self.V(12);l=Q(self.N-12,2)
                    u=(1-l)*self.alpha+self.V(self.N)+(l-1)*X
                    if w:u=u+Q(1,2)*(self.V(0)+2*X-6*self.alpha)
                    L.append(self.le(u+X,2))
                yield L+group
        else:
            assert self.t=='B'and self.n==26
            for j,v in enumerate(extra(self.t,self.n)):
                if j!=3:yield v
                else:
                    for group in self.five(16):yield v+group
    def ball(self,m):
        # unit ball over (pos,W_m).
        L=[]
        for j,y in enumerate((1,0) if self.r==2 else (0,1,Q(4,3))):
            for k in range(m-3,m+4):
                if k>=self.N-1:continue
                g=y+Q(abs(k-m),2)-1
                I=1 if g==0 else min(1,max(0,g))
                x=abs(g)
                b=max(2*sq(x).h,iv(I+x/2).h)
                L.append(self.le(self.V(k,j)+x*self.alpha,Q(b,Z)))
        return L
    def c45(self,key,early=False):
        r=self.r
        assert ({'4','10','1/p'} if r==2 else {'5','1/6'})<=set(key)
        stack=[]
        for i in (8,12):
            T2=2 if i==8 else 4
            if r==2 or self.n>=24 or early:
                h=Q(2)
                yield stack+[self.move(i,h,T2)],True
                if r==3:yield stack+[self.slope(i,h)],True
                if self.N-i==8 and self.t=='D':
                    assert i==12
                    h=Q(21,5)
                    yield stack+[self.move(i,h,T2,k=13)],True
                    if r==3:yield stack+[self.slope(i,h,13)],True
            stack=stack+self.ball(i+2)
            if early:yield stack,False
        if early:return
        for j in range(4,9):
            yield stack+[self.move(12,1,1,j=6),self.move(12,1,0,j=j)],True
def elementary():
    for n in range(7,19):
        for t in 'BD':
            A,l,_=gram(t,n)
            d=[Q(2*A[j][j],l[j])for j in A]
            opt=[(j,u)for j,y in enumerate(d,1)for u in (1,2,3)if y*u==4]
            assert opt==[(1,2),(2,1)]+([(7,1),(8,1)]if t=='D'and n==8 else [])
            assert min(d)>=2
            # possible addition of the isolated interval root
            if n>=8:
                assert [(j,u,v) for j,x in enumerate(d,1)for u,v in product((1,2,3),repeat=2) if u*x+v==4]==[(1,1,2)]
    q=reciproot(2)+Q(1,4)
    assert q.l>sq((5+sq(5))/8).h and q.h*121<116*Z
    assert sq(Q(1,2)).l+Z//2>sq(Q(4,3)).h
    assert Q(7,2)-3>0 and Q(7,2)-3<1
    assert Q(3,4)>Q(1,2)
    # Five positions in a unit affine D; endpoints span sqrt(2).
    for r in range(12,17):
        assert min(6,r-6)>=6 and r>=12
        assert all(max(abs(j-4),abs(j-8))>=2 for j in range(2,r-1))
        assert min(4,r-8)>=4 and Q(r,8)>=Q(3,2)
    from highideal import exceptional
    m,D=exceptional('E8')
    assert m[3]==4 and m[8]==1 and m.count(1)==1 and D[3][8]==2

def run():
    elementary()
    fifth=json.loads((base/'fifth.json').read_bytes())
    mid=json.loads((base/'middle26.json').read_bytes())
    for n in (26,25,24,23,22):
        checks=[];prev=[];left=[];visits=Counter()
        for t in 'BD':
            topic=t+str(n)
            data=[x.split()for x in (base/('fan'+topic+'.tsv')).read_text().splitlines()[1:]]
            if n in (26,24):
                names=(base/('far'+topic+'.tsv')).read_text().splitlines()[1:]
                data=[(g,k)for g,k in data if g!='c3'or k in names]
            E=Frame(t,n)
            idx={fan.name(s):s for s in E.f.W}
            assert '1.15'in idx and '11'in idx
            if n<=23:
                keep=[];proof=fifth.pop(topic)
            for g,k in data:
                key=[] if k=='empty' else k.split('+')
                if not key:assert g=='other'
                F=[idx[s]for s in key]
                R=None
                if g=='c5' and n<=23:
                    R=batch(E,F)
                    tree=iter(proof.pop(k))
                    option=Slice(t,n,3)
                    for more,required in option.c45(key,True):
                        group=next(tree)
                        if not group:
                            assert not required
                            continue
                        for a,p in zip(R,group,strict=True):prev.append(verify_bound(E,a+more,p))
                        if not required:break
                    else:
                        keep.append(k)
                    assert not list(tree)
                    if k not in keep:continue
                entry=mid.pop(topic+'_'+k)
                if entry is None:
                    left.append(t+'\t'+g+'\t'+k)
                    continue
                if R is None:R=batch(E,F)
                assert R and g in ('c3','c4','c5')
                section=Slice(t,n,int(g[1])-2)
                opts=section.c3(key) if g=='c3' else (a for a,b in section.c45(key))
                lines=(a+b for b in opts for a in R)
                for u,p in zip(lines,entry,strict=True):checks.append(verify_bound(E,u,p))
                visits[g]+=1
            if n<=23:
                assert not proof
                assert keep==(base/('fifth'+topic+'.tsv')).read_text().splitlines()[1:]
            for fn in [fan.moves,fan.getwall]:fn.cache_clear()
        assert left==(base/('middle'+str(n)+'.tsv')).read_text().splitlines()[1:]
        assert len(checks)=={22:221,23:333,24:669,25:674,26:499}[n]
        print(n,'earlier',len(prev),'middle',len(checks),'removed',sorted(visits.items()),'passed on',len(left),
              'least x1e12',min(prev+checks),flush=True)
    assert not mid and not fifth
if __name__=='__main__':run()
