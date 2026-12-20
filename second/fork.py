"""Auxiliary simply laced calculation.  Fundamental weights of D in
orthogonal coordinates, constraints f(1,sqrt(2)x) >= 0."""
from core import *
from joint import up,dn
def book(t):return read('idealhalf/'+t)
class Form(dict):
    def __add__(self,v):
        ret=Form(self)
        for k,p in (v if isinstance(v,dict)else {0:v}).items():ret[k]=ret.get(k,0)+p
        return ret
    __radd__=__add__
    def __mul__(self,x):
        assert isinstance(x,(R,int))
        return Form((k,p*x)for k,p in self.items())
    __rmul__=__mul__
    def __truediv__(self,x):return self*R(1,x)
    def __neg__(self):return self*(-1)
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return (-self)+v
def dot(a,b):return sum(v*b.get(i,0)for i,v in a.items())
one=Form({0:R(1)})
E=[Form({i:R(1)})for i in range(27)]
def energy(T,H):
    assert H
    out=Counter()
    for i,c in H:
        assert type(i)==type(c)==int and 0<=i<len(T) and c>0
        for k,p in T[i].items():out[k]+=c*p
    y=out.pop(0)
    z=2*sum(v*v for v in out.values())
    assert y>0 and y*y>z,(float(y),float(z))
    return y*y*M//z if z else M*1000
class System:
    def __init__(self,n):
        self.n=n
        X=[sum(E[1:i+1],Form()) for i in range(n-1)]
        X.extend((X[n-2]+E[n-1]+s*E[n])/2 for s in (-1,1))
        self.X=X
        self.U=range(1,n+1)
        C=[[int(4*dot(u,v)) for v in X]for u in X]
        self.C=C
        D=[C[i][i] for i in range(n+1)]
        self.D=D
        self.edges=[(i-1 if i<n else n-2,i) for i in range(2,n+1)]
        self.rho=[lo(R(C[i][k]**2,D[i]*D[k]))for i,k in self.edges]
        self.base=[(M+v)*(M+v-hi(R(2*(M-v),M)))//(4*v)for v in self.rho]
        self.norm=[0]+[hi(R(2,d))for d in D[1:]]
        self.W={}
        self.tested=0
        for size in (1,2,3,4):
            for w in combinations(self.U,size):self.inspect(w)
        for k in (1,n-1,n):
            self.inspect((k,k))
            self.inspect(tuple(sorted((k,k,2 if k==1 else n-2))))
        assert self.tested==sum(math.comb(n,k)for k in (1,2,3,4))+6
        assert len(self.W)==2*n+4
        self.good={}
        for u in self.W:
            compat=set()
            for w in self.W:
                if w==u:continue
                m=sum(C[i][k]for i in u for k in w)
                h=self.W[u][0]*self.W[w][0]
                if h==m*m or h==(m+4)**2 or h>=(m+8)**2:compat.add(w)
            self.good[u]=compat
    def inspect(self,w):
        self.tested+=1
        C,D=self.C,self.D
        h=sum(C[i][k]for i in w for k in w)-8
        if h<=0:return
        state={};Y={}
        for i in self.U:
            x=sum(C[i][k]for k in w)**2
            a=h*D[i]
            state[i]=x-a
            if x>a:Y[i]=j(R(a,x))
            elif x==a:Y[i]=M-self.norm[i]
            else:Y[i]=min(j(R(x,a)),M-hi(R(h,8))+lo(R(x,8*D[i])))
        rel={}
        for k,(a,b)in enumerate(self.edges):
            if min(state[a],state[b])<0 or max(state[a],state[b])==0:continue
            t=max((Y[a]+Y[b])//2,(M+self.rho[k])*max(Y[a],Y[b])//(2*M))
            if t<self.base[k]:rel[k]=t
        if rel:self.W[w]=h,Y,rel

    def compatible(self,force=(),avoid=()):
        L=list(self.W)
        m={s:sum(1<<j for j,w in enumerate(L)if w in self.good[s])for s in L}
        alive=sum(1<<j for j,w in enumerate(L)if w not in avoid)
        for w in force:alive&=m[w]
        stack=[(force,alive)]
        while stack:
            F,w=stack.pop()
            yield F
            live=w
            while w:
                i=w.bit_length()-1
                stack.append((F+(L[i],),live&m[L[i]]&~((1<<(i+1))-1)))
                w^=1<<i
    def rows(self,F,basic=False):
        n,X=self.n,self.X
        T=self.base.copy()
        Y=[0]*(n+1)
        out=[]
        for S in F:
            _,L,rel=self.W[S]
            for i,x in L.items():Y[i]=max(Y[i],x)
            for k,p in rel.items():T[k]=min(T[k],p)
            i={(n-1,n):n-3,(n-3,):n-5,(n,):n-8,(n-1,):n-8}.get(S)
            if i:
                h=1 if (1,i-1)in F else 2
                assert (1,i-1)in self.W
                tip=i==16 and h==1
                for k in [11] if tip else [i//2,round(3*i/5),round(7*i/10)]:
                    d=R(2*k*(i-k)*h*h,i)+(0 if tip else 4)
                    b=(d*lo(R(i,2))+lo(R(2,i)))//1-(1 if tip else 4)*M
                    q=-(M*(R(1+2*h*k,i)-d/2)//1)
                    out.append((b*one-q*X[i])/M-2*h*X[k])
        out.extend((Y[i]*one-self.norm[i]*X[i])/M for i in self.U if Y[i]>0)
        for (i,k),y in zip(self.edges,T):
            if Y[i]+Y[k]<2*y:
                out.append((y*one-((self.norm[i]+1)//2)*X[i]-((self.norm[k]+1)//2)*X[k])/M)
        if not basic:
            for s in F:out.append(sum(X[i]for i in s)-R(hi(R(self.W[s][0],2)),M))
            out.extend(E[i+1]-E[i] for i in range(1,n))
            out.append(-E[n]-E[n-1])
        return out
@cache
def scale(values):
    return tuple((k,z*10**15//1)for k,z in values)
def trial(rows,soft=False):
    """Projection sweeps suggest a nonnegative dual. Integer decision."""
    C=[scale(tuple(x.items()))for x in rows]
    D=10**15
    a=[dict(c) for c in C]
    b=[x.pop(0,0)/D for x in a]
    G=[[sum(t*v.get(i,0) for i,t in u.items())/(D*D/2)for u in a] for v in a]
    r=len(b)
    y=b.copy();w=[0.0]*r
    for k in range(500):
        for i,h in enumerate(G):
            delta=max(-w[i],y[i]/h[i])
            if abs(delta)>1e-10:
                w[i]+=delta
                y=[p-q*delta for p,q in zip(y,h)]
        if k not in (47,199,499):continue
        p=[max(0,round(v*M)) for v in w]
        B=sum(c*rows[i].get(0,0)for i,c in enumerate(p)if c)
        if B<=0:continue
        vec=Counter()
        for j,h in enumerate(p):
            if h:
                for i,v in rows[j].items():
                    if i:vec[i]+=h*v
        cost=(2*B*M-2*sum(t*t for t in vec.values()))//M
        if cost>=M+(500000 if k==47 else 1):return cost
        if soft and k>=199:return cost
    return 0

def high(V,a,m,k,h,b=1,stop=10,der=True,delta=0):
    u=V(k)+delta
    l=R(k-m,2)
    if der:yield u-V(m)+l*(h*V(m)-a)
    for i in range(2,stop+1):
        d=R(m-i,2)
        yield (2*a+h*(u-V(m))+l*h*(h*V(m)/2-a)
               +b*(V(i)-V(m))+b*d*(b*V(m)/2-a)-b)
def eights(s,last,kind):
    n,X=s.n,s.X
    for z,(k,m)in enumerate(zip((3,0,2,1,4,5,6,7,8),(6,3,4,2,5,4,3,2,1))):
        if z==3 and n!=25:continue
        d=R(n-9,2)+R(2*k*(9-k),9*m*m)
        floor=R(2,3) if z<7 and z!=3 else 1
        if z==7 and n==24:floor=R(3,5)
        if z==7 and (n==22 or n==23 and kind=='third'):floor=R(16,25)
        yield (3*d+R(2,3))*dn(R(1,2))*one-last-(d/2-R(10,9)-R(2*k,9*m))*X[9]-2*X[k]/m-floor
def third(s,F,radius):
    X,n=s.X,s.n
    N=n-1
    h=Form({-1:R(1)})
    a=h-X[1]/2
    def V(i):return (R(i,2)+2)*h+(2-R(i,4))*X[1]-(X[i+1]if i!=N else X[n-1]+X[n])
    U=V(N)
    c=[a-R(1,2),V(8)-1]
    if (11,)not in F:
        d=R(9*(n-9),2)+4
        yield c+[(3*d+R(2,3))*h-(d/2-R(1,9)-3)*X[9]-6*X[j]-4 for j in (n-1,n)]
        c+=[6*h-X[10],(10-N)*a+(N-9)*V(8)+2*U-4*h]
        if n==23:yield c
        else:
            for w in [U+R('.7')*a-2*up(R('.7')),V(19)+R('.3')*a-2*up(R('.3')),V(19)-1]:yield c+[w]
        return
    c.append(V(12)-1)
    Z=list(eights(s,X[n-1]+X[n],'radius'if radius else 'third'))
    if radius:
        assert (1,15)not in F
        c+=[V(13)-R(1,4),V(14)-R(1,2)]
        P=list(high(V,a,12,N,2,der=False))
        assert len(P)==9 and len(Z)==8
        def groups():
            if n==22:
                yield [],high(V,a,14,N,4,2)
                yield [],high(V,a,14,N,3,2,5)
            else:
                yield [],high(V,a,14,N,3,2)
                yield [],high(V,a,14,15,10,2)
            u=[V(15)-R(1,4)]
            yield u+[V(16)-R(1,2)],high(V,a,16,N,3,2)
            yield u,[V(17)-R(1,4)]
            if n==22:yield u,middle(a,U,V,8)
            else:
                yield u,high(V,a,20,N,2,delta=X[n-1]-X[n])
                yield u,square20(a,U,V)
        for y,R0 in groups():
            for x,p,r in product(Z,P,R0):yield c+y+[x,p,r]
    elif (1,15)not in F:
        for z in high(V,a,12,N,3):
            for extra in ([[k]for k in Z]if n==22 else [[]]):yield c+[z]+extra
    else:
        c.append(V(16)-1)
        for z in high(V,a,16,N,2):yield c+[z]
        if n==22:
            for z in middle(a,U,V,10):yield c+[z]
        else:
            for z in high(V,a,20,N,2,delta=X[n-1]-X[n]):yield c+[z]
            for z in square20(a,U,V):yield c+[z]
def middle(a,U,V,last):
    return [(2-d)*a+d*(U-a/2)/2+V(k)-1 for k in range(2,last+1)for d in [R(20-k,2)]]
def square20(a,U,V):
    return [-d*a+(d/2-2)*V(20)+2*U+V(k)-1 for k in range(2,8)for d in [R(20-k,2)]]

def fourth(s,F):
    X,n=s.X,s.n
    a=1-X[2]/2
    b=X[1]-X[2]/2
    t=a-2*b
    def V(i):return 1+3*X[2]/2+t+i*a/2-(X[i+2] if i!=n-2 else X[n]+X[n-1])
    if (10,) not in F:
        d=R(9*(n-8),2)+4
        yield [4-X[9]]
        yield [2*d+R(1,2)-4-(d/2-R(1,8)-3)*X[8]-6*X[k] for k in (n-1,n)]
    elif (1,1)not in F:
        yield [2*a-b]
        for k in range(n-8,n-1):yield [4*a-4*b+(k-2)*a/2+3*X[2]/2-X[k]]
    else:
        c=[V(8)-1]
        U=V(n-2)
        yield c+[(12-n)*a+(n-10)*V(8)+2*U-4]
        bands=([(12,13,6)]if n==22 else [])+[(m,n-2,2)for m in (12,16)]
        for m,k,h in bands:
            for y in high(V,a,m,k,h):yield c+[y]
        if n==23:
            for y in middle(a,U,V,10):yield c+[y]
        else:
            for k in range(3):
                if k:yield c+[k*U-a-t]
                for i in range(2,11 if k==2 else 7):
                    d=R(20-i,2)
                    yield c+[(2-k-d)*a+((k*k+d)/2-1)*U+V(i)-k*t-1]
def bare(s,F):
    n,X=s.n,s.X
    if (1,1)in F:
        yield [1+X[2]/2+(2*n)*(1-X[2]/2)-2*(X[n]+X[n-1]-X[2])-4]
        return
    pure=[k for k in range(5,19)if (k,)in F]
    spin=[k for k in (n-1,n)if (k,)in F]
    if not (pure or spin or any((k,k)in F for k in (n-1,n))):
        yield []
        return
    i=pure[0]-2 if pure else n-(8 if spin else 2)
    mark=(1,i-1)in F
    H=Form({-i:R(1)})
    a=H-X[i]/2
    z=(2*H+X[i])/i
    def disp(k,h):
        v=R(2*k*(i-k),i)*a*h
        t=X[k]-R(k,i)*X[i]
        return z+h*(v-2*t),v-t
    if not mark:
        tasks=[((58*i+50)//100,2)]if pure else [(8 if spin else 12,2)]
        if pure and i==8:tasks.append((7,3))
        if pure and i==9:tasks.extend([(8,4),(1,5)])
        for k,h in tasks:
            O,D=disp(k,h)
            yield [D]
            if not pure:yield [O+(2*a-2*up(2)if spin else 4*a-4)]
            elif i<5:
                for t in range(n-8,n-1):yield [O+R(t-i,2)*a-X[t]+X[i]-1]
            else:yield [O+(R(n-i,2)+4)*a-X[n]-X[n-1]+X[i]-4]
    elif pure:
        assert i==3 and n==22
        O=disp(2,1)[0]
        def V(k):return O+R(k,2)*a+X[3]-(X[3+k]if k!=19 else X[n]+X[n-1])
        c=[V(8)-1]
        yield c+[-9*a+11*V(8)+2*V(19)-4]
        for p,h in [(12,2),(16,1)]:
            for v in high(V,a,p,19,h):yield c+[v]
    else:
        assert len(spin)==1
        O=disp(i-6,1)[0]
        for k,m in [(2*n-1-spin[0],3),(spin[0],4)]+[(i+l,l)for l in range(6,2,-1)]:
            v=X[k]-X[i]/(2 if k>=n-1 else 1)
            yield [O+2*dot(v,v)*a/(m*m)-2*v/m-R(2,3)]

def empty(s):
    X=s.X
    for i,(v,c) in enumerate(zip(map(R,['.55','.68','.74']),map(R,['1.321','1.361','1.397'])),1):
        assert ((1+v*v)/(1-v*v))**2<2*i*c*c and 8*i*(1-v)**2>1
        for k,l,h in product(range(i),range(2),range(3)):
            q=R(k*(i-k),2*i)+R(l,2)
            B=R((h*i+k+l*i)**2,2*i)
            S=tuple(([k]if k else [])+[i]*h+[i+1]*l)
            if B+q>1 and not(h==2 and not q)and not(h<2 and S in s.W):
                assert B*(1-v*v)**2>(1-q)*(1+v*v)**2
        yield [dn(2*i)*v-X[i]]
    yield [4*dn(3)-2-X[2]-2*X[3]]
def signed(rows):
    # k<0 represents sqrt(-k/2), round only after like terms have combined.
    for row in rows:
        u=Form((i,v)for i,v in row.items()if i>=0)
        for k,v in row.items():
            if k<0:u+=v*(dn if v>=0 else up)(R(-k,2))
        yield u

def run(n):
    s=System(n)
    print('rank',n,s.tested,len(s.W))
    T=list(s.compatible())
    with (here/f'fork{n}.tsv').open('w')as f:
        def log(name,F,u):
            print(name,F,u,sep='\t',file=f)
        for kind,pivot,fn in [('third',3,lambda s,F:third(s,F,False)),('fourth',4,fourth),('halfradius',3,lambda s,F:third(s,F,True)),('bare',None,bare)]:
            proofs=book(kind)[n-22]
            stream=iter(proofs)
            counter=0
            hits=0
            for F in s.compatible(((pivot,),)if pivot else (),() if pivot else ((3,),(4,))):
                if kind=='halfradius' and ((11,)not in F or (1,15)in F):continue
                counter+=1
                if not pivot:
                    if not F and n==22:
                        for extra,h in zip(empty(s),book('empty'),strict=True):log('empty',F,energy(s.rows(F)+extra,h))
                        continue
                    u=trial(s.rows(F,True),True)
                    if u>M:
                        log('basic',F,u);continue
                base=s.rows(F)
                for extra in fn(s,F):
                    p=next(stream)
                    try:u=energy(base+list(signed(extra)),p)
                    except Exception:
                        print('failure',kind,F,hits,len(base),len(extra),p)
                        raise
                    log(kind,F,u)
                    hits+=1
            print(kind,counter,hits,'/',len(proofs),flush=True)
            assert hits==len(proofs)
        assert not any((3,)in f and (4,)in f for f in T)
        print('groups',len(T))
if __name__=='__main__':
    for n in [22,23]:run(n)
