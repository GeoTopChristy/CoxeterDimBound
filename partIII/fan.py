"""General angle B,D support enumeration at a finite maximum."""
from math import isqrt
from itertools import combinations,product
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
from idealhalf.path import M,down,J2,mean
if not __debug__:raise RuntimeError('Keep assertions enabled')
Z=10**14
def rad(a,b=1):
    h=isqrt(Z*Z*a//b)
    return h,h+int(h*h*b!=Z*Z*a)
def weights(kind,n,k):
    # sqrt(2) v=sum of t_j scaled by these coefficients
    a={3:(Z,Z),4:rad(2),5:((Z+rad(5)[0])//2,(Z+rad(5)[1]+1)//2),6:rad(3),90:(2*Z,2*Z)}
    from central import spectrum
    for m,l,h in spectrum():
        if m>=7:a[m]=(int(2*l*Z),int(2*h*Z))
    a[9]=(1878*Z//1000,2*Z)
    if kind=='D'and k>n-2:
        return {m:(x//2,(y+1)//2)for m,(x,y) in a.items()}
    if kind=='B'and k==n:
        return {m:(x*rad(2)[0]//(2*Z),-(-y*rad(2)[1]//(2*Z)))for m,(x,y) in a.items()}
    return a
class Fan:
    def __init__(self,kind,n):
        self.kind=kind;self.n=n
        self.R=R=range(1,n+1)
        self.B=kind=='B'
        self.edges=edges=[(i,i+1)for i in range(1,n-1 if self.B else n-2)]
        if not self.B:edges.extend([(n-2,n-1),(n-2,n)])
        def dot(i,j):
            if i==j==n-1 and kind=='D':return n
            if {i,j}=={n-1,n} and kind=='D':return n-2
            return min(i,j)
        self.A=A=[[dot(i,j)for j in range(n+1)]for i in range(n+1)]
        self.D=D=[A[i][i]for i in range(n+1)]
        self.K=K=[down(A[i][j]**2,D[i]*D[j])for i,j in edges]
        self.P=[mean(k)for k in K]
        self.G=[0]+[M-1-down((4 if not self.B else 2) if i>n-(1 if self.B else 2) else 1,2*D[i])for i in R]
        self.weights=[None]+[weights(kind,n,i)for i in R]
        self.cut={}
        assert all(A[j][k]*D[i]>=A[i][j]*A[i][k] for i in R for j in R for k in R)
        self.W=self.make()
        assert all(m!=9 for s in self.W for j,m in s)
    def make(self):
        n=self.n;A=self.A;D=self.D;R=self.R
        W={}
        def evaluate(S):
            lo,hi=zip(*(self.weights[i][m]for i,m in S))
            def calc(l):return sum(A[i][j]*x*y for (i,_),x in zip(S,l)for (j,_),y in zip(S,l))-2*Z*Z
            a,b=calc(lo),calc(hi)
            if b<=0:return None
            if a<=0:
                assert S==((1,4),)
                return None
            L=[sum(row[i]*x for (i,_),x in zip(S,lo))for row in A]
            U=[sum(row[i]*x for (i,_),x in zip(S,hi))for row in A]
            self.cut[S]=[self.endpoint(S,i)for i in range(n+1)]
            def price(i):
                z=rough(i)
                # Retained Schur complement test.
                def residual(u):
                    return sum((A[j][k]*D[i]-A[j][i]*A[k][i])*x*y for (j,_),x in zip(S,u) for (k,_),y in zip(S,u))
                X=2*D[i]*Z*Z
                h,h1=residual(lo),residual(hi)
                state=self.cut[S][i]
                if state==2:return self.G[i]
                if h>X:return z
                if state==1:return max(z,J2(a*D[i],a*D[i]+X-h))
                if h1==X and any(l!=i and m==9 for l,m in S):
                    return max(z,J2(a*D[i],a*D[i]+X-h))
                if h==X:y=self.G[i]
                else:
                    y=J2(a*D[i],a*D[i]+X-h)
                    if h1>=X:y=min(y,self.G[i])
                if h1>X:return z
                return max(z,y)
            def rough(i):
                y=L[i]**2;Y=U[i]**2
                if y>b*D[i]:return J2(a*D[i],Y)
                if Y<a*D[i]:
                    return min(J2(y,b*D[i]),M-1-down(b,2*Z*Z)+down(y,2*Z*Z*D[i]))
                e=self.G[i]
                if Y>a*D[i]:e=min(e,J2(a*D[i],Y))
                if y<b*D[i]:e=min(e,J2(y,b*D[i]),M-1-down(b,2*Z*Z)+down(y,2*Z*Z*D[i]))
                return e
            E=[0]+[price(i)for i in R]
            return a,b,L,U,E,{},lo,hi
        tested=0
        for e,(i,j)in enumerate(self.edges):
            S0=[]
            for l in R:
                for m,(a,b) in self.weights[l].items():
                    if all(a*a*(A[l][l]*D[h]-A[h][l]**2)<=2*D[h]*Z*Z for h in [i,j]):
                        S0.append((l,m))
            def emit(start,f,p,q):
                nonlocal tested
                for k in range(start,len(S0)):
                    l,m=S0[k]
                    if f and l==f[-1][0]:continue
                    c=self.weights[l][m][0]
                    def inc(h):return (D[l]*D[h]-A[l][h]**2)*c*c+2*c*sum(self.weights[u][v][0]*(A[u][l]*D[h]-A[u][h]*A[l][h])for u,v in f)
                    x,y=p+inc(i),q+inc(j)
                    if x>2*D[i]*Z*Z or y>2*D[j]*Z*Z or (x==2*D[i]*Z*Z and y==2*D[j]*Z*Z):continue
                    s=f+((l,m),)
                    tested+=1
                    data=W.get(s) or evaluate(s)
                    if data and not (self.cut[s][i]==self.cut[s][j]==2):
                        E=data[4]
                        t=max((E[i]+E[j])//2,(M+self.K[e])*max(E[i],E[j])//(2*M))
                        if t<self.P[e]:
                            data[5][e]=t
                            W[s]=data
                    emit(k+1,s,x,y)
            emit(0,(),0,0)
        self.tested=tested
        return W
    def endpoint(self,S,i):
        if not i:return 0
        A=self.A;d=A[i][i]
        T=[(j,m)for j,m in S if j!=i]
        if not T:return 1
        if len(T)==1:
            j,m=T[0]
            if m in (3,4,6,90):
                v=lam2(self,j)*{3:1,4:2,6:3,90:4}[m]*(A[j][j]*d-A[j][i]**2)
                return 1 if v<2*d else 2 if v==2*d else -1
        def val(n):
            return sum((A[j][k]*d-A[j][i]*A[i][k])*self.weights[j][m][n]*self.weights[k][u][n]for j,m in T for k,u in T)
        y=2*d*Z*Z
        if val(1)<y or (val(1)==y and any(m==9 for j,m in T)):return 1
        if val(0)>y:return -1
        if val(0)==val(1)==y:return 2
        return 0
    def compatible(self,s,t):
        for i in self.R:
            a,b=self.cut[s][i],self.cut[t][i]
            if a>0 and b>0:
                if 1 in (a,b):return False
                if any(self.A[j][k]*self.D[i]!=self.A[i][j]*self.A[i][k] for j,m in s for k,u in t):return False
        a,b,l,h=self.W[s][:4]; c,d,_,_,_,_,lo,hi=self.W[t]
        L=isqrt(a*c)-sum(h[i]*x for (i,_),x in zip(t,hi))
        U=isqrt(b*d)+1-sum(l[i]*x for (i,_),x in zip(t,lo))
        if L<=0<=U:return True
        for m,(x,y)in self.weights[1].items():
            if L<=y*Z and U>=x*Z:return True
        return U>=2*Z*Z
def name(s):
    return '.'.join(str(i)+('/'+('p' if m==90 else 'h' if m==9 else str(m)) if m!=3 else '')for i,m in s)


# Columns refer to X_i=sqrt(2) x.t_i (always positive).
def low(x):
    x=Q(x)
    return Q(rad(x.numerator,x.denominator)[0],Z)
def high(x):
    x=Q(x)
    return Q(rad(x.numerator,x.denominator)[1],Z)
def row(u,b):
    a=tuple((i,-(-v*M//1))for i,v in sorted(u.items())if i and v)
    return a,b*M//1
def lam2(f,i):
    if f.B:return Q(1,2) if i==f.n else Q(1)
    return Q(1,4) if i>=f.n-1 else Q(1)
def sector(f,i):
    # Normalization N=p-u_i, height of p is 1.
    A=f.A;D=f.D;n=f.n
    d=2*lam2(f,i)*D[i]
    def r(j):return Q(A[i][j],D[i])
    def proj(j,k):return A[j][k]-r(j)*A[i][k]
    return d,r,proj
def radii(f,s):
    # For a homogeneous support, V=sqrt(2)*v is sqrt(q) times an exact vector.
    if any(m not in (3,4,6,90) for j,m in s):return
    U={j:lam2(f,j)*{3:1,4:2,6:3,90:4}[m]for j,m in s}
    q=next(iter(U.values()))
    w={j:low(d/q)for j,d in U.items()}
    if not all(w[j]**2*q==d for j,d in U.items()):return
    A=f.A
    a=(sum(A[j][k]*x*y for j,x in w.items()for k,y in w.items())*q-2)/2
    assert a>0
    for i in f.R:
        t=sum(A[i][j]*x for j,x in w.items())
        if t*t*q!=2*f.D[i]*a:continue
        d,r,proj=sector(f,i)
        V={j:sum(proj(j,k)*v for k,v in w.items())for j in f.R if j!=i}
        B={j:a/(q*o*o)for j,o in V.items()if o}
        H=max([a]+[x/lam2(f,j)for j,x in B.items()])
        assert H>=d/4
        yield i,H,B
def caprow(f,i,H,B):
    # B[j]=w_j^2 for simultaneous displacements from distinct factors.
    d,r,proj=sector(f,i)
    assert all(not proj(j,k)for j in B for k in B if j!=k)
    L=sum(2*w*proj(j,j)for j,w in B.items())
    g0=L-1-2*sum(high(d*w/lam2(f,i))*r(j) for j,w in B.items())
    g1=L-1-2*sum(low(d*w/lam2(f,i))*r(j) for j,w in B.items())
    T=high(min(4*H,max(abs(g0),abs(g1))))
    I=2*high(min(w/lam2(f,j) for j,w in B.items()))
    if g0>0:I=min(I,g1/low(d))
    elif g1<0:I=Q(0)
    # a=1-y_i lies in [0,1/sqrt(d)]; chord envelope C0-C1*a
    C0=max(I,2*T)
    u=min(T,high(d))
    Cr=max(I,2*u-u*u/high(d))
    C1=max(Q(0),(C0-Cr)*low(d))
    x={j:2*high(w)for j,w in B.items()}
    a=L+C1-1
    x[i]=max(a*low(Q(1,2*f.D[i])),a*high(Q(1,2*f.D[i])))-2*sum(low(w)*r(j)for j,w in B.items())
    return row(x,1+L-C0+C1)
def term(f,s):
    a,b,L,U,E,P,lo,hi=f.W[s]
    yield row({j:-Q(v,Z)for (j,_),v in zip(s,lo)},-2*high(Q(b,2*Z*Z)))
    for i,H,B in radii(f,s):
        for j,w in B.items():yield caprow(f,i,H,{j:w})
def chamber(f):
    n=f.n
    if f.B:
        for j in range(1,n):yield row({j:2,j+1:-1,j-1:-1},0)
        yield row({n:1,n-1:-1},0)
    else:
        for j in range(1,n-2):yield row({j:2,j+1:-1,j-1:-1},0)
        yield row({n-2:4,n-3:-2,n:-1,n-1:-1},0)
        for j in (n-1,n):yield row({j:1,n-2:-1},0)


def endings(f,i,U):
    # One unused component, or none. U is set of used nodes.
    d,r,P=sector(f,i)
    J=[j for j in f.R if j!=i and j not in U]
    assert all(P(j,k)==0 for j in J for k in U)
    if not J:return []
    if not all(P(j,k)>0 for j in J for k in J):return None
    L=[]
    # cycle or single
    for j in J:
        for m,q in [(3,Q(1)),(4,Q(2)),(6,Q(3)),(90,Q(4))]:
            z=lam2(f,j)*q
            if P(j,j)*z==2:L.append((((j,m),),z,{j:Q(1)}))
    if len(J)>1:
        for j,k in combinations(J,2):
            z=lam2(f,j)
            if z==lam2(f,k) and (P(j,j)+P(k,k)+2*P(j,k))*z==2:L.append((((j,3),(k,3)),z,{j:Q(1),k:Q(1)}))
    R=[]
    for s,q,u in L:
        a=q*sum(f.A[i][j]*x for j,x in u.items())**2/(2*f.D[i])
        assert a>0
        V={j:a/(q*sum(P(j,k)*x for k,x in u.items())**2)for j in J}
        H=max([a]+[x/lam2(f,j)for j,x in V.items()])
        assert H>=d/4
        R.append((s,a,H,V))
    assert R
    return R
def scalefloor(f,i,H):
    return row({i:high(Q(1,2*f.D[i]))},1-high(1/(4*H)))
def plan(f,s,i,H,U):
    d,r,P=sector(f,i)
    L=endings(f,i,U)
    if L is None:return None
    if not L:return [(None,[scalefloor(f,i,H)])]
    # d>=4 for H comparison
    if d<4:return None
    if d!=2*i or i>f.n-2:return None
    def pts(A,B,h,known):
        T=[scalefloor(f,i,h)]
        # use all single shifts and the farthest combined positions
        def select(X):
            return sorted(X,key=lambda j:X[j]*P(j,j),reverse=True)[:3]
        for k in select(A)+[None]:
            for j in select(B)+[None]:
                if k==None and j==None:continue
                x={v:w for v,w in [(k,A.get(k)),(j,B.get(j))]if v!=None}
                if known:T.append(caprow(f,i,h,x))
                elif j!=None:
                    # chord for arbitrary R<=2 sqrt(H)
                    T.append(loose(f,i,H,x))
        return T
    result=[]
    for t,a,G,V in L:
        result.append((t,pts(U,V,min(H,G),True)))
        b=(1+low(d/(4*a)))**2
        result.append((None,pts(U,{j:b*y for j,y in V.items()},min(H,b*G),False)))
    return result
def loose(f,i,h,B):
    d,r,P=sector(f,i)
    L=sum(2*w*P(j,j) for j,w in B.items())
    C0=4*high(h)
    # actual minimum may be higher than h in unknown completion, bound R needs known h 
    C1=max(Q(0),(C0-high(d))*low(d))
    x={j:2*high(w)for j,w in B.items()}
    a=L+C1-1
    x[i]=max(a*low(Q(1,2*f.D[i])),a*high(Q(1,2*f.D[i])))-2*sum(low(w)*r(j)for j,w in B.items())
    return row(x,1+L-C0+C1)


def spinplan(f,i,H,U):
    # D_n, i=n-2; one isolated root already paired with a parallel wall.
    if f.B or i!=f.n-2 or len(U)!=1 or min(U)<i+1:return None
    J=next(j for j in [f.n-1,f.n] if j not in U)
    d,r,P=sector(f,i)
    assert d==2*i and H==d/4 and len(U)==1
    assert 2*lam2(f,J)*P(J,J)==1
    for k in range(1,i):
        for a,b in product([1,2,3],repeat=2):
            assert 2*P(k,k)*Q(a,4)+Q(b,4)!=1
    # Left chain must close independently. Since H=d/4, minimum is known.
    L=endings(f,i,{**U,J:0})
    assert len(L)==1
    t,a,G,V=L[0]
    assert t==((1,3),(i-1,3)) and a==G==H
    out=[]
    for tag,mult in [(t,1),(None,4)]:
        rows=[]
        for j in range(1,i):
            for Y in ({},U):
                B={**Y,j:V[j]*mult}
                rows.append(caprow(f,i,H,B)if tag else loose(f,i,H,B))
        out.append((tag,rows))
    return out


def paircaps(f,i,H,B,t):
    # additional sphere u, off the cusp
    a,b,L,U,_,_,lo,hi=f.W[t]
    d,r,P=sector(f,i)
    al=low(Q(a,2*Z*Z));ah=high(Q(b,2*Z*Z))
    loR=al-Q(U[i],Z)*high(Q(1,2*f.D[i]))
    hiR=ah-Q(L[i],Z)*low(Q(1,2*f.D[i]))
    if loR<=0:return
    assert all(not P(j,k)for j in B for k in B if j!=k)
    N=sum(2*w*P(j,j)for j,w in B.items())
    dl=2*(al-sum(high(w)*P(j,k)*Q(y,Z)for j,w in B.items()for (k,_),y in zip(t,hi)))
    du=2*(ah-sum(low(w)*P(j,k)*Q(y,Z)for j,w in B.items()for (k,_),y in zip(t,lo)))
    g0=N-1+min(dl/loR,dl/hiR)
    g1=N-1+max(du/loR,du/hiR)
    T=high(min(4*H,max(abs(g0),abs(g1))))
    I=2*high(min(w/lam2(f,j)for j,w in B.items()))
    if g0>0:I=min(I,g1*hiR)
    elif g1<0:I=Q(0)
    C0=max(I,2*T)
    u=min(T,high(d))
    Cr=max(I,2*u-u*u/high(d))
    C1=max(Q(0),(C0-Cr)*low(d))
    x={j:2*high(w)for j,w in B.items()}
    a=N+C1-1
    x[i]=max(a*low(Q(1,2*f.D[i])),a*high(Q(1,2*f.D[i])))-2*sum(low(w)*r(j)for j,w in B.items())
    if C0>=4*high(H) and C1<=0:return
    return row(x,1+N-C0+C1)
@lru_cache(None)
def allcaps(f,s,t):
    Qs=[]
    for i,H,B in radii(f,s):
        for j,w in B.items():
            z=paircaps(f,i,H,{j:w},t)
            if z:Qs.append(z)
    return Qs
@lru_cache(None)
def addboth(f,s,t,u):
    rows=[]
    for i,H,B in radii(f,s):
        for j,G,C in radii(f,t):
            if i!=j:continue
            assert set(B).isdisjoint(C)
            for k,x in B.items():
                for l,y in C.items():
                    r={k:x,l:y}
                    if u:res=paircaps(f,i,min(H,G),r,u)
                    else:res=caprow(f,i,min(H,G),r)
                    if res:rows.append(res)
    return rows
def compound(f,F):
    rows=[]
    for s,t in combinations(F,2):
        rows+=allcaps(f,s,t)+allcaps(f,t,s)
        D=addboth(f,s,t,None)
        if D:
            rows+=D
            for u in F:
                if u not in [s,t]:rows+=addboth(f,s,t,u)
    return rows


# Directed lower and upper intervals on the 10^-14 grid.
class I:
    def __init__(self,x,y=None):
        if isinstance(x,I):self.l,self.h=x.l,x.h;return
        if y==None:
            self.l=x*Z//1;self.h=-(-x*Z//1)
        else:self.l=x;self.h=y
        assert self.l<=self.h
    def __neg__(self):return I(-self.h,-self.l)
    def __add__(self,b):
        b=I(b)
        return I(self.l+b.l,self.h+b.h)
    __radd__=__add__
    def __sub__(self,b):return self+-I(b)
    def __rsub__(self,b):return -self+I(b)
    def __mul__(self,b):
        b=I(b)
        u=[x*y for x in (self.l,self.h)for y in (b.l,b.h)]
        return I(min(u)//Z,-(-max(u)//Z))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=I(b)
        assert b.l>0
        return self*I(Z*Z//b.h,-(-Z*Z//b.l))
    def __rtruediv__(self,b):return I(b)/self
    def sqrt(self):
        assert self.h>=0
        return I(isqrt(max(0,self.l)*Z),isqrt(self.h*Z)+1)
    @property
    def low(self):return Q(self.l,Z)
    @property
    def high(self):return Q(self.h,Z)
@lru_cache(None)
def getwall(f,s):
    a,b,L,U,*_=f.W[s]
    A=I(0) if not a else I(isqrt(a//2),isqrt(b//2)+1)
    B=[None]+[I(L[i],U[i])/I(2*f.D[i]).sqrt()for i in f.R]
    return A,B
def dist(f,i):
    return I(lam2(f,i)*2*f.D[i]).sqrt()
@lru_cache(None)
def moves(f,s):
    A,B=getwall(f,s)
    V={}
    for i in f.R:
        if B[i].l<=A.h:continue
        t=A/B[i]
        if (t*t).h>=Z:continue
        D=(1-t*t).sqrt()
        for j in f.R:
            if j==i or B[j].h>=A.l:continue
            K=f.A[i][j]/I(f.D[i]*f.D[j]).sqrt()
            w=B[j]/B[i]
            L=(w-t*t*K)/(D*D)
            N=(1-K*K+(L-K)*(L-K)*D*D).sqrt()
            p=t/(dist(f,i)*D)
            r=L/(dist(f,i)*N)
            V[i,j]=t,D,L,K,N,p,r
    return V
@lru_cache(None)
def second(f,s,u=None):
    if u==s:return []
    R=[]
    for (i,j),(t,D,L,K,N,p,r) in moves(f,s).items():
        if u==None:y,z=p,r
        else:
            A,B=getwall(f,u)
            y=(A-t*B[i])/D
            z=(B[j]-L*B[i]+A*t*(L-K))/N
        if z.l<=0 or y.l<=0:continue
        if y.l>z.h:
            v=z/y
            c=min((1/(dist(f,j)*N)).high,(p-r).high,(y-z).high)
            T=(1-v*v).sqrt()
            b=max(T.high,(1-v+v*c).high)
        elif z.l>y.h:
            v=y/z
            b=(1-v*v).sqrt().high
        else:continue
        U=(t/D-v*L/N)/I(2*f.D[i]).sqrt()
        V=v/N/I(2*f.D[j]).sqrt()
        b=(1/D-v*t*(L-K)/N).low-b
        R.append(row({i:U.high,j:V.high},b))
    return R


def extra_scale(f,s):
    out=[]
    for i in f.R:
        if f.cut[s][i]!=2:continue
        if i==1:
            out.append(scalefloor(f,i,max(Q(1,2),Q(f.W[s][0],2*Z*Z))))
        if i in [2,3,4] and s==((i,3),(i+1,4)):
            # right component height >=A; left completed separately
            d,r,P=sector(f,i)
            U={j:0 for j in f.R if j>i}
            opt=[]
            for t,a,H,V in endings(f,i,U):
                assert t in f.W
                if not f.compatible(s,t):continue
                opt.append(H)
            H0=min(opt+[d,Q(f.W[s][0],2*Z*Z)])
            out.append(scalefloor(f,i,H0))
    return out
def strong(f,F):
    rows=[]
    for s in F:
        rows+=extra_scale(f,s)
        rows+=second(f,s)
        for t in F:
            if t!=s:rows+=second(f,s,t)
    return rows


class Lower:
    def __init__(self,f,gen=term):
        self.f=f
        self.term={s:list(gen(f,s))for s in f.W}
        self.C=list(chamber(f))
        self.Y=[None]+[row({j:high(Q(1,2*f.D[j]))},0)[0] for j in f.R]
        self.P=[row({j:high(Q(1,2*f.D[j]))/2 for j in e},0)[0] for e in f.edges]
    def rows(self,chosen,live,extra=()):
        f=self.f
        E=[0]*(f.n+1);P=f.P.copy()
        R=[]
        for s in chosen:
            E=[max(x,y)for x,y in zip(E,f.W[s][4])]
            R+=self.term[s]
        for s in chosen+live:
            for i,x in f.W[s][5].items():P[i]=min(P[i],x)
        G=[(self.Y[i],E[i])for i in f.R if E[i]>0]
        G+=[(self.P[k],P[k])for k,(i,j)in enumerate(f.edges)if E[i]+E[j]<2*P[k]]
        return G+R+list(extra)+self.C

class Engine(Lower):
    def __init__(self,f):
        super().__init__(f)
        self.opts={}
        for s in f.W:
            self.opts[s]=[]
            for i,H,U in radii(f,s):
                plans=plan(f,s,i,H,U) or spinplan(f,i,H,U)
                if plans:
                    if len(plans)==1:
                        self.term[s]+=plans[0][1]
                    else:
                        assert all(t in f.W or t==None for t,r in plans)
                        self.opts[s].append(plans)

def exact(f,rows,res):
    T=[0]*(f.n+1)
    L=0
    for i,w in res:
        assert type(i)==int and 0<=i<len(rows) and type(w)==int and w>=0
        X,b=rows[i]
        L+=w*b
        for j,t in X:T[j]+=w*t
    S=M*10**8
    return 2*S*L-sum(w*v*f.A[i][j] for i,w in enumerate(T)if w for j,v in enumerate(T)if v)>=(2*S*S)
def limits(eng,F,W):
    sets=[]
    for s in F:
        for conditions in eng.opts[s]:
            # union of columns possible from completion of one component
            forced=[R for t,R in conditions if t in F]
            if forced:
                # two actual zero supports would both have to be the unique completion
                sets.append(forced)
            else:sets.append([R for t,R in conditions if t is None or t in W])
    return sets

def rootorder(f):
    return sorted(f.W,key=lambda u:sum(f.P[k]-v for k,v in f.W[u][5].items()),reverse=True)

import json
from pathlib import Path
root=Path(__file__).resolve().parent

def census(f,W0,ok):
    @lru_cache(None)
    def count(W):
        if not W:return 1
        s,*L=W
        return count(tuple(t for t in L if t in ok[s]))+count(tuple(L))
    return count(tuple(W0))
def prepare(eng,F,W):
    R=eng.rows(F,W)
    sets=limits(eng,F,W)
    assert all(sets)
    R+=sum([r[0] for r in sets if len(r)==1],[])
    sets=[r for r in sets if len(r)>1]
    return R,sets
def graph(f):
    W0=rootorder(f)
    ok={s:{t for t in W0 if t!=s and f.compatible(s,t)}for s in W0}
    assert all(s in ok[t] for s in W0 for t in ok[s])
    return W0,ok
def verify(kind,n,write=False):
    tag=kind+str(n)
    f=Fan(kind,n);eng=Engine(f)
    W0,ok=graph(f)
    src=json.loads((root/('fan'+tag+'.json')).read_text(encoding='utf-8-sig'))
    assert list(map(name,W0))==src['order']
    counts=Counter();survivors=[]
    def check(R,items):
        counts['integer']+=1
        assert exact(f,R,items)
    def go(F,W,node):
        code,*children=node
        counts[code]+=1
        if code=='split':
            assert W and len(children)==2
            s,*L=W
            go(F+[s],[t for t in L if t in ok[s]],children[0])
            go(F,L,children[1])
            return
        if code=='keep':
            assert not W and not children
            survivors.append(F)
            return
        R,sets=prepare(eng,F,W)
        if code=='base':
            assert len(children)==1
            check(R,children[0])
        elif code=='one':
            idx,*C=children
            assert type(idx)==int and 0<=idx<len(sets)
            g=sets[idx]
            assert len(g)==len(C)
            for r,c in zip(g,C):check(R+r,c)
        elif code=='all':
            assert not W
            R+=compound(f,F)+strong(f,F)
            cases=list(product(*sets))
            assert len(cases)==len(children)
            for r,c in zip(cases,children):check(R+sum(r,[]),c)
        else:raise ValueError(code)
    go([],W0,src['proof'])
    assert counts['split']+1==sum(counts[k]for k in ('base','one','all','keep'))
    def bucket(F):
        if ((3,3),)in F:return 'c3'
        if ((4,3),)in F:return 'c4'
        if ((5,3),)in F:return 'c5'
        return 'other'
    C=Counter(bucket(F)for F in survivors)
    for F in survivors:
        assert sum(((k,3),) in F for k in (3,4,5))<=1
        if bucket(F)=='c5':assert ((1,6),) in F
        if kind=='B':
            assert bucket(F)!='other'
            if bucket(F)=='c4':assert ((1,90),)in F
    print(tag,'enumerated',f.tested,'listed',len(W0),'compatible subsets',census(f,W0,ok))
    print(' proofs',sorted(counts.items()))
    print(' survivors',len(survivors),sorted(C.items()))
    dest=root/('fan'+tag+'.tsv')
    out='group\twalls\n'+''.join(bucket(F)+'\t'+('+'.join(map(name,F))or 'empty')+'\n' for F in survivors)
    if write:dest.write_bytes(out.encode('ascii'))
    else:assert dest.read_bytes()==out.encode('ascii')
    for fn in [allcaps,addboth,getwall,moves,second]:fn.cache_clear()
if __name__=='__main__':
    import sys
    for typ in 'BD':
        for n in [22,23]:verify(typ,n,'--tables' in sys.argv)
