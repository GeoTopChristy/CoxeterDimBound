"""Affine forms in the basis 1,u,e1,...,eN,f; all arithmetic rational."""
from anchor import *

class V(dict):
    def __init__(self,x):
        if not isinstance(x,dict):x={0:Q(x)}
        super().__init__((i,Q(w))for i,w in x.items()if w)
    def __missing__(self,i):return Q(0)
    def __add__(self,t):
        b=V(t)
        return V({i:self[i]+b[i] for i in self.keys()|b.keys()})
    __radd__=__add__
    def __neg__(self):return self*-1
    def __sub__(self,t):return self+(-t)
    def __rsub__(self,t):return t+(-self)
    def __mul__(self,t):return V({i:a*t for i,a in self.items()})
    __rmul__=__mul__
    def __truediv__(self,t):return self*Q(1,t)
    def dot(self,t,n):
        return sum((a*t[i]*(2 if i<=n+1 else 1)for i,a in self.items()if i>1),Q(0))
    def norm(self,n):return self[1]**2+self.dot(self,n)
    def energy(self,n):
        assert all(0<=i<=n+2 for i in self)
        d=self.norm(n)
        assert self[0]>0 and self[0]**2>d>=0
        return int(10**9*self[0]**2//d)if d else 10**12

one,u,*e=[V({i:1})for i in range(28)]
def dn(x):return Q(isqrt((Q(x)*10**36)//1),10**18)
def up(x):return dn(x)+Q(1,10**18)

@cache
def frame(n):
    D=geo('D'+str(n))
    X=[V(0)]
    for j in range(n-2):X.append(X[-1]+e[j])
    x=X[-1]+e[n-2]
    X+=[(x-e[n-1])/2,(x+e[n-1])/2]
    assert all(a.dot(b,n)==D.C[i][j] for i,a in enumerate(X[1:])for j,b in enumerate(X[1:]))
    assert list(D.E)==[(i,i+1)for i in range(n-2)]+[(n-3,n-1)]
    return X

def core(st):
    n=rank(st.F[-1])
    D=geo(st.F[-1])
    X=frame(n)
    dirs=[x*up(1/d)for d,x in zip(D.D,X[1:],strict=True)]
    y,p=st.Y[-1],st.P[-1]
    T=[Q(a,M)-x for a,x in zip(y,dirs,strict=True)]
    T+=[Q(b,M)-(dirs[i]+dirs[j])/2 for b,(i,j)in zip(p,D.E,strict=True)]
    return n,X,T

def weights(T,a):
    ix=set()
    x=V(0)
    for i,w in a:
        assert type(i)==type(w)==int and w>0 and 0<=i<len(T) and i not in ix
        ix.add(i)
        x+=T[i]*w
    return x

def short(n,data):
    a=(1-u)/2
    r=2*(1+u)
    f=e[n]
    V0=[r+a*Q(i,2)-sum(e[:i])for i in range(n+1)]
    T=[-u]+[y-x for x,y in zip(e[:n-1],e[1:n])]
    T+=[-e[n-1]-e[n-2],u+e[0]+e[1]-1,V0[8]-1,
        4-2*e[0]-2*up(2),2-up(3)-f,V0[6]+a-2*f-1]
    # Additional alternatives represented in the short-wall data.
    alternatives=[(10-n)*a+(n-9)*V0[8]+2*V0[n]-2*up(2)]
    for i,j,r in [(12,n,2),(16,n,2)]+([(12,13,6)]if n==20 else []):
        p=Q(j-i,2)
        alternatives.append((r*p-1)*V0[i]+V0[j]-p*a)
        for k in range(2,11):
            q=Q(i-k,2)
            alternatives.append((2-r*p-q)*a+((r*r*p+q)/2-r-1)*V0[i]+r*V0[j]+V0[k]-1)
    alternatives.append(V0[n]-1 if n==20 else V0[n]+a/2-up(2))
    bound=[]
    for alt,arr in zip(alternatives,data,strict=True):
        assert all(type(w)==int and w>=0 for w in arr)and len(arr)==len(T)
        y=weights(T,[(j,w)for j,w in enumerate(arr)if w])+M*alt
        bound.append(y.energy(n))
    print('short',n,len(bound),min(bound))
    return bound

def ordinary(st,key):
    n,X,T=core(st)
    alpha=dn(Q2)-X[1]/2
    low=Q(317837,10**6)
    if key==7:T.append(Q(3354,10000)-u)
    elif key>=8:
        T.extend((low-u,2*dn(2)-1+8*alpha+X[1]-X[9]-2*up(6)*u))
    elif key==0:
        v=X[8]-X[13]*Q(21,13)+X[14]+2*u
        assert v.norm(n)==Q(80,13)+6
        T.extend((Q(34543,100000)-u,4*(dn(Q(1,26))-1)
                   +(v.norm(n)+4-Q(2,13))*(dn(26)-X[13])/2-2*v))
    else:
        r=1+key%2
        h=Q(17*(r-1),5)
        v=X[21]-X[1]/2+h*u
        assert v.dot(v,n)==10
        t=low if h else Q(41421,100000)
        T.extend((t-u,2*(dn(2)-r)+(v.norm(n)+r*r-2)*alpha-2*v))
    return weights(T,load('ordinary')[key]).energy(n)

def ordinary_cases(st,bad):
    s=st.F[1]
    n=rank(s)
    assert st.V()[1]>3*M//4
    if len(st.W)==1:
        w=st.W[0]
        assert w.a in (((),(n-2,)),((),(n-1,))) and w.h==Q(n-8,8)
        assert st.V()[1]+J(Q2)**2//M>M and 34<=min(bad)<=max(bad)<=42
        assert 34*w.h/60>Q4 and J(Q(8,n))>=({21:34543000,22:33540000}[n])
        if n==21:
            assert dn(Q(26*34,240))>up(Q(103,60))+Q2
            assert up(Q(26*43,240))<dn(Q(94,60))+1
        keys=[0 if n==21 else 7]
    else:
        assert n==21 and J(Q(1,3))>=31783700 and J(Q2)>=41421000 and dn(Q(3,2))>Q(6,5)
        H=[]
        for w in st.W:
            i,=w.a[1]
            assert w.a[0]==() and w.h==Q(i-1,2)
            H.append(i)
        k=[(2,17),(2,10),(2,10,17)].index(tuple(sorted(H)))
        keys=[2*k+1,2*k+2,k+8]
    return [(key,ordinary(st,key))for key in keys]
