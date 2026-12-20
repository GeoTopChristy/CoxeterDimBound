"""Check the active mixed and pure displacements from the old roots."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from collections import Counter
import truss as t
from arcverify import scalar,plus,up
def lower(x):
    y=up(x)
    return y if y*y==x else y-Q(1,10**24)
def rad(x):
    a=isqrt(x.numerator);b=isqrt(x.denominator)
    assert a*a==x.numerator and b*b==x.denominator
    return Q(a,b)
def scale(a,x):return [a*u for u in x]
@lru_cache(None)
def raw(f):
    n=f.n
    e=[[int(j==i) for j in range(n)] for i in range(n)]
    A=[plus(e[i],e[i+1],-1)for i in range(n-1)]
    A.append(e[-1]if f.B else plus(e[-2],e[-1]))
    T=[[int(i<j)-int(not f.B and j==n-1 and i==n-1)for i in range(n)]for j in f.R]
    for i,a in enumerate(A):
        assert all(scalar(a,u)==(scalar(a,T[i])if j==i else 0)for j,u in enumerate(T))
        assert Q(scalar(a,a),scalar(a,T[i])**2)==2*t.ff.lam2(f,i+1)
    return [None]+A,[None]+T

oldr=t.knownrays
oldc=t.ff.caprow
stats=Counter()
@lru_cache(None)
def directions(f,k,m,q):
    L=oldr(f,k,m,q)
    if not L:return L
    A,T=raw(f)
    p=Q({3:1,4:2,6:3}[m]*scalar(A[k],A[k]),4*scalar(A[k],T[k])**2)
    h=p*scalar(T[k],T[k])+Q(q,24)-1
    for i,B in L:
        x=T[i];d=scalar(x,x);r=Q(scalar(T[k],x),d)
        assert p*d*r*r==h
        c=plus(T[k],x,-r)
        assert scalar(c,c)*p+Q(q,24)==1
        assert set(B)=={j for j in f.R if scalar(c,T[j])}
        for j,v in B.items():
            assert rad(2*d*v)*scalar(c,T[j])==d*r
        stats['mixed rays' if q else 'pure rays']+=1
    return L
@lru_cache(None)
def test(f,i,items,co,b):
    A,T=raw(f)
    d=scalar(T[i],T[i])
    R2=Q(d*scalar(A[i],A[i]),scalar(A[i],T[i])**2)
    V=[0]*f.n
    K=0
    for j,w in items:
        a=rad(2*d*w)
        b0=Q(scalar(T[j],T[i]),d)
        V=plus(V,scale(a,plus(T[j],T[i],-b0)))
        K+=2*a*b0
    assert scalar(V,T[i])==0
    assert {j for j in f.R if j!=i and scalar(A[j],V)}==set(dict(items))
    dist=[Q(scalar(A[j],V)**2,d*scalar(A[j],A[j]))for j,_ in items]
    assert dist==[w/t.ff.lam2(f,j) for j,w in items]
    C=plus(scale(Q(d,scalar(A[i],T[i])),A[i]),T[i],-1)
    assert scalar(C,C)==d*(R2-1)
    X=plus(C,V)
    D=Q(scalar(V,V),d)
    g=Q(scalar(X,X),d)-R2
    assert D==sum(Q(2*w)*(scalar(T[j],T[j])-Q(scalar(T[j],T[i])**2,d))for j,w in items)
    assert g==D-1-K
    a=dict(co)
    assert set(a)<=set(dict(items))|{i}
    for j,w in items:assert a[j]>0 and Q(a[j],t.M)**2>=4*w
    i2=0 if g<0 else min(dist)*4
    if g>0:i2=min(i2,g*g/R2)
    # Recover the affine upper bound in eta at both endpoints.
    c=Q(a.get(i,0),t.M)
    U=K+c*(lower(2*d)if c>0 else up(2*d))
    assert U+2-Q(b,t.M)>=up(max(i2,4*abs(g)))
    F=U+2-Q(b,t.M)
    G=F*(lower(R2)if F>0 else up(R2))-U+D-1
    S=min(R2,abs(g))
    assert G>=max(up(i2*R2),2*up(S*R2)-S),(f.kind,f.n,i,items,g,G)
    stats['points']+=1
    stats['double']+=int(len(items)==2)
    stats['tangent']+=int(not g)
    return abs(g)
def check(f,i,H,B):
    co,b=oldc(f,i,H,B)
    assert 4*H>=test(f,i,tuple(B.items()),co,b)
    return co,b
if __name__=='__main__':
    t.knownrays=directions;t.ff.caprow=check
    try:t.verify()
    finally:t.knownrays=oldr;t.ff.caprow=oldc
    print(dict(stats))
