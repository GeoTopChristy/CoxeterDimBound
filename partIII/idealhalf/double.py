"""D25 double configuration, in a finite maximum frame. No numerical solver.
The file supplies integer proposals only. See double.md for the geometry."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import json
if not __debug__:raise RuntimeError("Enable assertions")
walls,vertices,proof,last=json.loads(Path(__file__).with_suffix('.json').read_text())
assert len(walls)==len(proof)+29 and len(last)==25
assert all(len(w)==26 and all(type(x)==int for x in w)for w in walls+vertices)
def dot(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def inner(a,b):return dot(a,b)-2*a[0]*b[0]
def lin(*args):
    ks,vs=zip(*args)
    return tuple(dot(ks,col) for col in zip(*vs,strict=True))
def summ(L):return tuple(map(sum,zip(*L,strict=True)))
def sub(a,b):return tuple(x-y for x,y in zip(a,b,strict=True))
def mul(k,v):return tuple(k*x for x in v)
def D(r,i,j): # twice inverse Gram, numbering from zero
    a,b=sorted((i,j))
    return 4*(1+a) if b<r-2 else 2*(1+a) if a<r-2 else r-2*(a!=b)
def weight(r,i):return mul(F(1,2),summ(mul(D(len(r),i,j),x)for j,x in enumerate(r)))
# Doubled roots, in units sqrt(2) times the unit Lorentz vector.
e=[tuple(int(i==j)for i in range(26))for j in range(26)]
def root(a,*segments):
    l=[a]
    for x,n in segments:l.extend([x]*n)
    return tuple(l+[0]*(26-len(l)))
ordinary=[None]+[mul(2,sub(e[j+1],e[j]))for j in range(1,25)]+[mul(-2,summ(e[24:]))]
start=[ordinary[2],root(2,(2,3)),*ordinary[3:24],ordinary[25],ordinary[24],ordinary[1],
       root(6,(2,11)),root(8,(4,1),(2,14)),root(5,(3,1),(1,23),(-1,1))]
assert list(map(tuple,walls[:29]))==start
gram=[[inner(x,y)for x in start]for y in start]
assert all(gram[i][i]==8 and all(v in (0,-4) for v in gram[i][:i])for i in range(29))
def aff(S):
    assert len(S)==25
    edges=[(0,2),(1,2)]+[(j,j+1)for j in range(2,22)]+[(22,23),(22,24)]
    assert all(inner(x,y)==(8 if i==j else -4*int((i,j)in edges))for j,y in enumerate(S)for i,x in enumerate(S[:j+1]))
    return summ([S[0],S[1],mul(2,summ(S[2:23])),S[23],S[24]])
def frame(B,first):
    H=aff(B[:25])if first else summ([B[0],B[1],mul(2,summ(B[2:23])),B[23],B[24]])
    ids=[5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,24,28,25,0,2,1,3]
    r=[B[i]for i in ids]
    U=summ([mul(2,summ(r[:23])),r[23],r[24]])
    if first:
        assert all(inner(u,v)==(8 if i==j else -4*int(i+1==j and j<24 or (i,j)==(22,24)))
                   for j,v in enumerate(r)for i,u in enumerate(r[:j+1]))
        assert U==weight(r,0)
        assert [inner(H,x) for x in r]==[0]*19+[-4,-4]+[0]*4
    P=mul(F(2,9),lin((1,H),(F(1,2),weight(r,19)),(F(1,2),weight(r,20))))
    assert P[0]>0 and inner(P,P)==-16
    T=mul(F(1,2),sub(P,U))
    assert T[0]>0 and inner(T,T)==0
    X=lin((1,T),(-1,U),(2,r[0]),(1,r[1]))
    S=[B[3],B[1]]+r[22:1:-1]+[X,B[6]]
    if first:
        assert all(inner(P,v)==0 for v in r)
        assert (inner(P,B[4]),inner(U,B[4]),inner(weight(r,1),B[4]))==(-20,-12,-16)
        assert aff(S)==T
        assert all(inner(B[k],x)==(-4 if i==j else 0)for k,j in ((4,0),(5,24))for i,x in enumerate(S))
    # Reconstruct the two unit balls via squared horizontal distances.
    g=[lin((1,T),(-1,S[0]),(1,S[1])),lin((1,T),(-1,S[0]),(-1,S[1]))]
    for j in range(2,24):g.append(lin((1,g[-1]),(-2,S[j])))
    dist=[mul(4,summ([T,B[4]]))]
    for w in g:dist.append(lin((1,dist[-1]),(F(1,2),T),(-1,w)))
    assert dist[24]==mul(4,summ([T,B[5]]))
    b10,b14=[mul(F(1,2),sub(dist[j],T))for j in (10,14)]
    if first:
        C=S+[B[4],b10,b14,B[5]]
        assert [[inner(x,y)for x in C]for y in C]==gram
    W=weight(r[1:],23)
    a=lin((F(9,4),T),(F(1,4),U))
    K=lin((3,a),(-F(1,2),weight(r[1:],17)))
    if first:
        x=lin((F(7,4),T),(-F(1,4),U))
        assert inner(a,a)==-8 and inner(a,x)==0 and inner(x,x)==8
        assert inner(x,B[4])==-4 and inner(x,r[0])==-9
        assert all(inner(x,v)==inner(a,v)==0 for v in r[1:])
        assert inner(K,K)==0 and inner(K,B[4])==0 and inner(a,B[4])==-12
        assert inner(K,r[18])==-4 and inner(W,W)==96 and inner(W,B[4])==-48
    return (X,b10,b14),(T,U,W,K,dist)
scale=10**18
def down(x):return F(isqrt((scale**2*x)//1),scale)
def up(x):return down(x)+F(1,scale)
def upper(W,b): # [W]<=b. Encoding W=2*sqrt(2)*w. Row is (rhs, coefficients).
    return (F(W[0],2)-b*up(F(1,2)),)+mul(F(1,2),W[1:])
grid=[F(t,20)for t in [20,21,22,23,24,26,28,30,34,40]]
def cuts(j,T,U,W,K,d,upper=upper):
    if j!=23:
        i=8 if j==26 else 16
        yield upper(lin((15,d[i]),(2,d[24 if i==8 else 0]),(-14,T)),F(5657,1000))
        return
    yield upper(T,F(501,1000))
    yield upper(K,1)
    for a,b in zip(grid,grid[1:]):
        l=down(2+a*a)
        m=down(2+b*b)
        h=down(3/(2+b*b))
        bound=max(2*up(1-h*h),2-2*h+h*up(F(1,3)))
        yield upper(lin(((3*a+5*l)/4,T),((m-b)/4,U),(-1/(2*l),W)),bound)
def rank25(V):
    # Full rank modulo the prime 1009 implies full rank over the rationals.
    L=[a[1:]for a in V]
    for j in range(25):
        i=next(i for i in range(j,len(L))if L[i][j]%1009)
        L[i],L[j]=L[j],L[i]
        z=pow(L[j][j],-1,1009)
        for i in range(j+1,len(L)):
            t=L[i][j]*z%1009
            if t:L[i]=[(a-t*b)%1009 for a,b in zip(L[i],L[j])]
used={}
def vertex(i,m):
    assert type(i)==int and 0<=i<len(vertices)
    if i not in used:
        u=vertices[i];h=-inner(u,u)
        assert u[0]>0 and h>0
        inc=[x for x in walls[:m]if inner(u,x)==0]
        rank25(inc)
        assert all(inner(u,x)<=0 for x in walls[:m])
        used[i]=m
    assert used[i]<=m
    return vertices[i]
def known(i,m):
    assert type(i)==int
    if i<0:
        assert -i<=m
        return mul(-F(1,2),walls[-1-i])
    u=vertex(i,m)
    return mul(F(1,u[0]),(u[0]-up(-inner(u,u)),*u[1:]))
def solve(M,b):
    a=[list(map(F,row))+[F(t)]for row,t in zip(M,b,strict=True)]
    n=len(a)
    for j in range(n):
        i=next(i for i in range(j,n)if a[i][j])
        a[j],a[i]=a[i],a[j]
        a[j]=mul(1/a[j][j],a[j])
        for i in range(n):
            if i!=j:a[i]=sub(a[i],mul(a[i][j],a[j]))
    return [s[-1]for s in a]
def main():
    assert F(5657,1000)**2>32 and F(501,1000)>F(1,2)
    assert F(9,4)**2>25*F(3,4)/4
    assert F(7,4)**2<25*F(3,4)/4 # gamma(beta=1/2) in (0,1/2)
    assert F(3,2)**2<25*F(1,2)/4<4 # orthogonal beta=1
    stats={23:[],26:[],27:[]}
    for m,(ids,j,weights)in enumerate(proof,29):
        assert len(ids)==len(set(ids))==29 and all(type(i)==int and 0<=i<m for i in ids)
        assert j in stats
        B=[walls[i]for i in ids]
        assert [[inner(x,y)for x in B]for y in B]==gram
        new,data=frame(B,m==29)
        if j!=23:assert list(new[0])in walls[:m]
        assert list(new[(23,26,27).index(j)])==walls[m]
        assert walls[m]not in walls[:m]
        for case,(r,w)in enumerate(zip(cuts(j,*data),weights,strict=True)):
            assert all(type(c)==int and c>=0 for i,c in w)
            z=summ([r]+[mul(F(c,10**14),known(i,m))for i,c in w])
            gap=-inner(z,z)
            assert z[0]>0 and gap>0,(m,j,case,z[0],gap)
            stats[j].append(gap)
    for j,v in stats.items():
        print('root',j,'added',sum(k==j for _,k,_ in proof),'contradictions',len(v),'min gap x 10^12 floor',min(v)*10**12//1)
    # Exact boundary: the covector of a unit Euclidean vector is in the cone.
    P=[]
    for i in last:
        u=vertex(i,len(walls))
        h=isqrt(-inner(u,u))
        assert h*h==-inner(u,u)
        P.append((u[0]-h,*u[1:]))
    w=solve(list(zip(*[p[1:]for p in P])),range(24,-1,-1))
    assert min(w)>0
    assert summ(mul(c,p)for c,p in zip(w,P))==(70,*range(24,-1,-1))
    assert sum(a*a for a in range(25))==70**2
    print('verified',len(walls),'walls and',len(used),'finite vertices')
    print('final exact combination',len(w),'positive terms, minimum weight',min(w),'spatial norm squared',70**2)
if __name__=='__main__':main()

