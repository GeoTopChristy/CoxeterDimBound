"""Independent replay of all 405 certificates. Only Python stdlib.
The input lists of multipliers are shared, no input row or library is shared.
All Lorentz coordinates use the units sqrt(2) times the geometric vector.
"""
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
from itertools import combinations
from math import isqrt
import json
if not __debug__:raise RuntimeError('Enable assertions')
base=Path(__file__).resolve().parent
def add(*entries):
    return tuple(sum(F(c)*x for (c,_),x in zip(entries,coords))for coords in zip(*(v for c,v in entries),strict=True))
def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))-2*a[0]*b[0]
def e(j):
    return tuple(F(i==j)for i in range(23))
def prefix(j):
    return tuple(F(0<i<=j)for i in range(23))
def ver(x):
    return (-x[0],)+x[1:]
def solve(M,y):
    n=len(y)
    assert len(M)==n and all(len(r)==n for r in M)
    B=[list(map(F,r))+[F(c)]for r,c in zip(M,y)]
    for i in range(n):
        k=next(j for j in range(i,n)if B[j][i])
        B[i],B[k]=B[k],B[i]
        q=B[i][i]
        B[i]=[v/q for v in B[i]]
        for j in range(n):
            q=B[j][i]
            if j!=i and q:B[j]=[v-q*w for v,w in zip(B[j],B[i])]
    v=tuple(r[-1]for r in B)
    assert all(sum(p*q for p,q in zip(row,v))==z for row,z in zip(M,y))
    return v
def sqrt_interval(t):
    q=F(t)
    d=10**23
    m=isqrt(d*d*q.numerator//q.denominator)
    assert m*m<=d*d*q<(m+1)**2
    return F(m,d),F(m+1,d)
def gram_duals(block):
    G=[[dot(x,y)for y in block]for x in block]
    n=len(G)
    C=[solve(G,[i==j for i in range(n)])for j in range(n)]
    assert min(min(r)for r in C)>0
    return [G[i][i]*C[i][i]for i in range(n)]
def geom(kind):
    single=kind=='B'
    R={i:add((1,e(i+1)),(-1,e(i)))for i in range(1,22)}
    R[22]=add((-1,e(22)),(0 if single else -1,e(21)))
    R[23]=add((1,e(0)),(1,prefix(3)))
    R[24]=add((3,e(0)),(1,prefix(11)))
    herm=[(add((-2 if not single and i==20 else -1,R[i])),0)for i in range(1,25)]
    # End of the first cusp, in actual orthogonal coordinate directions.
    N=add((1,e(0)),(1,e(1)))
    Z=add((1,e(0)),(-1,e(1)))
    assert dot(N,Z)==-2
    def hor(i,sgn=1):
        a=add((1,prefix(i+1)),(-1,e(1)),(sgn-1 if i==21 else 0,e(22)))
        assert dot(a,a)==i and dot(a,N)==dot(a,Z)==0
        return a
    def lift(i):
        return add((1,Z),(1,hor(i)),(F(i,4),N))
    def move(i,j,r,h,sgn):
        # New origin N. Horizontal vector at the old origin is translated
        # to the hyperplane orthogonal to N and the new infinity P.
        P=lift(i)
        b=add((r,hor(j)),(h,hor(21,sgn)),(-r-h,hor(i)))
        g=add((1,b),(dot(P,b)/2,N))
        assert dot(P,g)==dot(N,g)==0
        A=add((1,N),(1,g),(dot(g,g)/4,P))
        assert dot(P,A)==-2 and dot(A,A)==0
        return A
    signs=[1] if single else [-1,1]
    def mean(a):
        return add(*[(F(1,len(a)),v)for v in a])
    def first(i,j,r,h):
        return (mean([move(i,j,r,h,y)for y in signs]),r)
    # E cusp. Construct affine sum, all simple walls, vertices and
    # coordinate shifts from incidences instead of using explicit Z_k.
    E=list(range(9,17))+[24]
    L=list(range(1,8))+[23]
    S=list(range(18,23))
    P=E+L+S
    assert all(dot(R[i],R[j])==0 for p,q in combinations([L,E,S],2)for i in p for j in q)
    assert gram_duals([R[i]for i in L])==[8,28,60,40,24,12,4,16]
    assert gram_duals([R[i]for i in S])==([2,4,6,8,5]if single else [2,4,6,F(5,2),F(5,2)])
    m=dict(zip(E,[2,4,6,5,4,3,2,1,3]))
    K=add(*[(m[i],R[i]) for i in E])
    assert K[0]==9 and dot(K,K)==0
    assert all(dot(K,u)==-{8:2,17:1}.get(i,0)for i,u in R.items())
    # Highest root of L aligned with the only allowed attachment.
    G=[[dot(R[i],R[j])for j in L]for i in L]
    mL=solve(G,[i==7 for i in L])
    assert mL==(2,4,6,5,4,3,2,3)
    U=add(*[(-a,R[i])for a,i in zip(mL,L)])
    assert dot(U,U)==2 and dot(U,R[8])==2 and dot(U,R[17])==0
    def with_gauge(v,t):
        return solve([ver(R[i]) for i in P]+[ver(t)],[v.get(i,0)for i in P]+[0])
    def at(k):
        a=with_gauge({k:-F(2,m[k])},e(0))
        assert dot(K,a)==-2
        b=add((1,a),(dot(a,a)/4,K))
        assert dot(K,b)==-2 and dot(b,b)==0 and dot(b,U)==0
        return b
    Q={k:at(k)for k in [9,13,16]}
    assert dot(Q[9],Q[16])==-2
    W={i:with_gauge({i:-F(2,a)},Q[9])for i,a in zip(L,mL)}
    assert W[7]==U
    assert [dot(W[i],W[i])/2 for i in [1,7,23]]==[2,1,F(16,9)]
    assert all(dot(w,U)==2 and dot(w,K)==0 and all(dot(w,q)==0 for q in Q.values())for w in W.values())
    V={j:with_gauge({j:-1 if single else -2},Q[9]) for j in ([22]if single else [21,22])}
    for j,v in V.items():
        assert v==add((1,prefix(22)),(-1,prefix(17)),(-2 if j==21 else 0,e(22)))
        assert dot(v,v)==5 and all(dot(v,y)==0 for y in [*W.values(),*Q.values(),K])
        for i in (18,19):
            w=with_gauge({i:-1},Q[9])
            assert dot(w,w)==dot(w,v)==i-17 and dot(w,R[17])==1
            assert all(dot(w,y)==0 for y in [*W.values(),*Q.values(),K])
    def sphere(k,i,s,j,h):
        d=add((s,W[i]),(h,V[j]))
        y=add((1,Q[k]),(1,d),(dot(d,d)/4,K))
        assert dot(y,y)==0 and dot(y,K)==-2
        assert dot(y,U)==2*s
        return y
    def H(k,i=7,s=0,h=2,q=0):
        v=mean([sphere(k,i,s,j,h)for j in V])
        return add((1,v),(F(q,2),K))
    for j in V:
        assert dot(R[17],sphere(13,7,0,j,1))==0
        x=sphere(16,7,0,j,2)
        assert dot(x,sphere(9,1,1,j,2))==-4
        for s in [2,F(223,100),F(12,5)]:assert dot(x,sphere(16,7,s,j,2))==-s*s
    short=[(sphere(13,7,0,j,1),F(1,2))for j in V]
    sq2=sqrt_interval(2)[1]
    tall=[(add((1,sphere(9,7,0,j,2)),(1,K)),2*sq2)for j in V]
    def lines(j,i0):
        # i0=20 for the D edge midpoint. At this point both signed
        # endpoints are interpolated on the new interval.
        pre=herm+[first(i0,j,1,2)]
        if single and i0==12:
            yield 'higher12',pre+short+[first(12,j,1,F(1207,500))]
            for i in (14,16,20):
                for t in range(4,9):
                    yield 'at'+str(i),pre+short+[first(i,t,1 if i==20 else 2,F(1207,500)if i==14 else 2)]
        else:yield 'one',pre+short
        for b,v in V.items():
            yield 'right'+str(b),pre+tall+[(add((1,v),(5,K)),0)]
            yield 'height'+str(b),pre+tall+[(add((1,sphere(9,7,0,b,2)),(F(1,2),K)),2)]
        yield 'unit',pre+tall+[(H(9,1,1),1)]
        yield 'top',pre+tall+[(H(9,k,F(12,5),q=2),2*sq2)for k in [1,23]]
        yield 'left',pre+tall+[(add((1,W[7]),(2,K)),0)]
        edges=[200,223,232,237,240]
        for a,b in zip(edges,edges[1:]):
            u=F(a,100)
            g=F(b,100)**2-4
            t=0 if a==200 else g
            bound=2 if not t else 2*sqrt_interval(t)[1]
            assert 0<g<2 and (g<=1 if a==200 else g/2+t/2<bound)
            yield 'gap'+str(a),pre+tall+[(H(16,7,u,q=t),bound)]
    return lines

def check(system,weights):
    # The product of each multiplier and the corresponding full-precision
    # row gives an inequality in u=sqrt(2)*x. Bound the combined constant
    # just once. No rounding of individual coordinates.
    coeff=[F(0)]*23
    rhs=F(0)
    for i,w in weights:
        assert type(i)==type(w)==int and 0<=i<len(system) and w>=0
        v,c=system[i]
        r=F(w,10**8)
        rhs-=r*c
        for k,z in enumerate(v):coeff[k]+=r*z
    rhs+=coeff[0]*sqrt_interval(2)[int(coeff[0]<0)]
    energy=rhs-sum(a*a for a in coeff[1:])/2
    assert energy>1
    return energy
def main():
    data=json.loads((base/'crag.json').read_text())
    for kind in 'BD':
        rows=geom(kind)
        used=Counter()
        margins=[]
        for i0 in (12,16,20):
          for p in range(4,9):
            for tag,system in rows(p,i0):
                if i0!=12:tag='step'+str(i0)+'.'+tag
                key=kind+'_'+str(used[tag])+'_'+tag
                w=data.pop(key)
                margins.append((check(system,w)-1,key))
                used[tag]+=1
        assert len(margins)==(225 if kind=='B'else 180)
        val,k=min(margins)
        print(kind,len(margins),'certificates, limiting row',k,'margin ppb',int(val*10**9))
    assert not data
    print('All 405 unrounded Lorentz systems passed')
if __name__=='__main__':main()
