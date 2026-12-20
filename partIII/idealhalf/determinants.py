"""Second check of double.json, using only integers.
Check when vertices become available, characterize new roots by pairings
instead of position formulas, and verify the final sum by Cramer's rule."""
from math import isqrt
from pathlib import Path
from collections import Counter
import json
if not __debug__:raise RuntimeError('Enable assertions')
R,V,S,F=json.loads(Path(__file__).with_name('double.json').read_text())
def ip(u,v):return sum(a*b for a,b in zip(u[1:],v[1:],strict=True))-u[0]*v[0]
def det(M):
    M=[list(r)for r in M]
    sign=d=1
    for j in range(len(M)-1):
        k=next((k for k in range(j,len(M))if M[k][j]),None)
        if k is None:return 0
        if k!=j:
            sign=-sign
            M[j],M[k]=M[k],M[j]
        a=M[j][j]
        for r in M[j+1:]:
            for i in range(j+1,len(M)):
                n=r[i]*a-r[j]*M[j][i]
                r[i],s=divmod(n,d)
                assert s==0
        d=a
    return sign*M[-1][-1]
assert len(R)==165 and all(ip(x,x)==8 and x[0]>=0 for x in R)
G=[[ip(x,y) for y in R]for x in R]
pairs=Counter(G[i][j]for i in range(len(R))for j in range(i))
assert set(pairs)=={-8,-4,0}
print('wall pairs',sorted(pairs.items()))
# With labels starting at 0 these are r_0,...,r_24 in the paper.
path=list(range(5,23))+[24,28,25,0,2,1,3]
at=[]
for v in V:
    assert v[0]>0 and ip(v,v)<0
    P=[ip(v,x)for x in R]
    assert max(P)==0
    ids=[i for i,z in enumerate(P) if not z]
    assert len(ids)==25 and det([R[i][1:] for i in ids])
    at.append(max(ids))
used=set()
for m,(B,k,tests) in enumerate(S,29):
    assert max(B)<m and min(B)>=0
    for trial in tests:
        for i,w in trial:
            assert w>=0
            if i>=0:
                assert at[i]<m
                used.add(i)
            else:assert -i<=m
    r=[B[j] for j in path]
    def long_end(t):
        return all(G[t][j]==(-4 if i==2 else 0) for i,j in enumerate(r))
    if k==23:
        assert long_end(m)
    else:
        x,=[i for i in range(m)if long_end(i)]
        vertical=[B[3],B[1]]+r[22:1:-1]+[x,B[6]]
        center={26:10,27:14}[k]
        assert all(G[m][j]==(-4 if i==center else 0) for i,j in enumerate(vertical))
assert used.union(F)==set(range(len(V)))
print('independent incidence and order checks',len(V),'vertices and',len(S),'additions')
A=[];b=[]
for i in F:
    u=V[i]
    z=isqrt(-ip(u,u))
    assert z*z==-ip(u,u)
    A.append(u[1:])
    b.append(u[0]-z)
t=list(range(24,-1,-1))
D=det(A)
if D<0:sgn=-1
else:sgn=1
D=abs(D)
n=[sgn*det(A[:i]+[t]+A[i+1:])for i in range(25)]
assert D>0 and min(n)>0
assert sum(x*y for x,y in zip(n,b))==70*D
assert [sum(x*y for x,y in zip(n,col))for col in zip(*A)]==[D*x for x in t]
assert sum(x*x for x in t)==4900
print('integer denominator',D,'minimum numerator',min(n))
print('final identity holds exactly')

