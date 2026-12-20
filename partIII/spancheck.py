"""Repeat both batches with exact scaled-root Gram products."""
import span,brace
import trusscheck as t
import pivotcheck as p
from functools import lru_cache
from fractions import Fraction as Q
@lru_cache(None)
def simple(f):
    a,G=p.matrix(f.kind,f.n)
    C=p.inv(f.kind,f.n,-1)
    assert f.scaling[1:]==a
    e=[[Q(i==j)for j in range(f.n)]for i in range(f.n)]
    for i,x in enumerate(G):
        assert f.A[i+1][1:]==C[i]
        for j,y in enumerate(C):assert sum(b*c for b,c in zip(x,y))==int(i==j)
    return [None]+e,[None]+C
def raw(f):
    a,b=simple(f)
    G=p.matrix(f.kind,f.n)[1]
    S=[(i,j,v)for i,row in enumerate(G)for j,v in enumerate(row)if v]
    t.scalar=lambda x,y:sum(v*x[i]*y[j]for i,j,v in S)
    return a,b
def verify():
    t.raw=raw
    t.t.knownrays=t.directions
    t.t.ff.caprow=t.check
    span.improve=brace.improve=p.review
    span.verify();brace.verifygroup()
    print('projection checks',dict(p.cnt),'coordinate checks',dict(t.stats))
if __name__=='__main__':verify()
