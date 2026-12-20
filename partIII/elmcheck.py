"""Reconstruct the active displacements and their gaps from the old Gram matrix."""
from sprigcheck import gram,audit_support
from trusscheck import up,lower
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
import elm
@lru_cache(None)
def moves(u):
    T,i,k,n,h=elm.spec[u]
    A,C=gram(T)
    G=elm.shape(T)[2]
    size=len(A)+(u=='D8')
    r=len(A)
    A=list(A)+[1]*(size-r)
    K=[[C[j][l]if max(j,l)<r else Q(j==l)for j in range(size)]for l in range(size)]
    def dot(a,b):return sum(v*w*K[j][l]for j,v in enumerate(a)if v for l,w in enumerate(b)if w)
    E=[[Q(j==l)for l in range(size)]for j in range(size)]
    def sub(a,b,c):return [x-c*y for x,y in zip(a,b)]
    # Work in v_j = omega_j/sqrt(A_j). S is the old wall vector up to scale.
    S=E[k][:];q=Q(n*A[k],4)
    if u=='D8':
        assert q==Q(1,4)
        S[-1]=1
    assert q*dot(S,S)==1+h
    d=dot(E[i],E[i])
    z=dot(S,E[i])/d
    assert z>0 and q*z*z*d==h
    horiz=sub(S,E[i],z)
    assert q*dot(horiz,horiz)==1
    root=[Q(v,2) for v in G[i]]+[0]*(size-r)
    assert dot(root,root)==1 and dot(root,E[i])==1
    center=sub(root,E[i],1/d)
    assert d*dot(center,center)==d-1
    H=[(Q(0),Q(-1),{},h)]
    omitted=[]
    indices=([r]if r<size else [])+list(range(r))
    for j in indices:
        if j==i:continue
        B=sub(E[j],E[i],dot(E[j],E[i])/d)
        c=dot(horiz,B)
        if not c:
            omitted.append(j);continue
        assert c>0
        V=[a*z/c for a in B]
        assert not dot(E[i],V)and dot(horiz,V)==z
        D=d*dot(V,V)
        R=sub(center,V,-1)
        gap=d*(dot(R,R)-1)
        H.append((D,gap,{l+1:b for l,b in enumerate(V)if b},d*V[j]**2/A[j]))
    assert omitted==list(range(i))if u in ('D12','F6','D8')else not omitted
    assert max(r[3]for r in H)==d/4
    return i+1,d,H,size
def verify():
    cnt=Counter();active=[]
    old=elm.full
    test=elm.dualtest
    def mark(u,F,O,J,S,B):
        assert len(F)==len(O)==len(S)==1 and J==[0]
        active[:]=u,F[0],O[0],S[0]
        return old(u,F,O,J,S,B)
    def inspect(K,L,W,target):
        u,t,o,(a,b)=active
        assert o+(Q(523,800),)in audit_support(t)
        if o[1]<1:cnt['partial']+=1
        A,C=gram(t)
        i,d,H,r=moves(u)
        n=len(A)
        assert len(K)==1+r+n
        cnt['weights']+=1
        for k,w in W:
            pos=k+len(H)*(n+1)-len(L)
            if pos<=0:continue
            cnt['positions']+=1
            j,l=divmod(pos,n+1)
            D,g,R,h=H[j]
            Z={s:2*d*v for s,v in R.items()}
            row,c=L[k]
            if l:
                if j:cnt['joint']+=1
                x=a*d/o[2][l-1]
                D+=x;g+=x
                h=min(h,x/(A[l-1]*C[l-1][l-1]))
                assert row[r+l]>=2*up(x/C[l-1][l-1])
            y=d if l and b is None else min(d,abs(g))
            if l and b is None:cnt['interpolation']+=1
            if not y:cnt['tangent']+=1
            Z[i]=Z.get(i,0)+D-1+y
            for s,v in Z.items():
                assert row.get(s,0)>=(up(v*v/d)if v>=0 else -lower(v*v/d))
            assert set(row)<=set(Z)|({r+l}if l else set())
            assert c<=1+D+y-2*up(y or min(h,d/4))
        return test(K,L,W,target)
    elm.full=mark;elm.dualtest=inspect
    try:elm.verify()
    finally:elm.full=old;elm.dualtest=test
    print(dict(cnt))
if __name__=='__main__':verify()
