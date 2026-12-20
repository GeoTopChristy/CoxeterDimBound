"""Independent projection check for hinge and position checks for pivot/anchor."""
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
import hinge as h, pivot as p, anchor as a
import trusscheck as tc
from trusscheck import up,lower
M=h.M
cnt=Counter()
@lru_cache(None)
def matrix(t,r):
    # Integer Gram after multiplying root i by sqrt(2*a_i).
    par=list(range(r-1))
    if t=='D':par[-1]=r-3
    if t=='E':par[-1]=2
    A=[2 if (t=='B'and i==r-1 or t=='F'and i>=2) else 1 for i in range(r)]
    G=[[2*A[i]*int(j==i)for j in range(r)]for i in range(r)]
    for j,i in enumerate(par,1):G[i][j]=G[j][i]=-A[j]
    return A,G
@lru_cache(None)
def inv(t,r,skip):
    A,G=matrix(t,r)
    J=[i for i in range(r)if i!=skip]
    L=[[Q(G[i][j])for j in J]+[Q(i==j)for j in J]for i in J]
    m=len(J)
    for i in range(m):
        x=L[i][i];assert x>0
        L[i]=[v/x for v in L[i]]
        for j in range(m):
            if j!=i and L[j][i]:L[j]=[a-L[j][i]*b for a,b in zip(L[j],L[i])]
    assert all(L[i][j]==(i==j)for i in range(m)for j in range(m))
    C=[[Q()for i in range(r)]for j in range(r)]
    for i,k in enumerate(J):
        for j,l in enumerate(J):C[k][l]=L[i][m+j]
    return C
@lru_cache(None)
def residual(t,r,k,S,q):
    A,_=matrix(t,r)
    C=inv(t,r,k)
    sq={3:Q(1,4),4:Q(1,2),5:(3+up(5))/8,6:Q(3,4),7:Q(81,100)}
    z=Q(q,24)
    for i,u in S:
        for j,v in S:
            assert C[i][j]>=0
            z+=2*C[i][j]*up(A[i]*A[j]*sq[u]*sq[v])
    return z
def review(z):
    old=[(s,x,h0.copy(),g,g.copy(),z.out[id(g)]) for s,m,x,y,h0,g in z.V]
    ret=h0fn(z)
    A,G=matrix(z.t,z.r)
    C=inv(z.t,z.r,-1)
    D=[2*k*C[i][i]for i,k in enumerate(A)]
    for s,x,Y,g,g0,q in old:
        H={}
        for j,y in g0.items():
            X=z.E[j];x0,x1=X
            K=up(C[x0][x1]**2/(C[x0][x0]*C[x1][x1]))
            R=[residual(z.t,z.r,k,s,q)for k in X]
            cnt['pairs']+=1
            # The independently computed lower endpoint is rounded up here
            # only for cross-checking the strength of the certificate rows.
            if max(R)>1 or min(R)>=1:continue
            cases=[]
            for k,d in zip(X,R):
                w=[max(Q(Y[k],M),1-lower(1/D[k]))]
                if d<1:
                    u=Q(x,z.H)
                    w.append(max(Q(Y[k],M),up(u)/(lower(u+1-d)+lower(1-d))))
                cases.append(w)
            L=[(a,b)for i,a in enumerate(cases[0])for l,b in enumerate(cases[1])if i+l]
            val=max(Q(y,M),min(max(a+b,(1+K)*a,(1+K)*b)/2 for a,b in L))
            if val*M<z.P[j]:
                assert j in g and g[j]<=val*M
                H[j]={k:M*min(v)for k,v in zip(X,zip(*L))}
        if H:
            assert g
            for v in ret.V:
                if v[-1] is g:break
            else:raise AssertionError(s)
            for k,b in enumerate(v[4]):
                assert b<=min(row.get(k,Y[k])for row in H.values())
    return ret
h0fn=h.improve
make=p.make
def checkmake(n,k,kind,i,j):
    assert not k and n in (13,14) and j in (0,1)
    U=[int(l<n)for l in range(n+8)]
    W=[(1+kind)*(n*int(l<i)-i)if l<n else n*int(l==n and j)for l in range(n+8)]
    assert sum(W[:n])==0
    D=Q(sum(x*x for x in W),n)
    C=[n*int(l==n-1)-n*int(l==n)-x for l,x in enumerate(U)]
    g=Q(sum((a+b)**2 for a,b in zip(W,C)),n)-2*n
    assert g==D-1-2*i*(1+kind)-2*n*j
    a,b=make(n,k,kind,i,j)
    tt=2*n if kind else min(abs(g),2*n)
    assert all(x==w+(D-1+tt)*Q(c,2)for x,w,c in zip(a,W,U))
    t=up(tt)if kind or tt else up(Q(n,2))
    assert b<=Q(1+D+tt,2)-t
    cnt['spin']+=1
    return a,b
if __name__=='__main__':
    h.improve=p.improve=review
    p.make=checkmake
    tc.t.knownrays=tc.directions
    tc.t.ff.caprow=tc.check
    h.verify();p.verify();a.verify()
    print(dict(cnt),dict(tc.stats))

