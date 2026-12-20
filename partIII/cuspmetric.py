"""Second cusp check. All distances and bounds are rational. No optimizer."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from collections import Counter
from math import isqrt
from pathlib import Path
from highideal import exceptional
from idealseed import designs
from wallscan import labels,Z
if not __debug__:raise RuntimeError("Enable assertions")
base=Path(__file__).resolve().parent
M=10**12
C=Q(3657,1000)
def lo(x):
    assert type(x)in(int,Q) and x>=0
    return Q(isqrt(int(x*M*M//1)),M)
def hi(x):
    a=lo(x)
    return a if a*a==x else a+Q(1,M)
def down(x):
    assert type(x)in(int,Q)
    return int(x*M//1)
def up(x):return -down(-x)
V={t+str(r):v for t,r,v,p in designs()}
P={t+str(r):p for t,r,v,p in designs()}
def variance(names):return sum(V[t] for t in names)
def rows(name):
    R=[tuple(s.split()[0].split('+'))for s in (base/(name+'.tsv')).read_text().splitlines()[1:]]
    assert len(R)==len(set(tuple(sorted(F))for F in R))
    return R
def spectrum():
    for t in range(3,9):
        if t in (3,4,6):
            v=Q({3:1,4:2,6:3}[t],4)
            yield t,v,v
        else:
            a,b=labels[t]
            yield t,Q(a,2*Z)**2,Q(b,2*Z)**2
def ratios(weight,lower,upper,step=Q(1,50)):
    for t,a,b in spectrum():
        x=max(lower,a*weight);y=min(upper,b*weight)
        if x<=y:yield x,y
    x=max(lower,Q(939,1000)**2*weight)
    while x<=upper:
        y=min(upper,x+step)
        yield x,y
        if y==upper:break
        x=y

@lru_cache(None)
def metric(name):
    t=name[0];n=int(name[1:])
    I=range(n+1)
    if t in 'BD':
        points=[[0]*n,[2]+[0]*(n-1)]+[[1]*i+[0]*(n-i) for i in range(2,n+1)]
        if t=='D':
            points[-2][-1]=-1
            m=[1,1]+[4]*(n-3)+[1,1]
            p={j:Q(1,4)for j in (0,1,n-1,n)}
        else:
            m=[1,1]+[4]*(n-2)+[2]
            p={0:Q(n,4*(n-1)),1:Q(n,4*(n-1)),n:Q(n-2,2*(n-1))}
        D=[[Q(sum((a-b)**2 for a,b in zip(x,y)),2)for x in points]for y in points]
    elif t=='A':
        m=[1]*(n+1)
        D=[[Q(2*abs(i-j)*(n+1-abs(i-j)),n+1)for j in I]for i in I]
        p=dict.fromkeys(I,Q(1,n+1))
    elif t=='C':
        m=[1]+[2]*(n-1)+[1]
        D=[[Q(abs(i-j)) for j in I]for i in I]
        p={0:Q(1,2),n:Q(1,2)}
    else:
        m,D=exceptional(name)
        S={'G2':[0,2],'F4':[0,4],'E6':[2,4,6],'E7':[4,7],'E8':[3,8]}[name]
        p=dict.fromkeys(S,Q(1,len(S)))
    assert len(m)==len(D)==n+1 and sum(p.values())==1
    assert sum(p[i]*p[j]*D[i][j]for i,j in combinations(p,2))==V[name]
    # Keep one representative only after exhibiting a distance and
    # mark preserving permutation with the same probability vector.
    swaps=[]
    if t=='A':swaps=[[(i+k)%(n+1)for i in I]for k in I]
    if t in 'BD':swaps.append([1,0]+list(I[2:]))
    if t in 'CD':swaps.append(list(reversed(I)))
    if name=='E6':swaps.append([0,3,4,5,6,1,2])
    if name=='E7':swaps.append([0,1,5,6,7,2,3,4])
    for s in swaps:
        assert sorted(s)==list(I) and all((m[i],p.get(i))==(m[s[i]],p.get(s[i]))for i in I)
        assert all(D[i][j]==D[s[i]][s[j]]for i in I for j in I)
    reps=[];seen=set()
    for k in p:
        if k in seen:continue
        reps.append(k);todo=[k]
        while todo:
            j=todo.pop()
            if j in seen:continue
            seen.add(j);todo.extend(s[j]for s in swaps)
    return m,D,p,reps
@lru_cache(None)
def finite(u):
    if u>=2:return up(C)
    return min(up(C),up(4*hi(u)-u))
@lru_cache(None)
def ideal(B,m):
    return min(up(2*hi(Q(2))),up(4*hi(Q(B,m))))
def gap(a,b,R2,D):
    # true gap in [a,b], squared radius at least R2, ideal bound D.
    assert a<=b and R2>0
    F=finite(max(-a,b))
    if b<0:return F
    if a>0:D=min(D,up(2*b/lo(R2)))
    return max(F,D)
@lru_cache(None)
def matrix(t,H):
    if t is None:return ((0,),)
    return tuple(tuple(down(H*x)for x in row)for row in metric(t)[1])
ST=Counter()
def certify(t,H,caps,rest=0,u=None,J=0,steps=125):
    # caps is flattened with t as the outer and u as the inner index.
    # s is the sum of the nonnegative integer weights at every step.
    A=matrix(t,H);B=matrix(u,J)
    n=len(B);m=len(A);N=m*n
    assert len(caps)==N and all(type(c)==int for c in caps)
    s=10**7
    V0=down(rest)
    i=min(range(N),key=caps.__getitem__)
    x={i:s}
    def row(k):
        a,b=divmod(k,n)
        return [p+q for p in A[a] for q in B[b]]
    G=[s*(d-z)for d,z in zip(row(i),caps)]
    dist={}
    ST['tests']+=1
    for _ in range(steps):
        if sum(v*(G[j]-s*caps[j]) for j,v in x.items())+2*s*s*V0>=0:
            assert sum(x.values())==s and all(w>0 and type(w)==int for w in x.values())
            # Verify the certificate from the two marginals,
            # never from the running ascent state.
            L=[0]*m;R=[0]*n
            for j,w in x.items():L[j//n]+=w;R[j%n]+=w
            cost=s*sum(w*caps[j]for j,w in x.items())-s*s*V0
            for T,vec in ((A,L),(B,R)):
                cost-=sum(T[j][k]*a*b for j,a in enumerate(vec)if a for k,b in enumerate(vec[:j])if b)
            assert cost<=0
            ST['passed']+=1
            return True
        a=max(range(N),key=G.__getitem__);b=min(x,key=G.__getitem__)
        diff=G[a]-G[b]
        if diff<=0:return False
        if a not in dist:dist[a]=row(a)
        if b not in dist:dist[b]=row(b)
        d=dist[a][b]
        assert d>0
        step=min(x[b],(diff+d)//(2*d))
        if step<=0:return False
        if step==x[b]:del x[b]
        else:x[b]-=step
        x[a]=x.get(a,0)+step
        G=[g+step*(p-q)for g,p,q in zip(G,dist[a],dist[b])]
    return False

def two(t,a,b,k,u,p,q,j,s,S,r,rest=0,steps=160,first_max=True):
    # At k,j the ball projects to those vertices. The finite
    # height squared there is in [s,S]. Other coordinates are fixed.
    m,D,Y,_=metric(t)
    l,E,X,_=metric(u)
    caps=[]
    for i,x in enumerate(D[k]):
        c=[]
        for v,y in enumerate(E[j]):
            h=min(ideal(b,m[i]),ideal(q,l[v]))
            c.append(gap(a*x+p*y-S,b*x+q*y-s,r,h))
        if j in X:
            for v in X:c[v]=min(c[v],c[j])
        caps.append(c)
    if first_max and k in Y:
        for i in Y:caps[i]=list(map(min,caps[i],caps[k]))
    return certify(t,a,[v for c in caps for v in c],rest,u,p,steps)

