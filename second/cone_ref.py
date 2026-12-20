"""Referee computation for D25. Reconstruct the 8 roots without using the published table of these roots. No archive imports."""
import sys,json
from pathlib import Path
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
assert __debug__
p=Path(sys.argv[1])
def e(i):return tuple(Q(i==j)for j in range(26))
def mix(*terms):return tuple(sum(a*v[i]for a,v in terms)for i in range(26))
def dot(v,u):return sum(s*t for s,t in zip(v,u))-2*v[0]*u[0]
def plane(v):return (-v[0],)+tuple(v[1:])
def cut(A):
    Z=[list(plane(v))+[Q(b)]for v,b in A]
    assert len(Z)==26
    for j in range(26):
        k=next(i for i in range(j,26)if Z[i][j])
        Z[j],Z[k]=Z[k],Z[j]
        t=Z[j][j];Z[j]=[x/t for x in Z[j]]
        for i in range(26):
            if i!=j and (c:=Z[i][j]):Z[i]=[x-c*y for x,y in zip(Z[i],Z[j])]
    X=tuple(v[-1]for v in Z)
    assert all(dot(X,y)==b for y,b in A)
    return X
def pref(n):return tuple(Q(0<j<=n)for j in range(26))
def pt(t,*cols):return mix((Q(t),e(0)),*((Q(a),pref(i))for a,i in cols))

# Only the initial 30 walls, and eight proposed null rays.
R={i:mix((-1,e(i)),(1,e(i+1)))for i in range(1,25)}
R[25]=mix((-1,e(24)),(-1,e(25)))
R[26]=pt(1,(1,3));R[27]=pt(3,(1,11));R[28]=pt(4,(1,1),(1,15))
R[29]=pt(4,(1,18));R[30]=pt('5/2',(1,1),('1/2',25))
rays=[pt(10,(1,4),(2,20)),pt('9/2',(1,7),('1/2',25)),pt(12,(2,15),(1,24)),
      pt(14,(1,9),(1,13),(2,17)),pt(18,(2,3),(3,16),(1,24)),pt(18,(3,2),(1,14),(1,16),(2,20)),
      pt(12,(1,12),(2,21)),pt(8,(2,1),(1,11),(1,19))]
terms=json.loads((p/'cone25.json').read_bytes())
assert len(terms)==10
def issue(s):
    print(s)
    out.append(s)
out=[]
def up(v):
    n=10**25
    return Q(1+isqrt(int(v*n*n)),n)
def inv(A):
    n=len(A)
    M=[list(map(Q,r))+[Q(i==j)for j in range(n)]for i,r in enumerate(A)]
    for j in range(n):
        k=next(i for i in range(j,n)if M[i][j])
        M[j],M[k]=M[k],M[j]
        t=M[j][j]
        M[j]=[x/t for x in M[j]]
        for i in range(n):
            if i!=j and (c:=M[i][j]):
                M[i]=[x-c*y for x,y in zip(M[i],M[j])]
    return [r[n:]for r in M]
def vertex(B,tag):
    D,W=tag
    assert len(set(D))==len(D)==len(set(W))==len(W)>0 and set(D)<=set(range(1,26))
    assert set(W)<=set(B)-set(range(1,26))
    z=cut([(e(0),-1)]+[(B[i],0)for i in sorted((set(range(1,26))-set(D))|set(W))])
    assert dot(z,z)<0 and all(dot(z,r)<=0 for r in B.values())
    return z
def components(k):
    assert k[0]>0 and dot(k,k)==0
    D={i:-dot(k,R[i])for i in range(1,31)}
    assert min(u for u in D.values()if u)==1
    parts=[{i}for i in D if D[i]==0]
    for i,j in combinations([i for i in D if not D[i]],2):
        if not dot(R[i],R[j]):continue
        U=next(g for g in parts if i in g);V=next(g for g in parts if j in g)
        if U!=V:U.update(V);parts.remove(V)
    S=None;fac=[]
    for g in parts:
        I=sorted(g)
        # Solve (M+11^t) z=1. Sum z=1 iff M z=0.
        M=[[dot(R[i],R[j])/2 for j in I]for i in I]
        z=[sum(r)for r in inv([[1+t for t in a]for a in M])]
        assert sum(z)<=1 and min(z)>0
        if sum(z)==1:
            assert mix(*[(a/min(z),R[i])for a,i in zip(z,I)])==k
            fac.append(I)
        else:
            assert S is None
            S=I;C=inv(M)
    assert fac and S and len(S)+sum(len(g)-1 for g in fac)==24
    assert all(x>0 for r in C for x in r)
    # For a singleton, 5 is irrational and >=6 would overshoot.
    half=[];diag=[]
    for i,r in enumerate(C):
        assert r[i]>Q(3,2)
        if r[i]==4:half.append((i,))
        if r[i]==2:diag.append((i,))
        for j in range(i):
            d=r[i]+2*r[j]+C[j][j]
            assert d>=4
            if d==4:half.append((j,i))
    assert len(half)==1 and len(diag)<=1
    def proj(t):
        b=[sum(r[i]for i in t)/2 for r in C]
        u=mix(*[(a,R[i])for a,i in zip(b,S)])
        assert dot(u,k)==0
        return b,u,{(d,-dot(u,R[i])/2)for i,d in D.items()if d}
    c,U,A=proj(half[0])
    assert dot(U,U)==2 and (1,Q(1,2))in A
    alt=None
    if diag:
        alt,V,B=proj(diag[0])
        assert dot(V,V)==1
        assert (1,Q(1,2))in B or {(2,Q(3,4)),(1,Q(1,4))}<=B
        if k==rays[-1]:assert {(1,Q(1,2)),(1,Q(1,4))}<=B
    else:assert k==rays[1]
    return sorted(fac),S,U,c,alt
def force(B,k,taglist,step,tail=False):
    fac,S,U,c,alt=components(k)
    q=Q(12,5)if step==38 else Q(2)
    # linear constraints in x from finite walls and ideal cuts
    acc=[];rhs=Q(0);cnt=0
    for m,tag in taglist:
        assert type(m)==int and m>0
        if tag[0]!='pos':
            z=vertex(B,tag)
            a=1-up(-dot(z,z))
        else:
            _,drop,j=tag
            assert not tail and len(drop)==len(fac) and all(i in g for i,g in zip(drop,fac))
            assert j in S and (not alt or 2*alt[S.index(j)]==c[S.index(j)])
            # Solve directly at 0 and the lower cap, without a dual-vector formula.
            walls=[R[i]for g in fac for i in g if i not in drop]+[R[i]for i in S if i!=j]
            def make(v):
                w=cut([(e(0),0),(k,-2)]+[(r,0)for r in walls+[v]])
                return mix((1,w),(dot(w,w)/4,k))
            z0=make(R[j]);v=mix((q,k),(-1,U));y=make(v)
            assert dot(y,v)==0 and dot(y,y)==0 and dot(y,k)==-2 and dot(y,R[j])<0
            assert all(dot(y,R[i])<0 for i in drop)
            assert dot(z0,y)<0 and dot(z0,z0)==0 and dot(z0,v)<0
            z=mix((1,y),(2,k));a=z[0]-2*up(2)
            cnt+=1
        rhs+=m*a;acc.append((m,z))
    v=mix(*acc);norm=sum(x*x for x in v[1:])
    assert rhs>0 and rhs*rhs>norm>0
    r=mix((1+int(tail),k),(-1,U))
    assert dot(r,r)==2 and all(dot(r,w)<=0 for i,w in B.items()if i<step)
    issue(f'{step} tail={tail}: known factors {len(fac)}, S {len(S)}, finite {len(acc)-cnt}, moved {cnt}, lower x1e12 {int(10**12*rhs*rhs/norm)}')
    return r
for i,k in enumerate(rays,31):
    assert set(R)==set(range(1,i))
    R[i]=force(R,k,terms[i-31],i)
    assert all(dot(x,y)in [0,-1] for x,y in combinations(R.values(),2))
alt=mix((1,R[38]),(1,k))
assert force({**R,38:alt},k,terms[8],38,True)==alt
V=[vertex(R,tag)for tag in terms[9]]
assert len(V)==25 and sum(map(len,terms[:-1]))==307
# First recover rho, using exact square roots. Then solve for mu.
D=[-dot(z,z)for z in V]
y=[Q(isqrt(x.numerator),isqrt(x.denominator))for x in D]
assert all(a*a==d>0 for a,d in zip(y,D))
A=inv([z[1:]for z in V])
rho=[sum(a*(1-t)for a,t in zip(r,y))for r in A]
assert sum(s*s for s in rho)==1 and rho==[Q(24-i,70)for i in range(25)]
mu=[sum(a*t for a,t in zip(r,rho))for r in zip(*A)]
assert min(mu)>0 and mix(*zip(mu,V))[1:]==tuple(rho)
assert sum(a*(1-t)for a,t in zip(mu,y))==1
assert mu==[Q(l.split()[1])for l in (p/'cone25.tsv').read_text().splitlines()[1:]]
issue(f'Independent exact solve: rho=(24,23,...,0)/70, norm^2=1, {len(mu)} positive weights, min {min(mu)}, rhs 1')
Path(__file__).with_suffix('.log').write_text('\n'.join(out)+'\n',encoding='utf8')
