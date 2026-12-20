"""Independent necessary-coverage test for connected B,D common walls.
Enumerate unlabelled position subsets first and use the two retained
projections.  Import Fan only to compare the completed results.
"""
from math import isqrt
from itertools import combinations,product
from collections import Counter
if not __debug__:raise RuntimeError('assertions needed')
Z=10**24
Z2=Z*Z
M=10**9
def interval(m):
    # 2 cos(pi/m), largest positive root. Monotone on the bracket.
    if m==3:return Z,Z
    if m==90:return 2*Z,2*Z
    f={4:lambda x:x*x-2*Z2,5:lambda x:x*x-x*Z-Z2,6:lambda x:x*x-3*Z2,
       7:lambda x:x**3-x*x*Z-2*x*Z2+Z**3,
       8:lambda x:x**4-4*x*x*Z2+2*Z**4,
       9:lambda x:x**3-3*x*Z2-Z**3}[m]
    a={4:140,5:160,6:170,7:180,8:184,9:187}[m]*(Z//100)
    b=2*Z
    assert f(a)<0<f(b)
    if m==9:
        assert f(1878*Z//1000)<0
        return 1878*Z//1000,b
    while b-a>1:
        c=(a+b)//2
        if f(c)<0:a=c
        else:b=c
    assert f(a)<0<f(b)
    return a,b
labels={m:interval(m) for m in [3,4,5,6,7,8,9,90]}
def gram(t,n):
    # Dual vectors alpha_j*T_j/sqrt(2); T_j is obtained before normalization.
    e={j:tuple(int(i<=j)for i in range(1,n+1))for j in range(1,n+1)}
    l={i:1 for i in e}
    if t=='D':
        e[n-1]=e[n][:-1]+(-1,)
        l[n-1]=l[n]=4
    else:l[n]=2
    def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))
    N={j:tuple(int(i==j)-int(i==j+1)for i in e)for j in e}
    if t=='D':N[n]=(0,)*(n-2)+(1,1)
    for j in e:
        for k in e:
            x=dot(e[j],N[k])
            assert x>=0 and x*x*2==int(j==k)*dot(N[k],N[k])*l[j]
    edges=[(j,k)for j,k in combinations(e,2)if dot(N[j],N[k])<0 and 4*dot(N[j],N[k])**2==dot(N[j],N[j])*dot(N[k],N[k])]
    A={i:{j:dot(e[i],e[j])for j in e}for i in e}
    return A,l,edges
def scan(t,n):
    A,l,edges=gram(t,n)
    D={i:A[i][i]for i in A}
    def root(a,b):
        x=isqrt(a//b)
        return x,x+int(x*x*b!=a)
    def coeff(j,m):
        a,b=labels[m]
        return root(a*a,l[j])[0],root(b*b,l[j])[1]
    Y={(j,m):coeff(j,m)for j in A for m in labels}
    R={i:{j:{k:D[i]*A[j][k]-A[j][i]*A[k][i]for k in A}for j in A}for i in A}
    assert all(v>=0 for p in R.values()for q in p.values()for v in q.values())
    def quad(B,s,g,other=None):
        if other is None:other=s
        return sum(B[j][k]*Y[j,m][g]*Y[k,u][g] for j,m in s for k,u in other)
    def F(s,i):
        sub=[(j,m)for j,m in s if j!=i]
        c=2*D[i]*Z2
        a,b=(quad(R[i],sub,g)for g in (0,1))
        if len(sub)==1:
            j,m=sub[0]
            if m in (3,4,6,90):
                a=b=R[i][j][j]*{3:1,4:2,6:3,90:4}[m]*Z2//l[j]
        # Finite, ideal, or uncertain. Any m>=9 below parallel has open upper end.
        state=1 if b<c or (b==c and any(m==9 for j,m in sub))else 2 if a==b==c else -1 if a>c else 0
        return a,c,state
    def price(s,i,a,f):
        # Standard J(t) with t^2>=a D_i/(a D_i+c-F_lo).
        L,c,state=f
        x=a*D[i];d=c-L
        assert x>0 and d>=0
        v=isqrt(Z2*x//(x+d))*Z//(Z+1+isqrt(Z2*d//(x+d)))
        ideal=Z-root(Z2*l[i],2*D[i])[1]
        return v if state==1 else ideal if L==c else min(v,ideal)
    def lower(s,i,j,f,g,k,a):
        u=price(s,i,a,f);v=price(s,j,a,g)
        return max(Z*(u+v),(Z+k)*max(u,v))
    def possible(i):
        return {j:[m for m in labels if R[i][j][j]*Y[j,m][0]**2<=2*D[i]*Z2]for j in A}
    pools={i:possible(i)for i in A}
    tests=Counter()
    pairs={}
    for i,j in edges:
        k=isqrt(Z2*A[i][j]**2//(D[i]*D[j]))
        p=(Z+k)*(Z+k-1-isqrt(2*Z*(Z-k)))//(4*k)
        assert 2*k>=Z
        pairs[i,j]=(k,p,{})
        U={w:[m for m in pools[i][w]if m in pools[j][w]]for w in A}
        J=[w for w in U if U[w]]
        for size in range(1,5):
            for T in combinations(J,size):
                if size==4 and {i,j}.isdisjoint(T):continue
                # Within either deletion, four retained contacts are
                # impossible at a finite end, and cost >=1 at an ideal end.
                b=tuple((w,3)for w in T)
                if any(quad(R[h],b,0)>2*D[h]*Z2 for h in (i,j)):continue
                for vals in product(*(U[w]for w in T)):
                    s=tuple(zip(T,vals))
                    f=F(s,i);g=F(s,j)
                    if f[-1]<0 or g[-1]<0 or (f[-1]==g[-1]==2):continue
                    a=quad(A,s,0)-2*Z2
                    if a<=0:
                        assert quad(A,s,1)<=2*Z2 or s==((1,4),),s
                        continue
                    tests[size]+=1
                    v=lower(s,i,j,f,g,k,a)
                    pairs[i,j][2][s]=v
    # Compare only now against the original program.
    from fan import Fan
    old=Fan(t,n)
    assert set(old.edges)==set(pairs) and old.A[1:]==[[0]+list(A[i].values())for i in A]
    for (i,m),(lo,hi)in Y.items():
        if m==9:continue
        x,y=old.weights[i][m]
        assert x*Z<=lo*10**14 and y*Z>=hi*10**14,(t,n,i,m,lo,x,hi,y)
    assert all(m!=9 for s in old.W for i,m in s)
    cnt=0
    for idx,pair in enumerate(old.edges):
        k,p,L=pairs[pair]
        assert old.P[idx]*Z<=p*M and old.K[idx]*Z<=k*M
        for s,v in L.items():
            bound=old.W[s][5].get(idx,old.P[idx])if s in old.W else old.P[idx]
            assert 2*bound*Z2<=v*M,(t,n,pair,s,bound,v*M//(2*Z2))
            cnt+=int(2*old.P[idx]*Z2>v*M)
    # Test exclusions of unordered pairs of listed walls in the full
    # nonnegative contact spectrum, including the unbounded tail.
    cut={s:{i:F(s,i)[-1]for i in A}for s in old.W}
    for s in old.W:
        a=quad(A,s,0)-2*Z2
        b=quad(A,s,1)-2*Z2
        assert a>0
        for i,c in cut[s].items():
            if old.cut[s][i]!=0:assert old.cut[s][i]==c
            vals=[]
            if c!=-1:vals.append(price(s,i,a,F(s,i)))
            if c in (0,-1):
                # If b_i<A, min(J(b_i/A),1-A+b_i).
                u=sum(A[i][j]*Y[j,m][0]for j,m in s)
                v=u*u
                d=b*D[i]
                assert v<=d
                vals += [isqrt(Z2*v//d)*Z//(Z+1+isqrt(Z2*(d-v)//d)), Z-root(b,2)[1]+root(v,2*D[i])[0]]
            assert old.W[s][4][i]*Z<=min(vals)*M,(t,n,s,i,c,old.W[s][4][i],min(vals)*M//Z)
    def conflict(s,v):
        for i in A:
            a,b=cut[s][i],cut[v][i]
            if min(a,b)>0 and (min(a,b)==1 or any(R[i][j][k]>0 for j,_ in s for k,_ in v)):
                return 1
        x,y=(quad(A,s,j)-2*Z2 for j in range(2))
        u,w=(quad(A,v,j)-2*Z2 for j in range(2))
        left=isqrt(x*u)-quad(A,s,1,v)
        right=isqrt(y*w)+1-quad(A,s,0,v)
        assert left<=right
        if left<=0<=right or right>=2*Z2:return 0
        if any(left<=b*Z and right>=a*Z for a,b in labels.values()):return 0
        return 2
    count=Counter()
    for a,b in combinations(old.W,2):
        if old.compatible(a,b):continue
        v=conflict(a,b)
        assert v,(t,n,a,b)
        count[v]+=1
    print(t,n,'pair-wall incidences by size',dict(tests),'below default',cnt,'listed',len(old.W),'incompatible from endpoints or angles',count[1],count[2],flush=True)
    return (sum(tests.values()),cnt,len(old.W),len(old.W)*n,sum(count.values()))
if __name__=='__main__':
    S=[scan(k,n)for n in range(22,40)for k in 'BD']
    for m in (8,36):
        print('totals through',21+m//2,'incidences, below default, listed, single directions, conflicts',*(sum(x)for x in zip(*S[:m])))

