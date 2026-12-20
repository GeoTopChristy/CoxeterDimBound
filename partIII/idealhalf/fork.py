"""Connected D24 and D25 at a finite maximum, under the two-angle hypothesis.
Float iteration proposes weights only. Acceptance is by integer arithmetic."""
from itertools import combinations
from math import isqrt
from functools import lru_cache
from fractions import Fraction as Q
from path import M, down, J2, mean
if not __debug__:raise RuntimeError('Enable assertions')
def run(r,additional=None):
    V=range(1,r+1)
    edges=[(i,i+1) for i in range(1,r-2)]+[(r-2,j) for j in (r-1,r)]
    def gram(i,j): # twice inverse Gram
        i,j=sorted((i,j))
        if j<=r-2:return 4*i
        if i<=r-2:return 2*i
        return r if i==j else r-2
    C=[[gram(i,j) for j in range(r+1)]for i in range(r+1)]
    d=[C[i][i] for i in range(r+1)]
    K=[down(C[i][j]**2,d[i]*d[j]) for i,j in edges]
    P=[mean(k)for k in K]
    G=[0]+[M-1-down(2,d[i])for i in V]
    def data(S): # repetitions represent a single parallel contact
        h=sum(C[i][j] for i in S for j in S)-8  # 8 A^2
        if h<=0:return
        L=[sum(a[i]for i in S)**2 for a in C] # 8 d[i] b_i^2
        I=[i for i in V if L[i]==d[i]*h]
        H=[i for i in V if L[i]>d[i]*h]
        if not H:return
        def price(i):
            if i in H:return J2(h*d[i],L[i])
            if i in I:return G[i]
            return min(J2(L[i],h*d[i]),M-down(h,8)-1+down(L[i],8*d[i]))
        Y=[0]+[price(i)for i in V]
        loss={}
        for k,(i,j) in enumerate(edges):
            if (i in H and j in H+I) or (i in I and j in H):
                t=max((Y[i]+Y[j])//2,(M+K[k])*max(Y[i],Y[j])//(2*M))
                if t<P[k]:loss[k]=t
        if loss:return h,Y,loss,H,I
    S0=[S for l in range(1,5) for S in combinations(V,l)]
    for i,j in [(1,2),(r-1,r-2),(r,r-2)]:
        S0.extend([(i,i),tuple(sorted((i,i,j)))])
    W={S:t for S in S0 if (t:=data(S))}
    def compatible(S,T):
        u=sum(C[i][j]for i in S for j in T)
        v=W[S][0]*W[T][0]
        return v in (u*u,(u+4)**2) or v>=(u+8)**2
    ok={S:{T for T in W if S!=T and compatible(S,T)}for S in W}
    # Rows use X_i = x.omega_i, x.omega_i > 0. Round lhs coefficients up.
    def row(a,q):
        return tuple(sorted((i,-(-z//1)) for i,z in a.items())),q//1
    U=[0]+[1+down(2,d[i])for i in V]
    dirs=[None]+[row({i:U[i]},0)[0]for i in V]
    pairs=[row({i:Q(U[i],2),j:Q(U[j],2)},0)[0] for i,j in edges]
    @lru_cache(None)
    def B(a,b): # dot product scaled by 2 M^2
        return sum(C[i][j]*v*t for i,v in a for j,t in b)
    def verify(rows,sweeps=48):
        a,q=zip(*rows)
        n=len(rows)
        b=[[B(u,v) / (2*M*M) for u in a]for v in a]
        y=[0.]*n
        w=[0.]*n
        for _ in range(sweeps):
            for i in range(n):
                z=max(-w[i],(q[i]/M-y[i])/b[i][i])
                if abs(z)>1.e-10:
                    w[i]+=z
                    y=[v+z*t for v,t in zip(y,b[i])]
        w=[max(0,round(v*M))for v in w]
        assert min(w)>=0
        L=sum(z*v for z,v in zip(w,q))
        t=[0]*(r+1)
        for z,f in zip(w,a):
            for i,v in f:t[i]+=z*v
        e=4*M*M*L-sum(t[i]*C[i][j]*t[j] for i in V for j in V)
        assert isinstance(e,int)
        return e//(2*M**3)
    def move(i,k,h,tip=False):
        # A-block shift. tip is the D24 fork exception.
        T=0 if tip else 2
        Z=Q(2*k*(i-k)*h*h,i)+T*T
        u=Z/2-Q(1+2*h*k,i)
        v=Z*down(i,2)+down(2,i)-(1 if tip else 4)*M
        return row({i:M*u,k:2*h*M},v)
    def cost(F,extra=(),*,raw=False):
        T=P.copy()
        Y=[0]*(r+1)
        rows=list(extra)
        group='base'
        for S in F:
            _,E,loss,H,I=W[S]
            Y=[max(v,w)for v,w in zip(Y,E)]
            for j,u in loss.items():T[j]=min(T[j],u)
            if S in [(r-1,r),(r-3,),(r-1,),(r,)]:
                i=r-(3 if len(S)==2 else 5 if S==(r-3,) else 8)
                assert I==[i] and W[S][0]*(4 if i==r-8 else 1)==4*i
                assert (1,i-1) in W
                h=1 if (1,i-1)in F else 2
                group=str(i)+'/'+str(h)
                if i==16 and h==1:
                    rows.append(move(i,11,h,True))
                else:
                    rows.extend(move(i,k,h)for k in [i//2,round(i*3/5),round(i*7/10)])
        rows.extend((dirs[i],Y[i]) for i in V if Y[i]>0)
        rows.extend((f,b) for f,b,(i,j) in zip(pairs,T,edges) if Y[i]+Y[j]<2*b)
        if raw:return rows
        v=verify(rows)
        if v<M+M//2000:v=max(v,verify(rows,200))
        return group,v
    print('D',r,'tested',len(S0),'active',len(W),flush=True)
    if additional is not None:return additional(r,W,ok,cost,row)
    result={}
    def visit(F,A):
        g,v=cost(F)
        result.setdefault(g,[]).append((v,F))
        for j,S in enumerate(A):
            visit(F+(S,),[T for T in A[j+1:]if T in ok[S]])
    visit((),[S for S in W if S not in ((3,),(4,))])
    for key,vals in sorted(result.items()):
        print(' ',key,len(vals),'minimum x 10^9',min(vals))
    assert min(min(vals)[0]for vals in result.values())>M
    for l in (3,4):
        i=12-l
        assert (i+2,) in W and i in W[(l,)][4]
        assert W[(l,)][0]*(3 if l==3 else 2)**2==4*i
        def far(k):
            Z=Q(9*(r-i),2)+4
            return row({i:M*(Z/2-Q(1,i)-3),k:6*M},
                       Z*down(i,2)+down(2,i)-4*M)
        h2=[(dirs[i+1],down(i,i+1))]
        h3=[far(r-1),far(r)]
        out=[]
        def check(F,A):
            out.append((cost(F,h2)[1],cost(F,h3)[1]))
            for j,S in enumerate(A):
                check(F+(S,),[T for T in A[j+1:]if T in ok[S]])
        check(((l,),),[S for S in W if S in ok[(l,)] and S!=(i+2,)])
        low=tuple(map(min,zip(*out)))
        print('  forced',l,i+2,'subsets',len(out),'minima x 10^9',low)
        assert min(low)>M
    return W
if __name__=='__main__':
    for r in (24,25):run(r)
