"""Connected A_r finite maximum. All pruning certificates use integers."""
from math import isqrt
from itertools import combinations,product
if not __debug__:raise RuntimeError("Enable assertions")
M=10**9
def down(a,b=1):
    assert a>=0 and b>0
    v=isqrt(a*M*M//b)
    assert v*v*b<=a*M*M<(v+1)**2*b
    return v
def J2(a,b):
    assert 0<=a<b
    v=down(a,b)*M//(M+down(b-a,b)+1)
    assert b*(2*v*M)**2<=a*(M*M+v*v)**2
    return v
def mean(k):
    # P increasing on 1/2 <= k < 1; k scaled by M.
    assert M//2<=k<M
    return (M+k)*(M+k-down(2*(M-k),M)-1)//(4*k)
# Each coefficient z = twice the negative inner product, multiplied by D.
D=10**18
z={3:D,4:isqrt(2*D*D),5:(D+isqrt(5*D*D))//2,6:isqrt(3*D*D)}
def lo(m):return z[m]
def up(m):return z[m]+int(m!=3)
def root(a,b=1):return isqrt(a//b)
def run(r):
    N=r+1
    idx=range(1,N)
    pairs=range(2,r-1)
    # C is scaled by N.
    C=[[2*min(i,j)*(N-max(i,j)) for j in range(N)]for i in range(N)]
    d=[C[i][i] for i in range(N)]
    K=[[0]*(r+1)]+[[0]+[down(C[i][j]**2,d[i]*d[j])for j in idx]for i in idx]
    P={i:mean(K[i][i+1])for i in pairs}
    G=[0]+[M-(down(N,d[i])+1)for i in idx]
    cols=[(i,i) for i in idx]+[(i,i+1) for i in pairs]
    # Each unit direction or pair average. Upper Gram matrix scaled by 4M.
    B=[[sum(K[i][j]+1 for i in s for j in t) for t in cols]for s in cols]
    def energy(Y,T):
        rhs=Y[1:]+[T[i] for i in pairs]
        n=len(rhs)
        # Integer coordinate search for weights w/M. Only the final integer bound matters.
        w=[0]*n
        u=[0]*n
        for sweep in range(60):
            for i,g in enumerate(rhs):
                q=max(-w[i],(4*M*g-u[i]+B[i][i]//2)//B[i][i])
                if q:
                    w[i]+=q
                    u=[z+q*b for z,b in zip(u,B[i])]
        assert min(w)>=0
        assert all(sum(w[j]*B[i][j] for j in range(n))==u[i] for i in range(n))
        v=sum(a*(8*M*g-b) for a,g,b in zip(w,rhs,u))
        return v//(4*M*M)  # floor of energy times M
    tested=0
    def make(S):
        # h = 4ND^2 A^2. b_i^2 = u_i^2/(4ND^2*d[i]).
        def calc(f):
            return sum(C[i][j]*f(m)*f(l) for i,m in S for j,l in S)-4*N*D*D
        h,g=calc(lo),calc(up)
        if g<=0:return
        assert h>0
        # With three contacts the finite deleted index must be the middle one.
        if len(S)==3:
            mid=S[1][0]
            edges=[i for i in [mid-1,mid] if i in pairs]
        else:edges=pairs
        cache={}
        def values(i):
            if i not in cache:
                L=sum(C[i][j]*lo(m) for j,m in S)
                U=sum(C[i][j]*up(m) for j,m in S)
                cache[i]=(L,U)
            return cache[i]
        def trunc(i):
            L,U=values(i)
            # Called only for directions that may be finite or ideal on this wall.
            if L*L>g*d[i]:return J2(h*d[i],U*U)
            if h*d[i]==U*U:return G[i]
            return min(G[i],J2(h*d[i],U*U))
        loss={}
        for i in edges:
            j=i+1
            if values(i)[1]**2<h*d[i] or values(j)[1]**2<h*d[j]:continue
            if values(i)[1]**2==h*d[i] and values(j)[1]**2==h*d[j]:continue
            a,b=trunc(i),trunc(j)
            q=max((a+b)//2,(M+K[i][j])*max(a,b)//(2*M))
            if q<P[i]:loss[i]=q
        if loss:
            E=[0]
            for i in idx:
                L,U=values(i)
                if L*L>g*d[i]:
                    e=J2(h*d[i],U*U)
                elif U*U<h*d[i]:
                    finite=J2(L*L,g*d[i])
                    ideal=M-(root(g*M*M,4*N*D*D)+1)+root(L*L*M*M,4*N*D*D*d[i])
                    e=min(finite,ideal)
                else:
                    # Treat a potential equality conservatively.
                    assert h*d[i]*10**9>U*U*(10**9-1)
                    assert g*d[i]*(10**9-1)<L*L*10**9
                    # If b<A, use J(b/A); if b>A use J(A/b); both >= G.
                    e=min(G[i],J2(10**9-1,10**9))
                    assert root(g*M*M,4*N*D*D)+1-root(L*L*M*M,4*N*D*D*d[i])<=M-e
                E.append(e)
            return h,g,E,loss
    W={}
    for size in (1,2,3):
        for T in combinations(idx,size):
            for m in product(range(3,7),repeat=size):
                S=tuple(zip(T,m))
                tested+=1
                a=make(S)
                if a:W[S]=a
    def compatible(s,t):
        if s==t:return True
        a,A=W[s][:2];b,B0=W[t][:2]
        def dot(f):return sum(C[i][j]*f(m)*f(l) for i,m in s for j,l in t)
        # Bounds for 4ND^2 times the negative inner product.
        low=isqrt(a*b)-dot(up)
        high=isqrt(A*B0)+1-dot(lo)
        if low<=0<=high:return True
        if any(high>=2*N*D*lo(m) and low<=2*N*D*up(m) for m in z):return True
        return 10*high>=9*4*N*D*D
    def proof(candidate,live):
        A=P.copy()
        for t in live:
            if candidate and not compatible(candidate,t):continue
            for i,u in W[t][3].items():A[i]=min(A[i],u)
        Y=W[candidate][2] if candidate else [0]*N
        return energy(Y,A)
    print('A',r,'enumerated',tested,'active',len(W))
    live=list(W)
    while True:
        v=proof(None,live)
        if v>=M:
            print('  residual',len(live),'joint lower * 10^9',v)
            return
        data={s:proof(s,live) for s in live}
        removed=[u for u in data.values() if u>=M+M//1000]
        assert removed
        print('  eliminated',len(removed),'minimum * 10^9',min(removed))
        live=[s for s in live if data[s]<M+M//1000]
if __name__=='__main__':
    for r in (22,23,24,25):run(r)

