"""Independent integer proof for a whole finite A chain. No archive data."""
from itertools import combinations,product
from math import isqrt
from pathlib import Path
import json
assert __debug__
S=10**12
def root(a,b=1):
    assert a>=0 and b>0
    return isqrt(S*S*a//b)
def J(a,b):
    t=root(a,b)
    assert t<=S
    return S*t//(S+isqrt(S*S-t*t)+1)
contacts=[S,root(2),(S+root(5))//2,root(3)]
# values of twice a contact lie in [v/S,(v+1)/S]
cert={}; log=[]
def solve(n,threshold):
    N=n+1
    V=list(range(n)); E=list(range(1,n-2))
    C=[[2*(min(i,j)+1)*(n-max(i,j))for j in V]for i in V]
    D=[C[i][i] for i in V]
    K=[[root(C[i][j]**2,D[i]*D[j]) for j in V] for i in V]
    P={}
    for i in E:
        k=K[i][i+1]
        P[i]=(S+k)*(S+k-root(2*(S-k),S)-1)//(4*(k+1))
    W={};cnt=0;H=4*N*S*S
    # Enumerate position sets before assigning labels. Reject by exact
    # Schur bound with all contacts set to half.
    for r in range(1,4):
        for L in combinations(V,r):
            cnt+=4**r
            def residual(i):
                return sum(D[i]*C[k][l]-C[i][k]*C[i][l] for k in L for l in L)-4*N*D[i]
            T=[i for i in E if max(residual(i),residual(i+1))<=0 and min(residual(i),residual(i+1))<0]
            if not T:continue
            for a in product(contacts,repeat=r):
                w=tuple(zip(L,a))
                h=sum(C[k][l]*b*c for k,b in w for l,c in w)-H
                u=sum(C[k][l]*(b+1)*(c+1) for k,b in w for l,c in w)-H
                if u<=0:continue
                if h==0 and all(x==S for x in a):continue
                h=max(0,h)
                B=[sum(C[i][k]*b for k,b in w)for i in V]
                A=[B[i]+sum(C[i][k]for k in L)for i in V]
                pairs=[i for i in T if all(A[j]**2>=h*D[j]for j in (i,i+1))]
                if not pairs:continue
                Y=[]
                for i in V:
                    y=[S]
                    if A[i]**2>=h*D[i]:y.append(J(h*D[i],A[i]**2))
                    if A[i]**2>=h*D[i] and B[i]**2<=u*D[i]:y.append(S-root(N,D[i])-1)
                    if B[i]**2<=u*D[i]:
                        y.extend([J(B[i]**2,u*D[i]),S-root(u,H)-1+root(B[i]**2,H*D[i])])
                    Y.append(max(0,min(y)))
                M={}
                for i in pairs:
                    q=max(Y[i]+Y[i+1],(S+K[i][i+1])*max(Y[i],Y[i+1])//S)//2
                    if q<P[i]:M[i]=q
                if M:W[w]=(h,u,M,Y)
    def ok(w,z):
        h,u=W[w][:2];g,v=W[z][:2]
        l=isqrt(h*g)-sum(C[i][j]*(b+1)*(c+1) for i,b in w for j,c in z)
        r=isqrt(u*v)+1-sum(C[i][j]*b*c for i,b in w for j,c in z)
        return r*10>=9*H or l<=0<=r or any(l*2*S<=(a+1)*H and r*2*S>=a*H for a in contacts)
    # The floating iteration only proposes multipliers. Recheck by
    # expanding the square in the original zero-sum coordinates.
    pairs=[(i,i)for i in V]+[(i,i+1)for i in E]
    U=[[(K[i][j]+K[k][j])/(2*S)for j in V] for i,k in pairs]
    def level(w):
        price=P.copy()
        for z in W:
            if w and w!=z and not ok(w,z):continue
            for i,y in W[z][2].items():price[i]=min(price[i],y)
        y=(W[w][3] if w else [0]*n)+list(price.values())
        a=[0.]*len(y); b=[0.]*n
        for it in range(60 if threshold==1000 else 80):
            for k,(i,j) in enumerate(pairs):
                t=max(-a[k],(2*y[k]/S-b[i]-b[j])/(U[k][i]+U[k][j]))
                if abs(t)>1e-14:
                    a[k]+=t
                    for e,v in enumerate(U[k]):b[e]+=t*v
        a=[max(0,round(x*S)) for x in a]
        mass=[0]*n
        for (i,j),x in zip(pairs,a):mass[i]+=x;mass[j]+=x
        # Unit dual vector i (one-based r=i+1) has values
        # (N-r)/sqrt(N*r*(N-r)) and -r/sqrt(N*r*(N-r)).
        lo=[0]*N;hi=[0]*N
        for r,x in enumerate(mass,1):
            d=N*r*(N-r)
            for j in range(N):
                c=N-r if j<r else -r
                z=root(c*c,d)
                lo[j]+=x*(z if c>0 else -z-1)
                hi[j]+=x*(z+1 if c>0 else -z)
        num=8*S*S*sum(x*t for x,t in zip(a,y))-sum(max(u*u,v*v)for u,v in zip(lo,hi))
        return num//(4*S**3),a
    out=[];initial=len(W)
    while True:
        num,a=level(None)
        if num>S:
            out.append([[None,num,a]])
            break
        killed=[]
        for w in W:
            num,a=level(w)
            if num>=S+S//threshold:killed.append([w,num,a])
        assert killed, (n,len(W),num,list(W)[:3])
        for w,_,_ in killed:del W[w]
        out.append(killed)
    cert[n]=out
    t=f'A{n} raw {cnt} kept {initial} rounds {[len(q)for q in out[:-1]]} min {min(b for q in out for w,b,a in q)}/{S} final {out[-1][0][1]}/{S}'
    print(t,flush=True); log.append(t)
if __name__=='__main__':
    for threshold,stem in [(2000,'chain_ref'),(1000,'chain_milli')]:
        cert.clear();log.clear()
        print('threshold 1+1/',threshold)
        for n in range(22,26):solve(n,threshold)
        Path(__file__).with_name(stem+'.json').write_text(json.dumps(cert),encoding='utf8')
        Path(__file__).with_name(stem+'.log').write_text('\n'.join(log)+'\n',encoding='utf8')
