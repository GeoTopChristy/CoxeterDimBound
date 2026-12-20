"""Third pass, separating the possible unique exceptional component."""
import targets as t
from targets import *
from itertools import combinations_with_replacement
@lru_cache(None)
def pure(T):
    if T==U:return ()
    C,E,N=graph(T)
    def go(a,m):
        if m>1:
            h=m-1
            if not critical(T,a,0,h):
                B=[sum(row[k]for k in a)**2/(4*row[i]) for i,row in enumerate(C)]
                if max(B)>h:
                    Y=[J(h/u)if u>h else M-rt(1/row[i])-1 if u==h else min(J(u/h),M-rt(h)-1+rt(u)) for i,(u,row) in enumerate(zip(B,C))]
                    yield a,h,Y
        for k in range(a[-1]+1 if a else 0,len(C)):
            n=m+(C[k][k]+2*sum(C[k][i]for i in a))/4
            if n<Q(3,2):yield from go(a+(k,),n)
    L=list(go((),Q(0)))
    if T==(2,'A'):
        for i in range(2):
            L.append(((i,i),Q(1,3),[J(Q(1,4)) if j==i else M-rt(Q(3,4))-1 for j in range(2)]))
    for a,q,h,Y,w in block(T).V:
        if q==0 and h<Q(1,2) and not critical(T,a,q,h):
            assert any(j==a for j,g,y in L)
    return L

@lru_cache(None)
def external(S,H,F,G):
    b=block(S)
    C=graph(S)[0]
    P=b.P.copy()
    for a,q,h,Y,L in b.V:
        if h>=H and not critical(S,a,q,h):
            for i,s in L.items():P[i]=min(P[i],s)
    low=[min(J(F),max(G,M-rt(1/row[i])-1)) for i,row in enumerate(C)]
    return b.certify(low,P)
@lru_cache(None)
def precalc(T,k):
    a,h,Y=pure(T)[k]
    b=block(T)
    C,E,N=graph(T)
    L=b.P.copy()
    for j,(s,q,g,W,p) in enumerate(b.V):
        if critical(T,s,q,g):continue
        u=sum(C[i][l]for i in a for l in s)/4
        if not(q==0 and s==a) and h*g<u*u:continue
        for i,cost in p.items():L[i]=min(L[i],cost)
    own=b.certify(list(map(max,Y,b.f)),L)
    H=1/(4*h)
    F=H/(1+H)
    for l,row in enumerate(C):
        q=row[l]/4
        if q>=1:continue
        g=sum(row[i] for i in a)**2/(16*h)
        if g<q:continue
        H=min(H,g)
        F=min(F,g/(1+g-q))
    return own,H,F,M-rt(h)-1
@lru_cache(None)
def pureout(T,k,S):
    own,H,F,G=precalc(T,k)
    return external(S,H,F,G)
@lru_cache(None)
def ray(T):
    C=graph(T)[0]
    assert T[1]=='A'
    d=C[0][0]/4
    b=block(T)
    if T==U:return 0
    P=b.P.copy()
    for a,q,h,Y,w in b.V:
        if critical(T,a,q,h):continue
        u=sum(C[0][j]for j in a)/4
        # sqrt(d)*b_0 = u.  A smaller than b_0, or positive pairing <1/2.
        if d*h<u*u or u*u<d*h<(u+Q(1,2))**2:continue
        for i,s in w.items():P[i]=min(P[i],s)
    y=b.f.copy();y[0]=M-rt(1/C[0][0])-1
    return b.certify(y,P)
@lru_cache(None)
def rayout(T,S):
    # Correct specialization of targets.score: d=s^2, no E8 coupling.
    R=graph(T)[0][0][0]/4
    H=1/(4*R)
    key=('ray',T)
    t.data[key]=(R,H,H/(1+H))
    t.special[key]=R
    return score(key,S,1)
@lru_cache(None)
def isoout(S,j):
    h=Q(j,60)
    H=1/(4*h)
    return external(S,H,H/(H+1),M-rt(h)-1)
def cases(F):
    a=[];c=[]
    for i,T in enumerate(F):
        out=F[:i]+F[i+1:]
        a.append(free(T,out,True))
        c.append(free(T,out,False))
    reg=sum(a)
    yield 'ordinary',reg
    for i,T in enumerate(F):
        if i and F[i-1]==T:continue
        if reg-a[i]+c[i]>=M:continue
        rem=[(S,a[j])for j,S in enumerate(F) if j!=i]
        if T==U:
            best=M
            for j in range(1,21):
                base=J(Q(j-1,60+j-1))**2//M
                best=min(best,base+sum(max(v,isoout(S,j)) for S,v in rem))
            yield 'isolated',best
        for k,(s,h,y)in enumerate(pure(T)):
            own=precalc(T,k)[0]
            if reg-a[i]+own>=M:continue
            yield 'pure'+name([T])+'_'+str(k),max(c[i],own)+sum(max(v,pureout(T,k,S))for S,v in rem)
        if T[1]=='A':
            yield 'ideal'+name([T]),max(c[i],ray(T))+sum(max(v,rayout(T,S)) for S,v in rem)
if __name__=='__main__':
    t.freeblocks={T:freeblock(T)for T in [AA,DD,EE]}
    for T in indices:
        C,E,N=graph(T)
        assert [i for i,row in enumerate(C) if row[i]<2]==(sorted({0,len(C)-1})if T[1]=='A' else [])
    for n in range(25,21,-1):
        lines=Path('second'+str(n)+'.tsv').read_text().splitlines()
        out=[]
        num=Counter()
        for row in lines:
            title,p=row.split('\t')
            F=decode(title)
            rem=[k for k in p.split() if not k.startswith('free=')]
            if p.startswith('free='):
                rem.extend(k+'='+str(v) for k,v in cases(F)if v<M)
            if rem:
                num.update(set(k.split('=')[0].split('_')[0]for k in rem))
                out.append(title+'\t'+' '.join(rem))
        Path('third'+str(n)+'.tsv').write_text('\n'.join(out)+'\n',encoding='utf8')
        print(n,len(lines),len(out),num,flush=True)

