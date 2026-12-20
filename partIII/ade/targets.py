"""Second pass on the disconnected ADE list. Uses only the local checker."""
from blocks import *
from pathlib import Path
U=(1,'A')
AA=(9,'A')
DD=(9,'D')
EE=(8,'E')
special={AA:Q(1,20),DD:Q(1,8),EE:Q(1,4)}
# For each designated wall, squared height, ordinary height floor, t^2 floor,
# ideal floor and the price of its own component.
data={AA:(Q(9,20),Q(9,5),Q(49,60)),DD:(Q(1,2),Q(2),Q(2,3)),EE:(Q(1,4),Q(1),Q(1,2))}
@lru_cache(None)
def block(T):
    if T==U:
        b=object.__new__(Block)
        b.r=1;b.K=[[M+1]];b.V=[];b.P=[];b.E=[]
        return b
    return Block(T)
def critical(T,a,q,h):
    if T not in special:return False
    return h==special[T] and q==(Q(1,4) if T==EE else 0) and len(a)==1
def source(T):
    b=block(T)
    C,E,N=graph(T)
    d,cap,F=data[T]
    v=[w for w in b.V if critical(T,*w[:3])]
    assert len(v)==(1 if T==EE else 2)
    cost=M
    for (l,),q,h,Y,L in v:
        assert l in {AA:[2,6],DD:[7,8],EE:[6]}[T]
        ideal=[i for i,row in enumerate(C) if row[l]**2==4*h*row[i]]
        assert len(ideal)==int(T!=EE)
        if ideal:
            k=ideal[0]
            assert C[k][k]/4==d
            assert d/h in [4,9]
            # The null vector with coefficient sqrt(d/h) at c
            # has retained coefficients sqrt(d/h)*omega_l/2 - sqrt(d)*u_k.
            co=[(isqrt((d/h)//1)*row[l]-row[k])/2 for row in C]
            assert co[k]==0 and min(co[:k]+co[k+1:])==1
        else:
            co=[row[l]/2 for row in C]
            assert min(co)>=1
        assert all(x.denominator==1 for x in co)
        assert F<=1/(4*h+1) and cap<=1/(4*h)
        for k,row in enumerate(C):
            u=row[k]/4
            if u>=1 or k in ideal:continue
            a=row[l]**2/(16*h)
            assert a>=cap and a/(a+1-u)>=F
        cost=min(cost,b.certify(Y,[0]*len(E)))
    return cost
@lru_cache(None)
def supports(T):
    # W has norm 1, all its simple pairings nonnegative; here record its part in T.
    C,E,N=graph(T)
    def rec(a,s):
        if a:yield a,s
        for j in range(a[-1]+1 if a else 0,len(C)):
            u=s+(C[j][j]+2*sum(C[j][i]for i in a))/4
            if u<=1:yield from rec(a+(j,),u)
    w=list(rec((),Q(0)))
    if T==U:w.append(((0,0),Q(1)))
    return w

C8=graph(EE)[0]
tau=sorted({row[i]/row[6]**2 for i,row in enumerate(C8)})
assert min(tau)==Q(1,4) and max(tau)==Q(1,2)
def joint(q,r,z): # t_j^2 in [q,r], ||x_E||^2 <= z
    value=J(q)
    for a in tau:
        if a+r>=1:continue
        B=M-rt(1-a-q)-rt(a*z)-2
        if B>0:value=max(value,B*M//(rt(r)+1))
    return value
@lru_cache(None)
def usual(T,z):
    R,F,q=data[T]
    if T!=EE:return J(q)
    return min(joint(Q(i,160),Q(i+1,160),z)for i in range(80,160))
@lru_cache(None)
def score(T,S,z):
    R,H,q=data[T]
    ideal=M-rt(special[T])-1
    b=block(S)
    C,E,N=graph(S)
    vs=[max(ideal,M-rt(1/row[i])-1)
        for i,row in enumerate(C)]
    base=usual(T,z)
    P=b.P.copy()
    for _,_,h,_,L in b.V:
        if h<H:continue
        for i,s in L.items():P[i]=min(P[i],s)
    low=[min(base,v) for v in vs]
    best=b.certify(low,P)
    for a,m in supports(S):
        if Q(3,4)<m<1:continue
        B=[sum(row[k]for k in a)**2/(4*row[i])for i,row in enumerate(C)]
        if max(B)<=R:continue
        y=[]
        for i,u in enumerate(B):
            if u>R:
                v=joint(R/u,R/u,z) if T==EE else J(R/u)
            elif u==R:v=vs[i]
            else:v=min(vs[i],max(base,J(u/R)))
            y.append(v)
        # x dot W strictly below 1/2
        if sum(rt(C[j][j])*y[j] for j in a)>=M*M:continue
        if any(rt(u)*v*2>=M*M for u,v in zip(B,y)):continue
        L=P.copy()
        for i,(j,k) in enumerate(E):
            if min(B[j],B[k])>=R and max(B[j],B[k])>R:L[i]=min(L[i],(y[j]+y[k])//2)
        best=min(best,b.certify(y,L))
    return best

@lru_cache(None)
def free(S,out,normal):
    if S==U:return J(Q(1,4))**2//M if normal else 0
    b=block(S)
    if S not in special:return b.lower(normal,out)
    # use same tree with critical walls forbidden
    alt=freeblocks[S]
    return alt.lower(normal,out)
def freeblock(S):
    b=block(S)
    from copy import copy
    c=copy(b)
    c.V=[(a,q,h,Y,{} if critical(S,a,q,h)else W) for a,q,h,Y,W in b.V]
    c.memo={}
    return c
def freeprice(F):
    full=loss=0
    for i,S in enumerate(F):
        out=F[:i]+F[i+1:]
        u=free(S,out,True)
        full+=u
        loss=max(loss,u-free(S,out,False))
    return full-loss
def split(F):
    yield 'free',freeprice(F)
    for T in [AA,DD,EE]:
        if T not in F or T==EE and U not in F:continue
        rem=list(F);rem.remove(T)
        if T==EE:rem.remove(U)
        lo=src[T]
        best=M
        for hi in ([18,19,20,22,24,26,28,30,33,36,40,45,50,55,60,70,80,100] if T==EE else [100]):
            if hi*M<=lo*100:continue
            Z=Q(hi,100)
            v=lo+sum(score(T,S,Z)for S in rem)
            best=min(v,best)
            lo=M*hi//100
        yield name([T]),best

def decode(s):
    return tuple((int(x[1:]),x[0]) for x in reversed(s.split('+')))
if __name__=='__main__':
    src={T:source(T)for T in special}
    print('Targeted projections',src,flush=True)
    freeblocks={T:freeblock(T)for T in special}
    for n in range(25,21,-1):
        A=Path('remaining'+str(n)+'.tsv').read_text().splitlines()
        num=Counter()
        out=[]
        for row in A:
            title,p=row.split()
            F=decode(title)
            assert sum(s[0]for s in F)==n
            rem=[(k,str(p)) for k,p in split(F) if p<M]
            if rem:
                out.append(title+'\t'+' '.join(k+'='+p for k,p in rem))
                num.update(k for k,p in rem)
        Path('second'+str(n)+'.tsv').write_text('\n'.join(out)+'\n',encoding='utf8')
        print(n,len(A),len(out),num,flush=True)

