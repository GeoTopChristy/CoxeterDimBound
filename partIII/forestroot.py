"""Independent rootcase bounds at the strict A1 exception."""
from forestgeom import Q,root,J,M
from functools import lru_cache
from itertools import combinations_with_replacement
Z=10**18
def ceilroot(x):return root(Z*Z*x.numerator,x.denominator)[1]
def floorroot(x):return root(Z*Z*x.numerator,x.denominator)[0]
def jm(x):return J(x.numerator,x.denominator)
@lru_cache(None)
def finite(s,i,vec):
    u=Q(i+1,100)
    y=min(M-(i+1)*10**7,jm(1/(1+4*u*u)))
    if s[0]in 'HI'or s=='A1':return y*y//M
    k=ceilroot(min(map(min,vec(s)[0])))
    return 2*Z*y*y//(M*(Z+k))
@lru_cache(None)
def ideal(s,u,vec):
    if s[0]=='H':return M
    G,B=vec(s)
    best=M
    for b in B:
        for gamma in (Q(1,4),Q(1,2),Q(13,20)):
            if s=='X8' and gamma==Q(1,4):
                assert len(B)==1 and max(b)==1
                continue
            V=[]
            for v in b:
                # Any cutoff with time coefficient <1 belongs to this
                # cusp and completes the factor containing the chosen root.
                r=gamma/v
                y=max((100-u)*M*floorroot(r)//(200*Z),jm(min(Q(1,2),r)))
                if gamma<Q(13,20):
                    if r<1:y=max(y,jm(r))
                    if r==1:y=max(y,M//2)
                    if r>1:y=max(y,min(jm(1/r),M*(Z-ceilroot(gamma)+floorroot(v))//Z))
                V.append(y)
            cost=max(Z*(V[a]+V[c])**2//(2*M*(Z+ceilroot(G[a][c])))for a,c in combinations_with_replacement(range(len(b)),2))
            best=min(best,cost)
    return best

def verify(F,P,vec,stats):
    assert F.count('a1')==1 and P[F.index('a1')]==0
    n=F.count('E8')
    E=sum(v for t,v in zip(F,P)if t=='E8')
    if n:assert E==(172721240 if n==1 else n*281250000)
    other=[(s,v)for s,v in zip(F,P,strict=True)if s not in ('E8','a1')]
    assert all(s.isupper()for s,v in other)
    if not n:
        for i in range(71):
            a=Q(i,100)
            cost=M*i*i*Z*Z//(10000*(Z+ceilroot(1+a*a))**2)
            cost+=sum(max(p,finite(s,i,vec))for s,p in other)
            assert cost>=M,(F,i,'finite',cost)
            stats['finite']+=1
    assert sum(P)+71*71*100000>=M
    for i in range(71):
        if sum(P)+i*i*100000>=M:break
        cost=i*i*100000
        if n:cost+=max(E,n*ideal('E8',i+1,vec))
        cost+=sum(max(p,ideal(s,i+1,vec))for s,p in other)
        assert cost>=M,(F,i,'ideal',cost)
        stats['ideal']+=1
    stats['a1']+=1
    if n>1:stats['multiple']+=1

def read(base,name):
    out={}
    for x in (base/(name+'.tsv')).read_text().splitlines()[1:]:
        z,t,w=x.split()
        assert z+':'+t not in out
        out[z+':'+t]=list(map(int,w.split(',')))
    return out
def audit(n,first,base,data,vec):
    from collections import Counter
    stats=Counter()
    if n<=23:
        remaining=read(base,'first'+str(n))
        for (F,z),P in first:
            k=z+':'+'+'.join(F)
            if k in remaining:assert remaining[k]==P
            else:
                verify(F,P,vec,stats)
                stats['first']+=1
        D=data('refine'+str(n))
        last=read(base,'refine'+str(n))
    else:
        remaining=read(base,'start'+str(n))
        D=data('reduce'+str(n))
        last=read(base,'reduce'+str(n))
    assert set(D)==set(remaining) and set(last)<=set(remaining)
    for k,P in remaining.items():
        F=k.split(':')[1].split('+')
        if 'a1'not in F:continue
        if n<=23:
            for i,kind,v,h in D[k]:
                assert kind==0 and F[i]not in ('E8','a1')
                assert P[i]<v<=M-sum(P)+P[i]
                assert all(p==P[i]for s,p in zip(F,P)if s==F[i])
                P=[v if s==F[i]else p for s,p in zip(F,P)]
        elif k not in last:assert D[k]==[]
        if k in last:assert last[k]==P
        elif sum(P)<M:verify(F,P,vec,stats)
    print('rank',n,'strict A1',sorted(stats.items()),flush=True)

