"""Cross-check normalized roots, affine support and set partitions."""
from sprig import *
from itertools import combinations
from collections import defaultdict
from pivotcheck import inv,matrix
from together25 import dot26,vectors26

@lru_cache(None)
def gram(t):
    A,K,G=shape(t)
    r=len(A)
    if t=='I2':
        assert A==(1,3)and G==((2,-3),(-3,6))
    else:
        s='E' if t=='X8'else t[0]
        assert (A,G)==matrix(s,r)
        assert K==tuple(tuple(2*v for v in row)for row in inv(s,r,-1))
    for i in range(r):
        assert K[i][i]*A[i]==d2(t)[i]
        for j in range(r):
            assert K[i][j]>0
            assert sum(K[i][l]*G[l][j] for l in range(r))==2*(i==j)
            assert K[i][j]**2==vectors(t)[0][i][j]*K[i][i]*K[j][j]
    return A,K

@lru_cache(None)
def audit_support(t):
    A,K=gram(t);r=len(A)
    got=set()
    # Calculate squared length and every squared projection by summing
    # normalized inverse Gram entries for each support of size one or two.
    for i in range(r):
        for j,u in enumerate([3,4,6,0],1):
            m=Q(j*A[i],4)*K[i][i]
            if m>1 or Q(3,4)<m<1:continue
            P=tuple(j*A[i]*x*x/(4*K[k][k]) for k,x in enumerate(K[i]))
            got.add((((i,u),),m,P))
        for j in range(i):
            a=4-A[i]*K[i][i]-A[j]*K[j][j]
            b=4*A[i]*A[j]*K[i][j]**2
            if a<0 or a*a<b:continue
            assert a*a==b and A[i]==A[j]==1
            P=tuple((x+y)**2/(4*K[k][k])for k,(x,y)in enumerate(zip(K[i],K[j])))
            got.add((((j,3),(i,3)),Q(1),P))
    assert len(got)==len(support(t))and set(support(t))==got
    v=set()
    for s,m,R in got:
        for a in [Q(1,4),Q(1,2),Q(523,800)]:
            if t in ('E8','X8')and ((a==Q(1,4))!=(t=='E8')):continue
            v.add((s,m,R,a))
    assert len(v)==len(variants0(t))and v==set(variants0(t))
    return v

@lru_cache(None)
def groups(F):
    # Accumulate counts by squared length and number of strict cuts.
    v=Counter({(None,0,0):1})
    for t in F:
        g=Counter()
        for s,m,R,a in audit_support(t):
            for (b,y,n),count in v.items():
                if b and b!=a or y+m>1:continue
                g[a,y+m,n+int(max(R)>a)]+=count
        v=g
    return sum(x for (a,y,n),x in v.items()if y==1 and (a>Q(1,2)or n<=1))
def words(n):
    if not n:yield ();return
    for a in words(n-1):
        for j in range(2+max(a,default=-1)):yield a+(j,)
def check(F):
    supplied=ac(F)
    dist=Counter()
    seen=set()
    for O,J in supplied:
        assert len(O)==len(J)==len(F)
        assert (O,J)not in seen
        seen.add((O,J))
        v=defaultdict(list)
        for t,o,j in zip(F,O,J):
            assert o in audit_support(t)
            v[j].append(o)
        for A in v.values():
            assert sum(m for s,m,R,a in A)==1
            b=A[0][-1]
            assert all(a==b for s,m,R,a in A)
            assert b>Q(1,2)or sum(max(R)>b for s,m,R,a in A)<=1
        dist[J]+=1
    from math import prod
    for J in words(len(F)):
        c=prod(groups(tuple(t for t,i in zip(F,J)if i==j))for j in set(J))
        assert dist.pop(J,0)==c
    assert not dist
    return len(supplied)
def main():
    assert Q(523,800)<(3+low(5))/8<(3+high(5))/8<Q(655,1000)
    assert 8*Q(9,10)**3-4*Q(9,10)**2-4*Q(9,10)+1<0
    v=next(x for x in vectors26('E',8,0,4)if x[2]==7)
    w=next(x for x in vectors26('E',8,6,1)if x[2]==5)
    assert dot26(v,v)+dot26(w,w)==Q(73,75)
    for n in (23,22):
        total=0;num=0
        for raw,F,P in rows24('brace'+str(n)):
            if scope(F):
                total+=check(tuple(F[:-1]));num+=1
        print(n,num,'forests,',total,'labelled partitions')
    print(audit_support.cache_info().currsize,'diagrams with Gram and support checks')
if __name__=='__main__':main()
