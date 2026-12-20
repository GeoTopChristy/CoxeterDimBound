"""Second audit of the rank-one/two and simultaneous replacement steps."""
from lowcheck import *
from itertools import combinations
import weavelow as w
d0=Q(97,200)
def L(t):return price(t)**2//M
def constants():
    _,full,tags=initial()
    assert {'B2','I2','A1'}<=tags
    # Multi-component correction: if m<3/4, two exterior pieces must both
    # exceed 1/4. The next possible contribution is 1/3.
    for x,q in [(Q(1,3),Q(2,3)),(Q(1,4),Q(3,4)),(Q(1,2),Q(1,2))]:
        assert x/(1+x-q)>=Q(1,2)>d0
    # The two-entry restriction gives at least 4/3. Three entries
    # on a connected subchain give at least 3/2.
    for t,d in [('A2',Q(4,3)),('A3',Q(3,2)),('B2',2)]:
        a,_,R,k=ra.diagram(t)
        assert min(Q(b*R[i][i],k)for i,b in enumerate(a))==d
    assert Q(1,3)<3*d0/4<Q(3,8)
    assert (1-sqrt(Q(1,2),1))**2*M>=85786437
    assert L(Q(2,3))>267000000 and (Q(3,2)-sqrt(Q(3,8),1))**2>Q(267,1000)
    assert (1-Q(5,8))**2*M>L(Q(1,3))
    assert L(d0)==164391732 and L(Q(1,3))==101020514
    assert L(Q(4,9))==145898033>=145898032
    w.exact_rank()
def singleton(F,P):
    E=[i for i,s in enumerate(F)if s.lower()=='a1']
    return all(sum(P)-P[j]+267000000>=M for i in E if F[i]=='A1' for j in E)
def small(n):
    C=Counter();left=[]
    for z,F,P,line in lines('pair'+str(n)):
        marks=set(t for t in F if t.islower())
        cheap=Q(1,3)if 'a1'in marks else Q(4,9)if 'a2'in marks else d0
        W=[max(v,(145898032 if cheap==Q(4,9) else L(cheap))if t=='I2'else L(d0)if t=='B2'else 0)for t,v in zip(F,P)]
        if sum(W)>=M:C['two']+=1;continue
        if singleton(F,W):
            g=L(Q(1,4))if 'a1'in marks else L(Q(1,3))if marks else 85786437
            W=[max(v,g)if t=='A1'else v for t,v in zip(F,W)]
            if sum(W)>=M:C['one']+=1;continue
            if 'a1'in marks:
                J=[i for i,t in enumerate(F)if t in ['A1','I2']]
                def feasible(S):
                    C['choices']+=1
                    P1=W[:]
                    for j in J:
                        if j not in S:P1[j]=max(P1[j],L(Q(1,3)if F[j]=='A1'else d0))
                    if sum(P1)>=M:return False
                    for count in (2,3):
                        for group in combinations(S,count):
                            u=sum(Q(1,4)if F[j]=='A1'else Q(1,3)for j in group)
                            if u<1 and sum(P1)+L(u)>=M+sum(P1[j]for j in group):return False
                    return True
                if not any(feasible(S)for k in range(len(J)+1)for S in combinations(J,k)):
                    C['swap']+=1;continue
        else:C['wide']+=1
        left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,W)))
    assert left==tab('tiny'+str(n)) and len(left)=={22:590,23:165}[n]
    print(n,'small',len(left),sorted(C.items()),flush=True)
@lru_cache(None)
def details(t):
    if t in ['A1','I2']:
        return Q(1,4),True,(Q(1,4)if t=='A1'else Q(1,3),),True
    n=int(t[1:])
    a,_,C,k=ra.diagram('X8' if t=='E8'else t.upper())
    h0=None
    for S,q in (w.choose(t) if t!='E8'else [(((6,3),),6)]):
        ((i,l),)=S
        assert l==3 and q in (0,6)
        m=Q(a[i]*C[i][i],4*k)
        if q:assert m==1
        h=m+Q(q,24)-1
        assert h>0
        short=bool(q) and all(a[i]*a[j]*C[i][j]**2>=4*k*k for j in range(n))
        D=[4*h*Q(k*C[j][j],a[i]*C[i][j]**2) for j in range(n)]
        if t=='D8':
            assert q==6 and i>=6 and D[2]==Q(2,3) and D[i]==Q(1,4)
            assert D[i]*D[2]*C[i][2]**2==Q(C[i][i]*C[2][2],16)
        cur=h,bool(q),tuple(sorted(set(x for x in D if x<1))),short
        assert h0 is None or cur==h0
        h0=cur
    assert h0 is not None
    return h0
@lru_cache(None)
def group(T):
    rows=[details(t)for t in T]
    if len(T)==2 and not all(x[1]for x in rows):
        p=rows[0][0]*rows[1][0]
        if not valid(sqrt(p),sqrt(p,1)):return M
    limit=max([0]+[L(sum(D))for D in product(*(x[2]for x in rows))if sum(D)<1])
    if T==('D8','D8'):
        limit=max(limit,lower(2*(1-sqrt(Q(1,12),1))**2/Q(17,12)))
    return limit
def enough(F,P,W,C):
    # For each actual subset, maximize over disjoint groupings by appending
    # groups of size <=3 to every subset already priced.
    I=[j for j,s in enumerate(F)if s in W]
    for k in range(len(I)+1):
        for choices in combinations(I,k):
            C['selections']+=1
            S=tuple(i for i,s in enumerate(F)if s=='E8'or i in choices)
            if 'a1'not in F and any(details(F[i])[3] for i in S):continue
            if set(F)&{'H3','H4'} and any(details(F[i])[1] for i in S):continue
            value=sum(max(v,W.get(s,0)) for i,(s,v)in enumerate(zip(F,P)) if i not in S)
            dp={frozenset():value}
            for size in (1,2,3):
                for G in combinations(S,size):
                    t=group(tuple(sorted(F[i]for i in G)))
                    if size==1:t=max(t,P[G[0]])
                    for A,val in list(dp.items()):
                        if A.isdisjoint(G):
                            B=A.union(G)
                            dp[B]=max(dp.get(B,0),val+t)
            assert dp[frozenset(S)]>=M,(F,P,W,S,dp)
def auditweave(n):
    C=Counter();book=data('weave'+str(n));left=[]
    for z,F,P,line in lines('tiny'+str(n)):
        row=book.pop(z+':'+'+'.join(F),None)
        if row is None:left.append(line);continue
        assert F.count('E8')<=1
        W=w.fixed(F,P)
        if W:
            assert 'a1'in F and singleton(F,P)
            for t,val in W.items():
                assert t in ('A1','I2')and val<=L(d0 if t=='I2'else Q(1,3))
        for t,(v,h)in row.items():
            i=F.index(t)
            assert all(x==P[i]for u,x in zip(F,P)if u==t)
            b,flag,cap=r.select(F,P,z,i,0)
            assert P[i]<v<=cap
            details(t)
            if t=='X8':w.gone(b,[(((6,3),),6)])
            w.gone(b,w.choose(t))
            prove(C,F,P,i,b,v,h,skip=w.choose(t))
            W[t]=v
        enough(F,P,W,C)
    assert not book and left==tab('weave'+str(n)) and len(left)=={22:426,23:108}[n]
    print(n,'weave',len(left))
    total(C,*{22:(214,1754),23:(75,1183)}[n])
if __name__=='__main__':
    r.configure()
    constants()
    for n in (23,22):small(n);auditweave(n)
