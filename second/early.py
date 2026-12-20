from reduce import *
from joint import dn,up
def strategies(z,F):
    if 'E8'in F:return
    if z=='all':
        if F[0]=='D16'and set(F)&{'a2','a3','a4','b2','i2'}:yield 0,'16',4
        if all(s.isupper()for s in F):
            if F[0]=='D17':yield 0,'17',2
            for i,s in enumerate(F):
                if s in 'D12 D16 D17 D18 D19 D20 D21 D8 D9 B6 X8'.split()and s not in F[:i]:yield i,'pure',4
    for i,s in enumerate(F):
        if s.islower() and rank(s)>=3 and s[0] in 'abdefx':
            if z=='low':
                assert s in ('a9','d9')
                yield i,'low',1
                return
            if z=='ordinary':yield i,z,1
            first={'a10':1,'a11':1,'d10':2,'d11':3}.get(s,1)
            for d in [first]+[u for u in range(1,5) if u!=first]:yield i,'pure',d
def force(tr,z,F,P,db):
    h=db.pop(tr.key)
    if h is None:return P
    a,(tasks,more)=h
    assert a>=0
    i,mode,d=list(strategies(z,F))[a]
    t=F[i]
    tr.msg.extend([t,mode,d])
    r=rank(t)
    v=R(r,2*r+2)if t[0].upper()=='A' else R(1,2)
    a=R(d,8)
    for k in range({'17':2,'low':0}.get(mode,1)):
        b=make(F,P,i,'refine')
        if mode in ('16','17'):excise(b,*([2] if k else [r-2,r-1]))
        else:cut(b,lambda S,m,x,y,q,z:m or y>a)
        tr.check(b,b.flag,cap(P,i),tasks.pop(0))
    assert not tasks
    if mode in ('16','ordinary'):
        assert not more
        return
    Y={}
    for k,s in enumerate(F):
        if i==k:continue
        assert s.isupper()
        p,Y[k]=improvements(s,a,v)
        P[k]=max(p,P[k])
    for k,u,w in more:
        assert i!=k and 0<=k<len(F)and P[k]<u<=cap(P,k)
        b=normal(make(F,P,k),Y[k])
        normal(b,K.directions(*K.params24(F,k),cap(P,k)))
        cut(b,lambda S,m,x,y,q,z:y>=(min(v,1/(4*a))if m else 1/(4*a)))
        tr.check(b,True,u,w)
        P[k]=u
    assert sum(P)>=M
def cost(q):return j(q)**2//M
Y=cost(R(1,3))
Z0=cost(R(485,1000))
assert (Y,Z0)==(101020514,164391732)
def wide(F,P):
    return 'A1'in F and sum(t.lower()=='a1'for t in F)>=2 and max(v for t,v in zip(F,P)if t.lower()=='a1')>sum(P)+267000000-M
def tiny(tr,z,F,P,db):
    floor=Y if 'a1'in F else cost(R(4,9)) if 'a2'in F else Z0
    L=[max(p,{'I2':floor,'B2':Z0}.get(t,0))for t,p in zip(F,P)]
    if sum(L)>=M:return
    if wide(F,L):return L
    m=cost(R(1,4)) if 'a1'in F else Y if any(t.islower()for t in F)else 85786437
    L=[max(m,p) if t=='A1' else p for t,p in zip(F,L)]
    if sum(L)>=M:return
    if 'a1'not in F:return L
    ids=[i for i,t in enumerate(F)if t in ('A1','I2')]
    for h in range(2**len(ids)):
        W=[i for k,i in enumerate(ids)if h>>k&1]
        Q=[p if i in W else max({'A1':Y,'I2':Z0}.get(t,0),p)for i,(t,p)in enumerate(zip(F,L))]
        price=sum(Q)
        for k in (2,3):
            for w in combinations(W,k):
                d=sum(R(1,4 if F[i]=='A1'else 3)for i in w)
                if d<1:price=max(price,sum(Q)-sum(Q[i]for i in w)+cost(d))
        if price<M:return L

def bans(t):
    if t in ('D9','B5','D5','B6','D6','B7','D7'):return [(2,0)]
    if t[0].upper()=='D'and rank(t)>=9:return [(rank(t)-1,0),(rank(t)-2,0)]
    return dict(X8=[(0,0)],E7=[(0,6)],D8=[(6,6),(7,6)],F4=[(0,6),(3,6)],B4=[(3,6)],D4=[(1,6)],E8=[(6,6)])[t]
def remove(b,t):
    skip={(((i,3),),q)for i,q in bans(t)}
    if t=='X8':skip.add((((6,3),),6))
    b.V=[v for v in b.V if (v[0],b.q(v))not in skip]
    return b
def cross(t,i,k,h):
    D,G,*_=gram(t)
    return 4*h/(D[i]*G[i][k])
@cache
def profile(t):
    if t in ('A1','I2'):return R(1,4),True,(R(1,4 if t=='A1'else 3),)
    D,G,*_=gram(t.upper())
    records=set()
    for i,q in bans(t):
        h=D[i]/4-1+R(q,24)
        assert h>0 and (not q or D[i]==4)
        if t in ('F4','E7','E8','D4'):assert min(D[i]*D[k]*G[i][k]for k in range(len(D)))>=4
        records.add((h,bool(q),tuple(sorted({v for k in range(len(D)) if (v:=cross(t.upper(),i,k,h))<1}))))
    assert len(records)==1
    return records.pop()
@cache
def group(T):
    L=list(map(profile,T))
    if len(T)==2 and not all(q for h,q,d in L):
        p=L[0][0]*L[1][0]
        if p<R(81,100)and p not in (R(1,4),R(1,2),R(3,4)):
            assert not (8*p-3)**2==5
            return M
    v=max((cost(sum(w))for w in product(*(x[2]for x in L))if sum(w)<1),default=0)
    if T==('D8','D8'):
        a,c=cross('D8',7,2,R(1,4)),cross('D8',7,7,R(1,4))
        assert (a,c)==(R(2,3),R(1,4))
        v=max(v,2*(1-up(1-a-c))**2*M//(a+3*c))
    return v
def weave(tr,z,F,P,db):
    if tr.key not in db:return P
    U={}
    if 'a1'in F and not wide(F,P):U={'A1':Y,'I2':Z0}
    for t,(v,h)in db.pop(tr.key).items():
        i=F.index(t)
        assert P[i]<v<=cap(P,i)and all(p==P[i]for s,p in zip(F,P)if s==t)
        b=remove(make(F,P,i,'refine'),t)
        tr.check(b,b.flag,v,h)
        U[t]=v
    assert F.count('E8')<=1
    active=[i for i,t in enumerate(F)if t in U]
    tr.msg.append(1<<len(active))
    @cache
    def cover(S):
        if not S:return 0
        top=P[S[0]]+cover(S[1:])
        for m in range(3):
            for w in combinations(S[1:],m):
                top=max(top,group(tuple(sorted(F[k]for k in (S[0],*w))))+cover(tuple(i for i in S[1:]if i not in w)))
        return top
    for h in range(1<<len(active)):
        S=tuple(i for k,i in enumerate(active)if h>>k&1)+tuple(i for i,t in enumerate(F)if t=='E8')
        if 'a1'not in F and any(F[i] in ('E8','E7','F4','D4','A1','I2')for i in S):continue
        if set(F)&{'H3','H4'} and any(profile(F[i])[1]for i in S):continue
        v=sum(max(y,U.get(t,0))for i,(t,y)in enumerate(zip(F,P))if i not in S)+cover(S)
        assert v>=M,(tr.key,S,v)
if __name__=='__main__':
    for n in ('22','23'):
        audit('twins'+n,'force'+n,force)
        audit('pair'+n,'tiny'+n,tiny,{})
        audit('tiny'+n,'weave'+n,weave)
