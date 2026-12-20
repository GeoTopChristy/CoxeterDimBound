"""Audit of the short A9,D9 simultaneous positions, supports and dual weights."""
from sprigreview import *
from branch25 import auditdirs
from branch28 import fits_short
import gold as gd,goldcheck as gc
def wallrows(b,S,C,off):
    improve(b,S,C)
    T=b.P[:]
    for v in b.V:
        for j,t in v[-1].items():T[j]=min(T[j],t)
    K=sp.dual(b.t,b.r)
    for j,k,t in b.linear(b.normal,T):
        yield {off+a:1/sqrt(2*K.D[a+1])/(1 if j==k else 2)for a in (j,k)},Q(t,M)
def shortrows(b,U,T,o,l,h,C):
    G=fastgeom(T);H=G.H
    k=U.lower();d=gd.layout(U)[3];s0=o[0]
    boxes=ra.View(G,[k],[0],M,'all',C).boxes
    assert dict(b.ranges)=={q:z for q,z,_ in boxes if q}
    def omit(s,q,z,x,y):
        if not fits_short(k,q,z,x,y,H):return True
        if 10*y<9*H and (l!=Q(1,4)or s!=s0):return True
        if U!='D9'or s0!=((1,3),)or l<=Q(1,2):return False
        assert q==z and q in (0,12)
        a=sqrt(Q(x,H))-sqrt(Q(z,24),1)
        e=sqrt(Q(y,H),1)-sqrt(Q(q,24))
        if e<0 or not allowed(max(0,a)*sqrt(Q(1,8)),e*sqrt(Q(1,8),1)):return True
        if h is None:return False
        return not allowed(max(0,a)*sqrt(d*l)-Q(G.product(s,1,s0),H),e*sqrt(d*h,1)-Q(G.product(s,0,s0),H))
    S,m,n=probe(G,b,2,boxes,10,omit)
    C.update(cases=m,active=n)
    Y=auditdirs(T,k,d/4,o[2]if l==Q(1,4)else None,Q(2,3),gd.layout(U)[2])
    for i,v in enumerate(b.normal):
        j=price(d/4 if Q(G.D[i]*G.d[i],G.k)in (4,2,Q(4,3))else Q(1,2))
        assert v<=max(Y[i],j,G.base[i]),(T,U,i,v,Y[i],j)
    return list(wallrows(b,S,C,9))
def order(t0,p):
    for row in sg.shape(t0)[2]:
        yield {p+i:v for i,v in enumerate(row)if v},Q()
def wall(t0,p,s):
    return {p+i:-sqrt(Q(sg.shape(t0)[0][i]*{3:1,4:2,6:3}[m],4))for i,m in s}
def post(U,T,o,l):
    i,k,h,d,_=gd.layout(U)
    yield from order(U,0)
    yield from order(T,9)
    yield {k:-1},-2*sqrt(h,1)
    for j,col in enumerate(scg.gram(U)[1]):
        b=col[k]**2/(4*col[j])
        y=price(h/b)if b>h else lower(1-sqrt(1/col[j],1))if b==h else min(price(b/h),lower(1-sqrt(h,1)+sqrt(b)))
        if y>0:yield {j:1},Q(y,M)*sqrt(col[j])
    if l<=Q(1,2):yield {i:-sqrt(l),**wall(T,9,o[0])},-sqrt(l*d,1)
def compare(old,expected):
    for (d,z),(A,v)in zip(old,expected,strict=True):
        assert d.keys()==A.keys()and z<=v and all(d[i]>=A[i]for i in d),(d,z,A,v)
def dualwt(F,L,W,C):
    assert W
    X=Counter();a=0
    for i,q in W:
        assert type(i)==type(q)==int and 0<=i<len(L)and q>0
        v=Q(q,10**8)
        B,h=L[i]
        a+=2*h*v
        for j,k in B.items():X[j]+=v*k
    p=0
    for s in F:
        _,D=scg.gram(s)
        for i,row in enumerate(D):a-=X[p+i]*sum(X[p+j]*t for j,t in enumerate(row))
        p+=len(D)
    assert a>=1 and all(0<=i<p for i in X)
    C['weights']+=1
def reps(U,T):
    for o in scg.audit_support(T):
        if o[1]!=1 or o[3]!=Q(1,4):continue
        for l,h in [(Q(1,4),)*2,(Q(1,2),)*2]+(ranges[:2]+[(Q('.81'),Q(1)),(Q(1),None)]if U=='D9'and o[0]==((1,3),)else [(Q(523,800),None)]):
            yield o[:3],l,h
def gold():
    book=data('gold')
    for n in (23,22):
        left=[];C=Counter();N=str(n)
        for z,F,P,line in lines('sprig'+N):
            if z!='low'or len(F)!=2:left.append(line);continue
            T,U=F[0],F[1].upper()
            assert U in ('A9','D9')and T in ('A13','B13','D13','B14','D14')
            items=list(gd.cases(U,T))
            assert items and Counter(items)==Counter(reps(U,T))
            for (o,l,h),W in zip(items,book.pop('+'.join(F)),strict=True):
                before=C['bounds'];gc.inspect(U,T,o,l,h,C)
                res=[]
                def hook(b):
                    res.extend(shortrows(b,U,T,o,l,h,C))
                    return b
                orig=gd.improve
                try:
                    gd.improve=hook
                    L=gd.single(U,T,o,l,h)
                finally:gd.improve=orig
                compare(L[C['bounds']-before:],list(post(U,T,o,l))+res)
                dualwt([U,T],L,W,C)
        assert left==tab('gold'+N)and len(left)=={23:11,22:107}[n]
        print(n,len(left),sorted(C.items()),flush=True)
    assert not book
if __name__=='__main__':
    r.configure()
    gold()
