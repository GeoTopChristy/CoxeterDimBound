"""Review the dual-coordinate, conditional and later uses of common walls."""
from hingereview import *
import span as sp,spancheck as sc,trussreview as tr
from contextlib import contextmanager
@lru_cache(None)
def dualframe(s):
    f=sp.dual('E'if s=='X8'else s[0],int(s[1:]))
    E,T=sc.simple(f)
    d,G=pc.matrix(f.kind,f.n)
    for i,(col,rhs)in enumerate(f.ch):
        assert not rhs and [dict(col).get(j,0)for j in f.R]==[x*M for x in G[i]]
    return f,T
@contextmanager
def scale():
    prev=tc.raw,tc.scalar,tr.oldframe
    tc.raw=sc.raw;tr.oldframe=dualframe
    try:
        with sp.apply():yield
    finally:tc.raw,tc.scalar,tr.oldframe=prev
def dualrich(f,T,b,chosen,Y,P,linear,c,target,C):
    W=[tag for k in chosen if (tag:=t.tagv(b,b.V[k]))]
    for tag in W:assert baselines(f,tag)
    R=t.richer(b,f,chosen,Y,P)
    if c[0]==2:
        assert R is None and len(c)==1
        C['overlap']+=1
        return
    assert R is not None and len(c)==2
    assert list(b.linear(Y,P))==linear
    for (i,j,w0),(col,rhs)in zip(linear,R):
        assert w0==rhs and len(col)==(1 if i==j else 2)
        for k in {i+1,j+1}:
            v=dict(col)[k]
            assert v>0 and v*v*2*f.D[k]*(1 if i==j else 4)>=M*M
    for idx,(co,rhs)in zip(chosen,R[len(R)-len(chosen):],strict=True):
        s,_,x,y,_,_=b.V[idx]
        assert rhs<0 and rhs*rhs*b.H>=M*M*y
        assert set(dict(co))=={i+1 for i,m in s}
        for i,m in s:
            u=dict(co)[i+1]
            sq={3:Q(1,4),4:Q(1,2),5:(3+sqrt(5))/8,6:Q(3,4),7:Q('.9009')**2}[m]
            assert u>=0 or u*u<=f.scaling[i+1]*M*M*sq
    X=Counter();d=0
    for i,h in c[1]:
        assert type(i)==type(h)==int and 0<=i<len(R)and h>=0
        row,rhs=R[i]
        d+=rhs*h
        for j,v in row:X[j]+=v*h
    R0=M*10**8
    D=sum(x*y*T[i][j-1]for i,x in X.items()for j,y in X.items())
    assert (2*d*R0-D)*M>=2*target*R0**2
    C['extra']+=1
def step(C,F,P,z,i,v,h,skip=()):
    b,flag,cap=r.select(F,P,z,i,0)
    assert sum(P)<M and P[i]<v<=cap
    if skip:
        if F[i]=='X8':w.gone(b,[(((6,3),),6)])
        w.gone(b,skip)
    view,S,Y=setupview(C,F,P,i,b,flag,skip=skip)
    used=improve(b,S,C)
    safe=ra.CheckPairs(b,view,used,C)
    analyze(view,safe,flag,v,h,Y,C,dualrich)
def spans():
    book=data('span');grouped=data('brace')
    for n in [23,22]:
        C=Counter();N=str(n);left=[]
        for z,F,P,line in lines('anchor23'if n==23 else 'pivot22'):
            for i,v,h in book.pop(z+':'+'+'.join(F),[]):
                step(C,F,P,z,i,v,h)
                r.update(F,P,i,v)
            if sum(P)<M:left.append(z+'\t'+'+'.join(F)+'\t'+','.join(map(str,P)))
        assert left==tab('span'+N) and len(left)=={23:29,22:171}[n]
        stats(C,n,'span',len(left),*{23:(18,1698,743,115,0),22:(98,6180,2613,526,0)}[n])
        C=Counter();left=[]
        for z,F,P,line in lines('span'+N):
            row=grouped.pop(z+':'+'+'.join(F),None)
            if row is None:left.append(line);continue
            assert F.count('E8')<=1
            W=w.fixed(F,P)
            if W:
                assert 'a1'in F and singleton(F,P)
                assert all(t0 in ('A1','I2')and val<=L(d0 if t0=='I2'else Q(1,3)) for t0,val in W.items())
            for t0,(v,h)in row.items():
                i=F.index(t0)
                assert all(x==P[i]for s,x in zip(F,P)if s==t0) and w.choose(t0)
                details(t0)
                step(C,F,P,z,i,v,h,w.choose(t0))
                W[t0]=v
            enough(F,P,W,C)
        assert left==tab('brace'+N) and len(left)=={23:26,22:161}[n]
        assert C['selections']=={23:14,22:44}[n]
        stats(C,n,'brace',len(left),*{23:(3,125,63,1,0),22:(13,121,67,0,0)}[n])
    assert not book and not grouped
    print('dual coordinate checks',sorted(tc.stats.items()))
if __name__=='__main__':
    r.configure()
    with scale():spans()
