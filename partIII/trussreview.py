"""Audit larger B,D subtrees with additional cusp cuts in the 22/23 forests."""
from spincheck import *
import truss as t,trusscheck as tc
from math import isqrt
# Active cap rows are checked by solving the positions in raw coordinates.
t.knownrays=tc.directions
t.ff.caprow=tc.check
@lru_cache(None)
def oldframe(s):
    f=t.module(s)
    R,T=tc.raw(f)
    for i in f.R:
        assert t.ff.lam2(f,i)==Q(av.scalar(R[i],R[i]),2*av.scalar(R[i],T[i])**2)
        for j in f.R:assert av.scalar(T[i],T[j])==f.A[i][j]
        assert f.A[i][i]==f.D[i]
    for j,(col,rhs)in enumerate(t.ff.chamber(f),1):
        v=[sum(w*T[k][i]for k,w in col)for i in range(f.n)]
        assert not rhs and v[j-1]>0 and v==[v[j-1]*u for u in R[j]]
    return f,T
@lru_cache(None)
def baselines(f,tag):
    k,m,q=tag
    u=t.ff.lam2(f,k)*{3:1,4:2,6:3}[m];h=u*f.D[k]/2+Q(q,24)-1
    assert h>0
    rows=t.basic(f,tag)
    (item,),rhs=rows[0]
    assert item[0]==k and item[1]<=0 and item[1]**2<=u*M*M and rhs<0 and rhs**2>=4*h*M*M
    for ((item,),rhs) in rows[1:]:
        i,a=item
        assert a>0 and a*a*2*f.D[i]>=M*M
        b=u*f.A[k][i]**2/(2*f.D[i])
        if b>h:y=price(h/b)
        elif b==h:y=lower(1-sqrt(1/(2*t.ff.lam2(f,i)*f.D[i]),1))
        else:y=min(price(b/h),lower(1-sqrt(h,1)+sqrt(b)))
        assert rhs<=y
    return True
def rich(f,T,b,chosen,Y,P,linear,c,target,C):
    W=[tag for k in chosen if (tag:=t.tagv(b,b.V[k]))]
    for tag in W:assert baselines(f,tag)
    R=t.richer(b,f,chosen,Y,P)
    if c[0]==2:
        assert R is None and len(c)==1
        C['overlap']+=1
        return
    assert R is not None and len(c)==2
    assert list(b.linear(Y,P))==linear
    for (i,j,w),(col,rhs)in zip(linear,R):
        assert w==rhs and len(col)==(1 if i==j else 2)
        for k in {i+1,j+1}:
            v=dict(col)[k]
            assert v>0 and v*v*2*f.D[k]*(1 if i==j else 4)>=M*M
    A=[0]*f.n;d=0
    for i,h in c[1]:
        assert type(i)==type(h)==int and 0<=i<len(R)and h>=0
        row,rhs=R[i]
        d+=rhs*h
        for j,p0 in row:
            for a,x in enumerate(T[j]):A[a]+=p0*h*x
    R0=M*10**8
    assert (2*d*R0-sum(x*x for x in A))*M>=2*target*R0**2
    C['extra']+=1
def analyze(G,b,flag,target,tree,Y0,C,richfun=rich):
    f,T=oldframe(G.name)
    Y=b.normal if flag else b.Y
    assert all(x<=y for x,y in zip(Y,Y0,strict=True))
    V=b.V
    pool=[i for i,(_,m,x,y,U,P)in enumerate(V) if not flag or m or 2*y>=b.H]
    stack=[(tree,(),pool,Y,b.P)]
    C['trees']+=1
    memo={}
    def allow(i,j):
        if (i,j)not in memo:memo[i,j]=b.ok(i,j)
        return memo[i,j]
    while stack:
        h,chosen,A,Y,P=stack.pop()
        C['nodes']+=1
        assert h[0]in (0,1,2,3)
        if h[0]==3:
            assert len(h)==3 and A
            i,*rest=A
            U=P[:]
            for j,x in V[i][-1].items():U[j]=min(U[j],x)
            stack.append((h[2],chosen,rest,Y,P))
            stack.append((h[1],chosen+(i,),[j for j in rest if allow(i,j)],list(map(max,Y,V[i][-2])),U))
            continue
        U=P[:]
        for i in A:
            for j,x in V[i][-1].items():U[j]=min(U[j],x)
        linear=[(j,j,x)for j,x in enumerate(Y)if x>0]+[(i,j,x)for (i,j),x in zip(G.E,U,strict=True)if 2*x>Y[i]+Y[j]]
        if h[0]:
            richfun(f,T,b,chosen,Y,U,linear,h,target,C)
            continue
        assert len(h)==2
        C['ordinary']+=1
        v=Counter();amt=0
        for j,w0 in h[1]:
            assert type(j)==type(w0)==int and 0<=j<len(linear) and w0>=0
            k,l,y=linear[j]
            amt+=w0*y;v[k]+=w0;v[l]+=w0
        assert (8*amt-4*M*target)*Z>=sum(x*y*G.K[i][j][1]for i,x in v.items() for j,y in v.items())
def checkadv(C,F,P,i,b,flag,target,cert,View=Low,richfun=rich,**o):
    s,st,O,out,lo,ell=exterior(F,P,i)
    assert bool(st)==flag and b.exception==bool(ell)
    G=fastgeom(s)
    view=View(G,out,lo,M-P[i],'all',C);view.opt=o
    Y=list(map(max,G.base,sat(s,st,O,M-sum(lo))))
    if st:Y=[max(y,J(1,4))for y in Y]
    if 'dirs'in o:Y=list(map(max,Y,o['dirs']))
    try:
        S,m,n=probe(view,b,st,view.boxes,ell)
        safe=ra.CheckPairs(b,view,S,C)
        analyze(view,safe,flag,target,cert,Y,C,richfun)
    except Exception:
        print(F,i,target,o,file=sys.stderr,flush=True);raise
def stats(C,n,stage,kept,*counts):
    assert tuple(C[k]for k in ('trees','nodes','ordinary','extra','overlap'))==counts, C
    assert 2*sum(counts[2:])==counts[0]+counts[1]
    print(n,stage,kept,sorted(C.items()),flush=True)
def prices():
    book=data('truss')['arc']
    vals={}
    for s in range(9,14):
        cases=alternatives(s)
        assert cases==set(t.cases(s))
        rows={(k,h):book.pop('%d_%d_%d'%(s,k,h))for k,h in sorted(cases)}
        # Recompute from the old-root linear system, retaining the tangent endpoints.
        av.check(s,rows)
        vals['D'+str(s+8)]=min(t17.dual(s,k,h,v)for (k,h),v in rows.items()if (s,k,h)!=(9,3,0))
    assert not book
    return vals
def trusses():
    A=prices();book=data('truss');book.pop('arc')
    for n in (23,22):
        C=Counter();left=[];N=str(n)
        for z,F,P,line in lines('turn'+N):
            key=z+':'+'+'.join(F)
            if key not in book:left.append(line);continue
            i,h=book.pop(key)
            b,flag,cap=t.initial(F,P,z,i,A)
            assert cap==M-sum(P)+P[i]
            o={}
            if cap<=A.get(F[i],0):
                if F[i]=='D17':assert any(s.islower()for s in F)
                o['nos']=True
            if 'a1'not in F:o['skip']=[(((1,3),),6)]
            checkadv(C,F,P,i,b,flag,cap,h,**o)
        assert left==tab('truss'+N)and len(left)=={23:60,22:305}[n]
        stats(C,n,'truss',len(left),*{23:(24,3708,1722,144,0),22:(49,5961,2837,168,0)}[n])
    assert not book
    print('raw coordinate checks',sorted(tc.stats.items()))
if __name__=='__main__':
    r.configure()
    trusses()
