"""Mixed B,D trees. Orthonormal coordinates, ramified Gram projection,
and an iterative depth-first pass with independent forced and live sets."""
from arc import *
from types import SimpleNamespace
def hold(b,s,q):
    match=[i for i,v in enumerate(b.V)if v[0]==s and b.q(v)==q]
    assert len(match)==1
    i=match[0]
    v=b.V[i]
    normal(b,v[4])
    b.Y=list(map(max,b.Y,v[4]))
    b.V=[u for k,u in enumerate(b.V) if k==i or b.ok(k,i)]
    return b
def row(u,b):
    return tuple((i,-((-v*M)//1))for i,v in sorted(u.items())if i and v),b*M//1
@cache
def fan(t,r):
    assert t in 'BD'
    span=range(1,r+1)
    T=[[int(j<i)-int(t=='D'and i==r-1 and j==r-1) for j in range(r)]for i in range(r+1)]
    A=[[dot(u,v) for v in T]for u in T]
    D=[dot(x,x)for x in T]
    l=[R(1)]*(r+1)
    if t=='D':l[-2:]=[R(1,4)]*2
    else:l[-1]=R(1,2)
    z=[row({i:2,i-1:-1,i+1:-1},0)for i in range(1,r if t=='B' else r-2)]
    if t=='D':z+=[row({r-2:4,r-3:-2,r-1:-1,r:-1},0),row({r-1:1,r-2:-1},0)]
    z.append(row({r:1,r-(1 if t=='B' else 2):-1},0))
    return SimpleNamespace(n=r,B=t=='B',kind=t,R=span,T=T,A=A,D=D,lam=l,ch=z)
def score(f,rows,weights):
    W=Counter();c=0
    for k,h in weights:
        assert type(k)==type(h)==int and 0<=k<len(rows)and h>=0
        a,y=rows[k];c+=h*y
        for i,v in a:W[i]+=h*v
    # Compute the norm by inverse differences in the standard basis.
    norm=sum(sum(x*f.T[i][j]for i,x in W.items())**2 for j in range(f.n))
    p=M*10**8
    return (2*p*c-norm)*M//(2*p*p)
def geom(f,i):
    D=f.D[i]
    def r(j):return R(f.A[i][j],D)
    def proj(j,k):return f.A[j][k]-r(j)*f.A[i][k]
    return 2*f.lam[i]*D,r,proj
def chord(f,i,move):
    d,r,P=geom(f,i)
    assert all(P(j,k)==0 for j,k in combinations(move,2))
    L=sum(2*x*P(j,j)for j,x in move.items())
    def boundary(rt):return L-1-2*sum(r(j)*rt(2*f.D[i]*x)for j,x in move.items())
    a,c=boundary(up),boundary(dn)
    radius=up(max(abs(a),abs(c)))
    I=2*up(min(x/f.lam[j]for j,x in move.items()))
    if a>0:I=min(I,c/dn(d))
    if c<0:I=0
    v=max(I,2*radius)
    z=min(radius,up(d))
    slope=max(R(0),(v-max(I,2*z-z*z/up(d)))*dn(d))
    h=L+slope-1
    b={j:2*up(x) for j,x in move.items()}
    b[i]=h*(up if h>=0 else dn)(R(1,2*f.D[i]))-sum(2*r(j)*dn(x)for j,x in move.items())
    return row(b,L+1+slope-v)

@cache
def known(t,n,W):
    f=fan(t,n)
    k,m,q=W
    u=f.lam[k]*{3:1,4:2,6:3}[m]
    a=u*f.D[k]/2-1+R(q,24)
    assert a>0
    rows=[row({k:-dn(u)},-2*up(a))]
    tangencies={}
    for i in f.R:
        v=u*f.A[i][k]**2/(2*f.D[i])
        if v==a:
            d,r,P=geom(f,i)
            y=M-hi(1/d)
            tangencies[i]={j:a/(u*P(j,k)**2)for j in f.R if P(j,k)}
        elif v>a:y=j(a/v)
        else:y=min(j(v/a),M-hi(a)+lo(v))
        if y>0:rows.append(row({i:up(R(1,2*f.D[i]))},R(y,M)))
    for i,D in tangencies.items():
        rows.extend(chord(f,i,{k:x})for k,x in D.items())
    return rows,tangencies
@cache
def paired(t,n,w,v):
    f=fan(t,n)
    U=known(t,n,w)[1]
    V=known(t,n,v)[1]
    ans=[]
    for i,B in U.items():
        if i not in V:continue
        C=V[i]
        if B.keys()&C.keys():return None
        if not B or not C:continue
        for a,b in product([0,*B],[0,*C]):
            if a or b:ans.append(chord(f,i,({a:B[a]}if a else {})|({b:C[b]}if b else {})))
    return ans
@cache
def unit(d):return up(R(1,2*d))
def richrows(f,b,Y,T,chosen):
    rows=[row({i:unit(f.D[i])},R(y,M))for i,y in enumerate(Y,1)if y>0]
    for (i,k),y in zip(b.E,T,strict=True):
        if Y[i]+Y[k]<2*y:rows.append(row({l+1:unit(f.D[l+1])/2 for l in (i,k)},R(y,M)))
    rows.extend(f.ch)
    slots=[]
    for a in chosen:
        v=b.V[a]
        if len(v[0])!=1 or v[5].q!=v[5].z:continue
        k,m=v[0][0]
        if m in (3,4,6):slots.append((k+1,m,b.q(v)))
    for s in slots:rows.extend(known(b.t,b.r,s)[0])
    for s,t in combinations(slots,2):
        extra=paired(b.t,b.r,s,t)
        if extra==None:return None
        rows.extend(extra)
    rows.extend(getattr(b,'extra',[]))
    return rows
metrics=Counter()
def solve(b,flag,cap,tree):
    f=fan(b.t,b.r)
    assert 0<cap<=M
    eligible=tuple(i for i,v in enumerate(b.V)if not flag or v[1] or v[3]*2>=b.H)
    stack=[(eligible,(),b.normal if flag else b.Y,tree)]
    c=Counter()
    ok={}
    while stack:
        live,forced,Y,H=stack.pop()
        typ=H[0]
        assert type(typ)==int and 0<=typ<=3
        c[typ]+=1
        if typ==3:
            assert len(H)==3 and live
            i=live[0];rest=live[1:]
            stack.append((rest,forced,Y,H[2]))
            keep=[]
            for k in rest:
                if (i,k)not in ok:ok[i,k]=b.ok(i,k)
                if ok[i,k]:keep.append(k)
            stack.append((tuple(keep),forced+(i,),list(map(max,Y,b.V[i][4])),H[1]))
            continue
        T=b.P.copy()
        for k in forced+live:
            for l,p in b.V[k][5].items():T[l]=min(T[l],p)
        assert len(H)==(1 if typ==2 else 2)
        if typ==0:K.square(b,Y,T,H[1],cap)
        else:
            rows=richrows(f,b,Y,T,forced)
            assert (rows==None)==(typ==2)
            if typ==1:
                cost=score(f,rows,H[1])
                assert cost>=cap,(cost,cap,forced,len(rows))
    assert c[0]+c[1]+c[2]==c[3]+1
    metrics.update(c)
    return sum(c.values())

def solve_tr(tr,b,w,c,h):
    try:tr.n+=solve(b,w,c,h)
    except Exception:
        print('failure',tr.key,tr.t,b.r,b.t,c,len(b.V))
        raise
    tr.t+=1
def keyed(src,dst,fn,D):
    for n in (22,23):
        B={k:D.pop(k)for k in list(D)if sum(map(rank,k.split(':')[-1].split('+')))==n}
        audit(src+str(n),dst+str(n),fn,B)
    assert not D
def omit(b,*keys):
    b.V=[v for v in b.V if (v[0],b.q(v))not in keys]
    return b
def run():
    D=read('truss')
    A=D.pop('arc')
    limit=bounds(A,range(9,14));assert not A
    def truss(tr,z,F,P,db):
        if tr.key not in db:return P
        i,h=db.pop(tr.key)
        b=make(F,P,i,'refine')
        assert b.r>=10 and b.t in 'BD'
        t=F[i];c=cap(P,i)
        if c<=limit.get(t,0):
            if t=='D17':assert any(x.islower()for x in F)
            remove(b,t)
        if 'a1'not in F:
            assert all(v[5].z==6 for v in b.V if b.q(v)==6)
            omit(b,(((1,3),),6))
        solve_tr(tr,b,b.flag,c,h)
    keyed('turn','truss',truss,D)
    print(metrics)
if __name__=='__main__':run()
