"""Rational box bounds. Suggest weights numerically and verify exact sparse variance."""
from geometry import *
@cache
def bound_d(glo,ghi,rlo,cap,zero=True):
    assert glo<=ghi and rlo>0
    m=f2(min(F(2),max(-glo,ghi)))
    if ghi>=0:
        m=max(m,cap if glo<=0 and zero else min(cap,2*ghi/root(rlo)))
    return min(C,m)
def scale_interval(interval,coef):
    lo,hi=interval
    a,b=coef
    assert Z<a<=b and lo<=hi
    return (lo*(b if lo<0 else a),hi*(b if hi>0 else a))
def split(ab):
    a,b=ab
    assert a<b
    h=(a+b)*HALF
    return (a,h),(h,b)
def ratios(m,lower,upper):
    for l,(a,b) in LAB.items():
        x,y=max(lower,m*a),min(upper,m*b)
        if x<=y:yield l,(x,y)
    a=max(lower,m*F('.939')**2)
    while a<=upper:
        b=min(a+F(1,50),upper)
        yield '9+', (a,b)
        if b==upper:break
        a=b
def ratio_ok(m,ab):
    return next(ratios(m,*ab),None) is not None
@cache
def capd(H,m):return min(roof(8),4*roof(H/F(m)))
def one(t,H,gaps,rlo,sel_cap=C):
    return [min(bound_d(a,b,rlo,capd(H,t.m[i])),sel_cap if i in t.w else C)
            for i,(a,b) in enumerate(gaps)]
def grid(t,U,s,V,gaps,rlo,zero=None):
    return [[bound_d(a,b,rlo,min(capd(U,t.m[i]),capd(V,s.m[j])),
                      True if zero is None else zero(i,j))
              for j,(a,b) in enumerate(row)] for i,row in enumerate(gaps)]
def improve(x,y):
    for row,more in zip(x,y,strict=True):
        for j,v in enumerate(more):row[j]=min(row[j],v)
def farther(cost,t=None,k=None,s=None,l=None):
    # d is additively separable. A simultaneous improvement can use both coordinates.
    if t:
        assert k in t.w
        for i in t.w:cost[i]=list(map(min,cost[i],cost[k]))
    if s:
        assert l in s.w
        for row in cost:
            for j in s.w:row[j]=min(row[j],row[l])
def witness(t,A,base,limits,s=None,B=Z):
    """Return only an exact contradiction. None = unproved, never an exclusion."""
    assert all(isinstance(v,(F,int)) for v in [A,B,base])
    if s is None:
        limits=[[u] for u in limits]
        J=(0,)
    else:J=s.ix
    I=t.ix
    assert len(limits)==len(I) and all(len(rr)==len(J) for rr in limits)
    assert all(isinstance(b,(int,F)) for rr in limits for b in rr)
    p=[(i,j) for i in I for j in J]
    def v(q):
        # discard numerical trial unless the original rational inequality is verified
        u={p[h]:v for h,x in q.items() if (v:=int(round(x*10**10)))>0}
        W=sum(u.values())
        if not W:return None
        gap=base*W**2-sum(m*limits[i][j] for (i,j),m in u.items())*W
        for (i,j),(k,l) in pairs_of(u,2):
            gap+=u[i,j]*u[k,l]*(A*t.d[i][k]+(B*s.d[j][l] if s else Z))
        if gap>=0:
            return {'w':[(i,j,e) for (i,j),e in u.items()],'margin':gap/W**2}
        return None
    minima=min(range(len(p)),key=lambda a:limits[p[a][0]][p[a][1]])
    if limits[p[minima][0]][p[minima][1]]<=base:return v({minima:1})
    x={minima:1.0}
    D1=[[float(A)*float(m) for m in row] for row in t.d]
    D2=[[float(B)*float(m) for m in row] for row in s.d] if s else [[0.]]
    # Gradients of variance - expected cost; exact line search on one transfer.
    h,l=p[minima]
    g=[D1[h][i]+D2[l][j]-float(limits[i][j]) for i,j in p]
    c=float(base)-float(limits[h][l])
    for _ in range(2000):
        u=max(range(len(p)),key=g.__getitem__)
        z=min(x,key=g.__getitem__)
        slope=g[u]-g[z]
        if slope<=1.e-12 or c+slope<-1.e-9:break
        a,b=p[u]
        h,l=p[z]
        step=min(x[z],0.5*slope/(D1[a][h]+D2[b][l]))
        c+=step*(slope-step*(D1[a][h]+D2[b][l]))
        x[z]-=step
        if x[z]==0:del x[z]
        x[u]=x.get(u,0.)+step
        if c>=1.e-8:
            w=v(x)
            if w:return w
            c=-1.e-8
        q=[D1[a][i]-D1[h][i] for i in I]
        r=[D2[b][j]-D2[l][j] for j in J]
        for ii,(i,j) in enumerate(p):g[ii]+=step*(q[i]+r[j])
    return v(x)
