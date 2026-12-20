"""Local rays and repeated endpoint hypotheses for the auxiliary dimensions."""
from high import *
GRID=(0,150,200,240,270,280,285,290,300,310,320,330,350,380,410,430,450,
      470,490,499,501,510,514,520,534,550,570,590,610,622,642,660,680,700,708)

def ell(x):return J2(x.numerator,x.denominator)
def energy(a):return J2(a*a,1000000+a*a)**2//M
def dual(t,r,u):
    assert 0<t and t+r<1
    return (1-high(1-t-r)-high(r)*u)*M//high(t)
def push(b,y):
    b.normal=[max(v,y) for v in b.normal]
    return b
def pure(b):
    b.V=[v for v in b.V if v[1] or v[3]>=b.H]
    return b
def nofork(b):
    assert b.t=='D'
    return exclude(b,b.r-2,b.r-1)
def nohalf(b):return exclude(b,2,3,((0,6),))
def extended(b):
    for S,m,x,y,Y,f in b.V:
        if not m and S==((0,7),):
            for i in range(2):Y[i]=max(Y[i],J2(31<<i,81))
    return b
def parallel(b):
    for A in [b.normal,b.Y]:
        A[0]=max(A[0],J2(1,2))
        A[1]=max(A[1],M//2)
    return exclude(b,((3,4),))

def finite(b,a,u,limit):
    """Compare contact with the isolated finite wall over one parameter cell.

    Its negative pairing is A*d - beta*sqrt(1+d^2).
    Outward rounding at the certificate grid retains the implicit row IDs.
    """
    assert 0<=a<u
    H=b.H
    den=1000000
    ld=down(den+a*a,den)
    hd=1+down(den+u*u,den)
    good=[]
    for v in b.V:
        S,m,x,y,Y,f=v
        lo=down(x,H)*a//1000
        hi=-(-((down(y,H)+1)*u)//1000)
        if m:
            lo-=(1+down(f.z,24))*hd//M
            hi-=down(f.q,24)*ld//M
        lo-=1
        # A pure wall has strictly positive pairing. A mixed wall
        # can also meet orthogonally. The divergent tail has no upper cap.
        if hi<0 or (not m and 2*hi<M):continue
        if lo>0 and hi<M and all(2*Z*lo>M*q or 2*Z*hi<M*p for p,q in wt(1).values()):continue
        if a==499 and not m and S==((3,3),):
            assert x==y==H and u<=501
            for i in range(3,7):
                t=Q(2*i,min(4,i)**2)
                Y[i-1]=max(Y[i-1],dual(t,Q(1,5),Q(limit,1000)))
        good.append(v)
    stats['finite_drops']+=len(b.V)-len(good)
    b.V=good
    return b

def raised(b,u):
    return push(b,min(J2(1000000,1000000+4*u*u),M-u*1000000))

def third(b,upper=332):
    finite(b,707,708,263)
    for S,m,x,y,Y,f in b.V:
        if m or S not in (((2,3),),((3,3),)):continue
        k=S[0][0]+1
        for i in range(2,6):
            t=Q(i*(k-2),min(k,i)**2)
            if 3*t<2:Y[i-1]=max(Y[i-1],dual(t,Q(1,3),Q(upper,1000)))
    return b

def both(b,lim):
    # A root at the fourth direction coupled to the isolated direction.
    d=Q(1,5) if lim!= -1 else Q(395,1000)
    v=Q(lim if lim!=-1 else 372,1000)
    r=Q(1,2)
    val=(1-high(1-r-d)-high(d+Q(1,1000))*v)*M//high(r)
    for Y in (b.Y,b.normal):Y[3]=max(Y[3],val)
    for S,m,x,y,Y,f in b.V:
        if not m and S in (((0,7),),((0,7),(1,3))):
            Y[0]=max(Y[0],val if len(S)==1 else J2(8,9))
    return exclude(b,((0,7),(1,4)))

def smallcases(new,cap):
    b=new()
    R=b.r
    for i in ([R,R-4,R-3,R-2] if R in (25,26,27,28,29) else [0]):
        part=small(new())
        if i:last(part,i,70)
        yield 'ideal'+str(i),part,cap

def schedules(n,F,P,z):
    t=F[0][0]
    r=int(F[0][1:])
    ext=F[1:]
    if n==29:P=[max(y,80000000) if s=='i2' else y for s,y in zip(F,P)]
    target=M-sum(P[1:])
    def new():return make(F,P,0)
    if z=='low':
        if n==29:
            if F[0]=='D16' and 'E8' in F:assert sum(P)-P[0]-P[F.index('E8')]>=130070000
            yield '',force_low(new(),F),target
        else:
            assert n==30 and new().exception
            b=new()
            b.V=[v for v in b.V if v[3]>=b.H or b.q(v)>=10 or b.q(v)==6 and 4*v[2]<=b.H]
            yield 'all',b,target
        return
    if t not in 'BD':
        yield 'all',new(),target
        return
    if ext==['A1','a1']:
        if n==28:yield 'first',new(),860000000
        if n==29:yield 'first',new(),889000000
        if n==30:yield 'standard',new(),897300000
        if n==30:yield 'ideal0',small(new()),target
        else:yield from smallcases(new,target)
        return
    if ext==['A1']:
        if n==30:
            yield 'c3',new(),900000000
            yield 'no3',exclude(new(),2),914214000
        else:
            if n==28:yield 'no34',exclude(new(),2,3),914214000
            yield 'first',new(),890000000
            yield 'short',third(new()),899000000
            if n==29:yield 'no34',exclude(new(),2,3),914214000
        return
    if ext==['a1']:
        limit,u,end={30:(62500000,250,534),29:(69000000,263,570),28:(81000000,285,622)}[n]
        assert u*u*1000>=limit and 2*u*10**6<end*(10**6-u*u)
        yield 'first',new(),M-limit
        if n==28:
            b=band(pure(new()),285,4)
            b.normal[3]=max(b.normal[3],646440000)
            yield 'long',b,934600000
        pts=[i for i in GRID if i<=end and (n!=30 or i not in (514,520))]
        assert pts[0]==0 and pts[-1]==end
        for a,w in pairwise(pts):
            b=End(t,r,ext,P[1:],limit) if n==30 else new()
            finite(b,a,w,u)
            if n==28:
                raised(b,w)
                if a>500:extended(b)
            yield 'finite'+str(w),b,M-energy(a)
        get=(lambda:End(t,r,ext,P[1:],limit)) if n==30 else new
        yield from smallcases(get,target)
        return
    if n==29:
        first=(r==26 and (ext in (['A3'],['a3']) or len(ext)==2 and ext[1]=='a1' and ext[0] in ('A2','B2','I2')))
        second=r==27 and len(ext)==1 and ext[0] in ('A2','B2','I2','a2','i2')
        if first or second:
            yield '34',new(),850000000 if first else 885000000
            yield 'no34',exclude(new(),2,3),target
            return
    if n==28:
        assert r in (25,26) and t=='D'
        yield '34',new(),850000000 if r==25 else 861100000
        yield 'no34_regular',extended(exclude(new(),2,3)),target
        yield 'no34_parallel',parallel(exclude(new(),2,3)),target
        return
    yield 'all',new(),target

def near(n):
    arc=book('near'+str(n))
    count=0
    for z,F,P in sorted(generate(n),key=lambda e:e[1]):
        count+=1
        key='+'.join(F)+'_'+z
        for label,b,cap in schedules(n,F,P,z):
            ident=key+('_'+label if label else '')
            assert ident in arc,ident
            b.check(b.exception,cap,arc.pop(ident))
    assert not arc
    report('rank'+str(n),rows=count)

if __name__=='__main__':
    for n in (29,30):near(n)

def boost(b,a,u,y):
    """Combined displacement with the finite ray.

    Endpoint bounds have two distinct uses. A finite main cut with
    t²+delta<1 can use the joint inequality. If the sum reaches 1,
    then the single cut replaces it at t²>=1-delta.
    """
    U=Q(u,1000)
    l=Q(a*a,10**6+a*a)
    h=Q(u*u,10**6+u*u)
    w=Q(y,1000)
    purelow=1/(1+4*U*U)
    lim=ell(purelow)
    if purelow>=Q(1,4) and purelow+l<1:
        lim=max(lim,(1-high(1-purelow-l)-w*high(h))*M//high(purelow))
    lim=min(lim,ell(purelow*(1+U*U)),ell(1-h))
    for i,row in enumerate(b.C):
        cut=min(lim,max(M-u*10**6,M-1-down(b.k,b.a[i]*row[i])))
        for z in (b.Y,b.normal):z[i]=max(z[i],cut)
    g=geom(b.t,b.r)
    for S,m,x,z,Y,f in b.V:
        if m:continue
        _,_,_,L,R,_=g.supports()[S]
        for i,d in enumerate(g.d):
            if z*d>=L[i]:continue
            t=Q(x*d,R[i])
            top=Q(z*d,L[i])
            if top+h<1:val=(1-high(1-l-t)-high(h)*w)*M//high(top)
            else:val=ell(t)
            Y[i]=max(Y[i],val)
    return b
