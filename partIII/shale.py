"""Use a quadratic adjacent-pair inequality on D22."""
from fan import *
from math import lcm
def cap(f,k):
    a,b=f.edges[k]
    x=Q(f.A[a][b]**2,f.D[a]*f.D[b])
    K=I(x).sqrt()
    assert x>=Q(1,2)and x<1
    # C=1-K, B^2=(1-K^2)/K, D=.49 C^2/K, p=(B-D s0)^2/4
    C=1-K
    B=((1-x)/K).sqrt()
    D=Q(49,100)*C*C/K
    z=Q(46 if k==0 else 48,100)
    p=(B-D*z)*(B-D*z)/4
    assert 0<2*D.high<B.low and 0<p.low<p.high<1
    m=((C*C+4*K*p).sqrt()-C)/(2*K)
    R=(1+I(1-4*z*z).sqrt())/2
    assert 0<m.low and (p/m-m).low>0
    assert (R*m*m-(1-R)*p).low>0
    assert (R*m+(1-R)*p/m-B*z+D*z*z).low>0
    assert (B-2*D*z-(p/m-m)*2*z/(2*R-1)).low>0
    # Off-axis ideal vertex, and two ideal endpoints
    d=2*K/(1-x)
    W=2-(2+2*K).sqrt()+1/d.sqrt()
    assert (W*W).high<4*p.low and C.high<2*p.low
    return p.high
def exceptions(f):
    g=Fan('D',22)
    g.P=[M]*len(f.edges)
    V=g.make()
    assert set(f.W)<=set(V)
    data=[]
    for k,(i,j)in enumerate(f.edges):
        p=cap(f,k)
        A=set()
        for s,v in V.items():
            if k not in v[5]:continue
            y,z=v[4][i],v[4][j]
            assert 0<=y<M and 0<=z<M
            if (M-max(y,z*f.K[k]//M))*(M-max(z,y*f.K[k]//M))>p*M*M:
                A.add(s)
        data.append((p,A))
    assert {k for k,(p,X)in enumerate(data)if X-set(f.W)}=={2,4}
    assert {name(s)for p,X in data for s in X-set(f.W)}=={'3.4','5.6/4'}
    print('full adjacent scan',g.tested,len(V),sum(len(A)for p,A in data))
    return data

def positive(H):
    n=len(H)
    s=lcm(*(x.denominator for a in H for x in a))
    A=[[int(x*s)for x in a]for a in H]
    d=1
    for i in range(n):
        m=A[i][i]
        assert m>0
        for j in range(i+1,n):
            for k in range(j,n):
                q,r=divmod(m*A[j][k]-A[i][j]*A[i][k],d)
                assert r==0
                A[j][k]=q
        d=m

def check(f,L,edges,cert):
    # Variables sqrt(2) x_1,...,sqrt(2) x_22 with an initial constant.
    n=f.n
    def T(i):
        return [0]+[int(j<=i)-int(i==n-1 and j==n)for j in f.R]
    H=[[Q(i==j,2)if i else Q(-int(j==0))for j in range(n+1)]for i in range(n+1)]
    cnt=0
    def coeff(i):
        g=high(Q(1,2*f.D[i]))
        assert 1<=2*f.D[i]*g*g<=1+Q(1,10**11)
        return [Q(1)]+[-g*v for v in T(i)[1:]]
    for key,w in cert:
        assert type(key)==type(w)==int and 0<=key<len(L)+len(edges)and w>0
        v=Q(w,10**8)
        if key<len(L):
            S,c=L[key];H[0][0]+=v*c/M
            for k,t in S:
                for j,h in enumerate(T(k)):H[0][j]-=v*t*h/(2*M)
        else:
            k,p=edges[key-len(L)]
            assert p>=Q(1,10000)
            cnt+=1
            a,b=map(coeff,f.edges[k])
            H[0][0]-=v*p
            for i in range(n+1):
                for j in range(i,n+1):H[i][j]+=v*(a[i]*b[j]+a[j]*b[i])/2
    positive(H)
    return cnt

def first_root(f,m):
    # Screen the next terminating wall in two successive directions.
    a,b=getwall(f,((1,m),))
    b=b[1]
    assert a.l>0 and b.l>0
    dirs=[(5,835),(6,850)]if m==5 else [(3,750),(4,781)]
    k=1;A=a;B=b
    for i,z in dirs:
        y=Q(z,1000)
        U=I(2*y/(1+y*y))
        K=I(Q(k,i)).sqrt()
        assert (A-B*K).low>0 and (A-B*K).high<1-y
        g=A*U-B*K
        d=(1-U*U).sqrt()
        assert d.low>0
        if m==5 and i==6:
            assert g.high<0
            break
        assert 0<g.low and (g/d).high<Q(1,2)
        for l in range(1,i):
            # If a left root occurs, its squared residual is at least l(i-l)/(2i).
            e=I(1-Q(l*(i-l),2*i)).sqrt()/d
            def neg(j,X,Y):
                return ((X*U-Y*I(Q(j,i)).sqrt())*e-Y*Q(min(l,j)*i-l*j,i)/I(2*j).sqrt()).high<0
            assert neg(k,A,B) or neg(1,a,b)
        # Forced equality with the previous wall, with no left support.
        r=B*K/A
        assert 0<r.low<r.high<1
        q=1/(1-r*r).sqrt()
        assert (q/I(i).sqrt()).low>1 and (q/I(i).sqrt()).high<2
        A=r*q;B=q;k=i
        if i==4:
            x=a*A-b*B/2
            if m==7:assert 0<x.low<x.high<Q(1,2)
            if m==8:assert Q(1,2)<x.low<x.high<low(Q(1,2))
    return dirs

def verify(prop=None):
    f=Fan('D',22)
    data=exceptions(f)
    eng=Engine(f)
    W={name(t):t for t in f.W}
    src=root/'shale.json'
    book={}if prop else json.loads(src.read_bytes())
    seen=set();cnt=Counter()
    lines=(root/'lastc22.tsv').read_text().splitlines()
    left=lines[:1]
    for raw in lines[1:]:
        t,g,n=raw.split()
        if t!='D'or g!='other':
            left.append(raw);continue
        assert n not in seen
        seen.add(n)
        F=[W[w]for w in n.split('+')if w!='empty']
        R,J=prepare(eng,F,[])
        assert not J
        L=R+compound(f,F)+strong(f,F)
        edges=[(k,p)for k,(p,A)in enumerate(data)if k not in (2,4)and not A.intersection(F)]
        extra=[[]]
        if n=='1/5'or n.startswith(('1/8','1/7+21/7','1/7+22/7'))or n=='1/7':
            m=next(m for S in F for j,m in S if j==1)
            assert m in (5,7,8)and ((1,m),)in F
            extra=[[row({i:high(Q(1,2*i))},Q(z,1000))]for i,z in first_root(f,m)]
            cnt['first root']+=1
        if prop:book[n]=[]
        for pos,T in enumerate(extra):
            if prop:
                cert=prop(f,L+T,[k for k,p in edges])
                assert cert,n
                book[n].append(cert)
            used=check(f,L+T,edges,book[n][pos])
            cnt['tests']+=1;cnt['quadratic']+=used
            cnt['linear']+=len(book[n][pos])-used
        assert len(book[n])==len(extra)
        cnt['supports']+=1
    dst=root/'shale22.tsv'
    if prop:
        src.write_text(json.dumps(book,separators=(',',':')))
        dst.write_text('\n'.join(left)+'\n')
    assert set(book)==seen and len(seen)==21 and dst.read_text().splitlines()==left
    print(dict(cnt),'remaining',len(left)-1)
if __name__=='__main__':verify()
