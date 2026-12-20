"""Independent local support and price searches for the historical ADE run."""
from itertools import combinations,product,combinations_with_replacement
from collections import Counter,defaultdict
from functools import cache,lru_cache
from math import isqrt
from pathlib import Path
from fractions import Fraction as Q
import sys,json
if not __debug__:raise RuntimeError("assertions required")
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from forest.kernel import build,BASE,bits
src=BASE/'ade'
M=10**8
R=range(22,26)
def rank(t):return int(t[1:])
types=sorted(['A'+str(n)for n in range(1,25)]+['D'+str(n)for n in range(4,25)]+['E6','E7','E8'],key=lambda s:(rank(s),s))
def title(F):return '+'.join(reversed(F))
def parse(key):return tuple(reversed(key.split('+')))
def read(tag):return (src/(tag+'.tsv')).read_text(encoding='utf-8-sig').splitlines()
def load(tag):return json.loads((src/(tag+'.json')).read_bytes())
def table(tag,n):
    ret={}
    for item in read(tag+str(n)):
        s,w=item.split('\t')
        F=parse(s)
        assert F not in ret and sum(map(rank,F))==n and len(F)>=2
        assert F==tuple(sorted(F,key=lambda s:(rank(s),s)))
        if tag=='remaining':ret[F]={'base':int(w)}
        else:
            L=[v.split('=') for v in w.split()]
            ret[F]={k:int(v)for k,v in L}
            assert len(L)==len(ret[F])
        assert ret[F] and all(0<=w<M for w in ret[F].values())
    return ret

@cache
def root(x):return isqrt((M*M*x.numerator)//x.denominator)
@cache
def J(x):
    assert 0<=x<=1
    y=M*root(x)//(M+1+root(1-x))
    assert x*(M*M+y*y)**2>=(2*y*M)**2
    return y
Q4=Q(1,4)
Q2=Q(1,2)
REG=J(Q4)
U='A1'
special={'E8':Q4,'A9':Q(1,20),'D9':Q(1,8)}
def exceptional(s,w):
    return s in special and w.h==special[s] and len(w.a)==1 and w.q==(Q4 if s=='E8' else 0)
def spectral(d,g):return g==d*d or g==(d+Q2)**2 or g>=(1+d)**2
stats=Counter()

class Local:
    def __init__(self,S):
        self.S=S
        self.r=rank(S)
        a,C,k,E=build(S[0],self.r)
        assert max(a)==1
        self.D=[Q(row[i],k) for i,row in enumerate(C)]
        self.C=[[Q(x,k)for x in row]for row in C]
        self.E=E
        self.K=[[1+root(x*x/(self.D[i]*self.D[j]))for j,x in enumerate(row)]for i,row in enumerate(self.C)]
        self.G=[M-1-root(1/d)for d in self.D]
        self.P=[]
        for i,j in E:
            q=self.K[i][j]-1
            assert q>=M//2
            self.P.append((M+q)*(M+q-1-root(2-Q(2*q,M)))//(4*(q+1)))
        self.P=tuple(self.P)
        self.O={d/4 for d in self.D if d<4}

@cache
def geo(s):return Local(s)
@cache
def dot(s,a,b):
    c=geo(s).C
    return sum((c[i][j] for i in a for j in b),Q(0))/4
@cache
def proj(s,a):
    g=geo(s)
    return tuple(sum(row[j] for j in a)**2/(4*d) for row,d in zip(g.C,g.D))
@cache
def cuts(s,a,h):
    g=geo(s)
    return tuple(J(h/u) if u>h else z if u==h else min(J(u/h),M-root(h)-1+root(u))
                 for u,z in zip(proj(s,a),g.G))

def merge(A,costs):
    out=A.copy()
    for x,b in A.items():
        for z in costs:
            p=x+z
            if p<1:out[p]=min(out.get(p,1),max(b,z))
    return out
@cache
def given(F):
    ret={Q(0):Q(0)}
    for t in F:ret=merge(ret,geo(t).O)
    return ret
@cache
def generic(m):
    # Unbounded multiset generating series. Values are the least possible
    # maximum contact term at each external total.
    a=[{Q(0):Q(0)} for _ in range(m+1)]
    for s in types:
        for h in range(rank(s),m+1):
            for x,v in merge(a[h-rank(s)],geo(s).O).items():
                a[h][x]=min(a[h].get(x,1),v)
    return a[m]

class Wall:
    def __init__(self,s,a,q,h):
        g=geo(s)
        self.a=a
        self.q=q
        self.h=h
        self.Y=Y=cuts(s,a,h)
        B=proj(s,a)
        W={}
        for e,(i,j) in enumerate(g.E):
            if min(B[i],B[j])<h or max(B[i],B[j])==h:continue
            v=max((Y[i]+Y[j])//2,(M+g.K[i][j]-1)*max(Y[i],Y[j])//(2*M))
            if v<g.P[e]:W[e]=v
        self.prices=W
        self.deficit=sum(g.P[e]-p for e,p in W.items())
        self.low=q==h<Q2 and all((sum(row[k]for k in a)/2).denominator==1 for row in g.C)
        self.critical=exceptional(s,self)

@cache
def records(s):
    g=geo(s)
    C,D=g.C,g.D
    if s==U:return (), (0,), (REG,)
    r=g.r
    _,A,k,_=build(s[0],r)
    d=[row[i]for i,row in enumerate(A)]
    f=[min(c,J(1-1/v),REG)for c,v in zip(g.G,D)]
    support=[]
    # A deletion of finite cost <1 leaves <=3 half contacts. The only
    # common wall with a contact of size one is at a leaf, at zero q.
    for size in range(1,5):
        for a in combinations(range(r),size):
            p=[sum(row[j] for j in a)for row in A]
            b=sum(p[j]for j in a)-4*k
            if any(u*u>b*z for u,z in zip(p,d)):support.append(a)
    for j in range(r):
        adj=[i if j==l else l for i,l in g.E if i==j or l==j]
        if len(adj)==1:support.extend([(j,j),(j,j,adj[0])])
    V=[]
    for a in sorted(support):
        offset=dot(s,a,a)-1
        B=proj(s,a)
        if offset>0:
            for i,x in enumerate(B):
                if x>offset:f[i]=min(f[i],J(offset/x))
        limit=max(min(B[i],B[j])for i,j in g.E)
        if offset>limit:continue
        for q,m in (generic(25-r).items() if len(set(a))==len(a) else [(Q(0),Q(0))]):
            h=offset+q
            if h<=0 or h>limit or h<m:continue
            w=Wall(s,a,q,h)
            if w.prices:V.append(w)
    V.sort(key=lambda w:(-w.deficit,w.a,w.q))
    return tuple(V),tuple(f),tuple(max(y,REG) for y in f)

def walls(s):return records(s)[0]
def base(s,reg=False):return records(s)[1+int(reg)]

@cache
def allowed(s,F=None,reg=False,ban=False):
    L=given(F) if F is not None else generic(25-rank(s))
    return sum(1<<i for i,w in enumerate(walls(s)) if L.get(w.q,100)<=w.h
               and not (reg and not w.q and w.h<Q2) and not (ban and w.critical))
@cache
def compatible(s,i):
    w=walls(s)[i]
    out=0
    for j,z in enumerate(walls(s)):
        if i==j:continue
        d=dot(s,w.a,z.a)
        # Exact interval contains 0 or 1/2 if delta >=0 and
        # sqrt(hg)<=delta + sqrt(qq'). Divergent values start at one.
        H=w.h*z.h
        q=w.q*z.q
        def contains(v):
            v2=v*v
            r=H-v2-q
            return H>=v2 and (r<=0 or r*r<=4*q*v2)
        if H>=(1+d)**2 or contains(d) or contains(d+Q2):out|=1<<j
    return out

def envelope(s,bits0,P=None):
    t=list(geo(s).P if P is None else P)
    V=walls(s)
    for k in bits(bits0):
        for i,v in V[k].prices.items():
            if v<t[i]:t[i]=v
    return tuple(t)

@lru_cache(200000)
def dual(s,Y,P):
    if s==U:return max(0,Y[0])**2//M
    g=geo(s)
    rows=[(i,i,v)for i,v in enumerate(Y)if v>0]
    rows.extend((i,j,c)for (i,j),c in zip(g.E,P)if 2*c>Y[i]+Y[j])
    # Optimize in the scale of the integer multiplier. An update changes
    # two entries of z. The final quadratic test uses integer arithmetic.
    K=g.K
    lin=[0]*g.r
    weight=[0]*len(rows)
    unit=1<<20
    for sweep in range(21):
        changes=0
        for k,(i,j,c) in enumerate(rows):
            den=2*(M+K[i][j])
            dx=max(-weight[k],(4*M*unit*c-lin[i]-lin[j]+den//2)//den)
            if -10*unit<dx<10*unit:continue
            weight[k]+=dx
            changes+=1
            for l,(x,y) in enumerate(zip(K[i],K[j])):lin[l]+=dx*(x+y)
        if not changes:break
    z=Counter()
    val=0
    for (i,j,c),v in zip(rows,weight):
        w=(v+unit//2)//unit
        assert w>=0
        z[i]+=w
        z[j]+=w
        val+=8*M*w*c
    obj=val-sum(a*b*K[i][j]for i,a in z.items()if a for j,b in z.items()if b)
    return obj//(4*M*M)

@cache
def price(s,Y,start):
    if s==U:return Y[0]**2//M
    V=walls(s)
    best=min(M,7500000*rank(s))
    stack=[(start,0,Y)]
    while stack:
        pending,yes,y=stack.pop()
        stats['local_nodes']+=1
        p=envelope(s,pending|yes)
        v=dual(s,y,p)
        if v>=best:continue
        if not pending:
            best=v
            continue
        b=pending&-pending
        j=b.bit_length()-1
        stack.append((pending-b,yes,y))
        stack.append(((pending-b)&compatible(s,j),yes|b,tuple(map(max,y,V[j].Y))))
    return best

def charge(s,out,reg,ban=False):
    if s==U:return REG**2//M if reg else 0
    return price(s,base(s,reg),allowed(s,out,reg,ban))

def sumprice(F,generic0,ban):
    L=[]
    for i,t in enumerate(F):
        out=None if generic0 else F[:i]+F[i+1:]
        L.append(tuple(charge(t,out,b,ban)for b in [False,True]))
    return min(sum(v[j!=a] for j,v in enumerate(L))for a in range(len(F)+1))

def inputs():
    # Rank generating polynomial. Each ADE type is an independent
    # geometric series and factors are accumulated in canonical order.
    ways=[[] for _ in range(26)]
    ways[0]=[()]
    for t in types:
        for i in range(rank(t),26):
            ways[i].extend(f+(t,) for f in ways[i-rank(t)])
    return ways

def first():
    local=[]
    for s in types[1:]:
        lo,hi=[charge(s,None,b)for b in [False,True]]
        local.append((s,len(walls(s)),lo,hi))
        print(s,lo,hi,stats['local_nodes'],flush=True)
    with (HERE/'local.tsv').open('w') as f:
        for row in local:print(*row,sep='\t',file=f)
    rows=inputs()
    out=[]
    for n in R:
        d=table('remaining',n)
        for F in rows[n]:
            if len(F)==1:continue
            v=sumprice(F,True,False)
            if v<M:v=sumprice(F,False,False)
            old=d.pop(F,{}).get('base',M)
            assert v>=old,(F,v,old)
            out.append((n,title(F),v,old))
        assert not d
        print(n,len(out),stats,flush=True)
    with (HERE/'blocks.tsv').open('w')as f:
        print('n\tforest\tverified\tneeded',file=f)
        for row in out:print(*row,file=f,sep='\t')
if __name__=='__main__':first()
