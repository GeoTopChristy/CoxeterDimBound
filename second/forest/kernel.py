"""Local independent verifier of the disconnected-diagram component trees.

Only numbers and opaque branching/weight data are read from the archive.
An ordinary-edge bit represents both endpoint deletions simultaneously.
The contact supports are found level by level by joining feasible subsets.
"""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache, lru_cache
from itertools import combinations, product
from math import isqrt, lcm
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Assertions must be enabled")
BASE=Path(__file__).resolve().parents[2]/'partIII'
M=10**9
Z=10**14
stats=Counter()

def load(name):
    def object_unique(entries):
        d=dict(entries)
        assert len(d)==len(entries),('duplicate JSON key', name)
        return d
    return json.loads((BASE/(name+'.json')).read_bytes(), object_pairs_hook=object_unique)

def rounded_root(n,d,scale):
    assert n>=0 and d>0
    g=n*scale*scale
    r=isqrt(g//d)
    return r,r+(r*r*d!=g)

def down(a,b=1):
    return isqrt(a*M*M//b)

def rt(a,b=1):
    return rounded_root(a,b,Z)

def J2(a,b):
    # Certificate grid. The final inequality in polynomials validates the
    # rounded lower endpoint directly using J^{-1}(v) = 2v/(1+v^2).
    assert 0<=a<b
    j=(M*down(a,b))//(M+1+down(b-a,b))
    assert 0<=j<M and 4*b*(j*M)**2<=a*(M*M+j*j)**2
    return j

@cache
def wt(d):
    l,h=rt(d)
    u,v=rt(5*d)
    return {3:(l,h),4:rt(d*2),5:((l+u)//2,-(-(h+v)//2)),6:rt(d*3),7:(9*l//5,2*h)}

# 2 cos(pi/7) is the largest zero of this polynomial.
assert 18018**3-18018**2*10000-2*18018*10000**2+10000**3<0

@cache
def build(t,r):
    """Explicit classical dual roots. Attach the exceptional leaves by bordering."""
    if t=='X':t='E'
    assert (t=='A' and r>=1 or t=='B' and r>=2 or t=='D' and r>=4
            or t=='F' and r==4 or t=='E' and r in (6,7,8))
    d=[1]*r
    if t=='B':d[-1]=2
    if t=='F':d[-2:]=[2,2]
    e=[(j-1,j) for j in range(1,r)]
    if t=='D':e[-1]=(r-3,r-1)
    if t=='E':e[-1]=(2,r-1)
    if t in 'ABD':
        def classical(i,j):
            if i>j:i,j=j,i
            if t=='A':return Q(2*i*(r+1-j),r+1)
            if j<=r-(1 if t=='B' else 2):return Q(2*i)
            if i<=r-(1 if t=='B' else 2):return Q(i)
            return Q(r,2)-(i!=j)
        a=[[classical(i,j) for j in range(1,r+1)] for i in range(1,r+1)]
    else:
        a=[[Q(1)]]
        for i,j in e:
            pivot=d[j]-a[i][i]*Q(d[j]**2,4)
            assert pivot>0
            col=[q*d[j]/2 for q in a[i]]
            for h,row in enumerate(a):
                for k,y in enumerate(col):row[k]+=col[h]*y/pivot
                row.append(col[h]/pivot)
            a.append([y/pivot for y in col]+[1/pivot])
    den=lcm(*(c.denominator for row in a for c in row))
    c=[[int(w*den) for w in row] for row in a]
    # Multiply by twice the symmetrically scaled Coxeter Gram. This also
    # checks the common integer denominator used in the certificate codec.
    for i,row in enumerate(c):
        z=[2*d[j]*v for j,v in enumerate(row)]
        for u,v in e:
            z[u]-=d[v]*row[v]
            z[v]-=d[v]*row[u]
        assert z==[2*den*(j==i) for j in range(r)]
        assert all(x>0 for x in row)
    return d,c,den,[(i,j)for i,j in e if d[i]==d[j]]

def pairbound(k):
    assert M//2<=k<M
    root=1+down(2*(M-k),M)
    return ((k+M-root)*(k+M))//(4*k)

def bits(mask):
    while mask:
        b=mask&-mask
        yield b.bit_length()-1
        mask^=b

def ycut(h,k,lo,hi,H,dd,ideal):
    """All possibilities for h <= A^2 H <= k and lo <= b^2 H dd <= hi."""
    L,U=h*dd,k*dd
    ans=M
    if L<hi:ans=J2(L,hi)
    if L<=hi and lo<=U:ans=min(ans,ideal)
    if lo<U:
        ans=min(ans,J2(lo,U),M-1-down(k,H)+down(lo,H*dd))
    return ans

class Record(dict):
    """An ordinary pair price map with exterior tick metadata."""
    def __init__(self,q,z):
        self.q=q
        self.z=z
    def copy(self):
        r=Record(self.q,self.z)
        r.update(self)
        return r

TOWER=((6,6),(8,8),(9,12),(12,16),(16,20),(20,24))
LOW=((6,6),(8,8),(9,10),(10,12),(12,16),(16,20),(20,24))

class Geometry:
    def __init__(self,t,r):
        self.t=t
        self.r=r
        self.a,self.C,self.k,self.E=build(t,r)
        self.W=list(map(wt,self.a))
        self.H=4*self.k*Z*Z
        self.d=[row[i] for i,row in enumerate(self.C)]
        self.K=[[down(v*v,self.d[i]*self.d[j])+1 for j,v in enumerate(row)]
                for i,row in enumerate(self.C)]
        self.P=[pairbound(self.K[i][j]-1) for i,j in self.E]
        self.ideal0=[M-1-down(self.k,a*d) for a,d in zip(self.a,self.d)]
        ix=range(r)
        assert all(3*x*d>=4*self.k for x,d in zip(self.a,self.d))
        # Schur matrices are entrywise nonnegative. In particular the
        # residual costs can only increase upon adding a contact.
        for j,row in enumerate(self.C):
            assert all(v*self.d[j]>=row[i]*row[k]
                       for i,c in enumerate(self.C) for k,v in enumerate(c))
        base=Q(1,4)
        for i in ix:
            for m,(l,u) in self.W[i].items():
                aa,bb=self.d[i]*l*l,self.d[i]*u*u
                if aa>self.H:base=min(base,Q(aa-self.H,aa))
                elif bb>self.H:
                    assert self.norm_one(i,m)
        for i,j in combinations(ix,2):
            v=self.norm(((i,3),(j,3)),0)
            if v<=self.H:
                assert t=='A' and (i,j)==(0,r-1) and v==self.H
                # A pure wall cannot have m=1. A third site contains a
                # different pair. With these two sites raise at least one.
                v+=min(self.d[i],self.d[j])*(wt(1)[4][0]**2-Z*Z)
            assert v>self.H
            base=min(base,Q(v-self.H,v))
        j=J2(base.numerator,base.denominator)
        self.start=[min(j,y) for y in self.ideal0]
        self.normal=[max(y,J2(1,4)) for y in self.start]
        self.catalog=None
        self.tickcache={}
    def norm(self,S,e):
        return sum(self.C[i][j]*self.W[i][p][e]*self.W[j][q][e]
                   for i,p in S for j,q in S)
    def norm_one(self,i,m):
        return self.a[i]*self.d[i]*{3:1,4:2,6:3}.get(m,0)==4*self.k
    def proj(self,S,e):
        col=[(i,self.W[i][m][e]) for i,m in S]
        return [sum(row[i]*p for i,p in col)**2 for row in self.C]
    def supports(self):
        # Enumerate supports globally. At step h+1 all h-subsets must
        # contain the same edge bit, independently of the sign of m-1.
        # If both deletions are weak and one strict, their retained
        # diagonals cost >=1/4 per surviving contact, hence size <=4.
        if self.catalog is not None:return self.catalog
        E,H,D=self.E,self.H,self.d
        layer={}
        pool={}
        def include(S,mask,dst):
            bot=self.norm(S,0)
            v=self.proj(S,0)
            A=0
            for e in bits(mask):
                i,j=E[e]
                x=(H-bot)*D[i]+v[i]
                y=(H-bot)*D[j]+v[j]
                if x>=0 and y>=0 and x+y>0:A|=1<<e
            if not A:return
            dst[S]=A
            top=self.norm(S,1)
            if bot<=H<top:assert len(S)==1 and self.norm_one(*S[0])
            w=self.proj(S,1)
            # Upper h after clipping by at least one possible pair.
            cap=max(min(-(-w[i]//D[i]),-(-w[j]//D[j])) for i,j in E)
            pool[S]=(A,bot,top,v,w,cap)
        for i in range(self.r):
            for m in self.W[i]:include(((i,m),),(1<<len(E))-1,layer)
        for size in range(2,5):
            groups=defaultdict(list)
            for s in layer:groups[s[:-1]].append(s)
            nxt={}
            for ss in groups.values():
                for a,b in combinations(sorted(ss),2):
                    if a[-1][0]==b[-1][0]:continue
                    mask=layer[a]&layer[b]
                    if not mask:continue
                    S=a+(b[-1],)
                    for j in range(size-2):
                        mask&=layer.get(S[:j]+S[j+1:],0)
                    if mask:include(S,mask,nxt)
            layer=nxt
        stats['support_keys']+=len(pool)
        self.catalog=pool
        return pool
    def tick(self,q,z,single,strict):
        # The implicit branch order uses the precision M of the archive.
        single=single and z>12
        strict=strict and self.t in 'BD'
        tag=q,z,single,strict
        if tag in self.tickcache:return self.tickcache[tag]
        out=self.tickcache[tag]=[]
        H,D=self.H,self.d
        I=self.ideal0.copy()
        if strict:I[0]=M//2
        for S,(mask,bot,top,v,w,cap) in self.supports().items():
            # H-scaled full norm and deleted norms have the same denominator.
            if q:
                if top<H and (single or z<=12):continue
                h=max(bot-H+q*H//24, H//4)
                if z<=12:h=max(h,q*H//24)
                k=min(cap,top-H-(-z*H//24))
            else:
                if bot<=H:continue
                h,k=bot-H,top-H
            if h<=0 or h>k:continue
            pair=Record(q,z)
            yy={}
            def val(i):
                if i in yy:return yy[i]
                d=D[i]
                # Slack 1-F_i is monotone decreasing in every contact.
                residual=(H-bot)*d+v[i]-q*H*d//24
                if residual<0:return M
                if residual==0:return I[i]
                g=J2(h*d,h*d+residual)
                if top!=bot or q!=z or q*H*d%24:
                    g=min(g,I[i])
                y=ycut(h,k,v[i],w[i],H,d,I[i])
                g=max(y,g)
                yy[i]=g
                return g
            for e in bits(mask):
                i,j=self.E[e]
                if w[i]<h*D[i] or w[j]<h*D[j] or (w[i]==h*D[i] and w[j]==h*D[j]):continue
                a,b=val(i),val(j)
                if max(a,b)==M:continue
                rhs=max((a+b)//2,(M+self.K[i][j]-1)*max(a,b)//(2*M))
                if rhs<self.P[e]:pair[e]=rhs
            if pair:
                Y=[ycut(h,k,v[i],w[i],H,d,I[i]) for i,d in enumerate(D)]
                order=(sum(p-self.P[e] for e,p in pair.items()),(mask&-mask).bit_length(),S,q,z)
                out.append((order,(S,int(bool(q)),h,k,Y,pair)))
        return out

@lru_cache(8)
def geom(t,r):return Geometry(t,r)

class Block:
    def __init__(self,t,r,ranges=TOWER,exception=False,only=False):
        if t=='X':t='E'
        g=geom(t,r)
        self.t,self.r=t,r
        self.a,self.C,self.k,self.E=build(t,r)
        self.w=g.W
        self.K=[a[:] for a in g.K]
        self.H=g.H
        self.P=g.P[:]
        self.Y,self.normal=g.start[:],g.normal[:]
        self.ranges=list(ranges)
        self.exception=bool(exception)
        self.only=bool(only)
        self.outer=None
        self.compat={}
        self.cells=0
        rows=[v for q,z in [(0,0)]+self.ranges for v in g.tick(q,z,only,exception)]
        self.V=[(S,m,x,y,w.copy(),f.copy()) for _,(S,m,x,y,w,f) in sorted(rows,key=lambda p:p[0])]
    def q(self,v):return v[5].q
    def ok(self,i,j):
        a,b=self.V[i],self.V[j]
        f,g=a[-1],b[-1]
        bot,top=((0,24000*int(bool(a[1] and b[1]))) if self.outer is None
                 else self.outer.get((f.q,g.q),(0,0)))
        return compatible(self.t,len(self.a),a[0],a[2],a[3],b[0],b[2],b[3],bot,top)
    def check(self,flag,cap,tree,leaf=None,ext=True):
        n=verify(self,flag,cap,tree,leaf,ext)
        self.cells+=n
        return n

@lru_cache(250000)
def compatible(t,r,S,x,y,T,l,h,bot,top):
    a,C,k,_=build(t,r)
    H=4*k*Z*Z
    lim=[isqrt(x*l)-(-(-H*top//24000)), isqrt(y*h)+1-H*bot//24000]
    for i,m in S:
        for j,n in T:
            a0,a1=wt(a[i])[m]
            b0,b1=wt(a[j])[n]
            lim[0]-=C[i][j]*a1*b1
            lim[1]-=C[i][j]*a0*b0
    lo,hi=lim
    assert lo<=hi
    # The spectrum includes zero and every value in [1,infinity).
    if hi<0:return False
    if lo<=0 or hi>=H:return True
    return any(2*Z*lo<=H*v and 2*Z*hi>=H*u for u,v in wt(1).values())

def square(b,Y,T,weights,target):
    rows=[(i,i,y) for i,y in enumerate(Y) if y>0]
    rows.extend((i,j,v) for (i,j),v in zip(b.E,T,strict=True) if Y[i]+Y[j]<v*2)
    total=0
    vec=defaultdict(int)
    for u,w in weights:
        assert type(u)==type(w)==int and 0<=u<len(rows) and w>=0
        i,j,x=rows[u]
        total+=8*M*x*w
        vec[i]+=w
        vec[j]+=w
    for i,c in vec.items():
        total-=c*c*b.K[i][i]
    for i,j in combinations(vec,2):
        total-=2*vec[i]*vec[j]*b.K[i][j]
    floor=total//(4*M*M)
    assert floor>=target,(b.t,b.r,target,floor,Y,T,weights)
    return floor

def verify(b,flag,target,tree,leaf=None,ext=True):
    """Keep pending and positive records as separate bitsets.

    A negative branch may remove one bit only. At a leaf the eligible
    records are the union of both masks, including all positive bits.
    """
    assert type(target)==int and 0<target<=M
    V=b.V
    eligible=sum((1<<i) for i,v in enumerate(V)
                 if (ext or not v[1]) and (not flag or v[1] or 2*v[3]>=b.H))
    initial=b.normal if flag else b.Y
    assert len(initial)==b.r
    stack=[(tree,eligible,0,initial)]
    pos_masks={}
    split=leaves=checked=removed=0
    minimum=None
    while stack:
        node,pending,positive,Y=stack.pop()
        assert type(node)==list and node
        if node[0] is None:
            assert len(node)==3 and pending
            pick=pending&-pending
            i=pick.bit_length()-1
            rem=pending^pick
            stack.append((node[2],rem,positive,Y))
            if i not in pos_masks:pos_masks[i]=[0,0]
            check,ok=pos_masks[i]
            for j in bits(rem&~check):
                check|=1<<j
                if b.ok(i,j):ok|=1<<j
            pos_masks[i]=[check,ok]
            checked+=rem.bit_count()
            removed+=(rem&~ok).bit_count()
            better=list(map(max,Y,V[i][4]))
            assert len(better)==b.r
            stack.append((node[1],rem&ok,positive|pick,better))
            split+=1
            continue
        T=b.P.copy()
        for k in bits(pending|positive):
            f=V[k][5]
            for e,w in f.items():
                if w<T[e]:T[e]=w
        if leaf is None:
            cost=square(b,Y,T,node,target)
            if minimum is None or cost<minimum:minimum=cost
        else:leaf(b,Y,T,node)
        leaves+=1
    assert split+1==leaves
    b.last_result=(target,minimum,eligible.bit_count(),split,leaves,checked,removed)
    stats.update(trees=1,splits=split,leaves=leaves,pair_tests=checked,incompatible=removed)
    return leaves+split

# Exterior factor profiles. Generate the intervals from the dual diagonals,
# then apply the coarsening used by the tree-address convention.
_lower={'A1':1000,'A2':500,'A3':333,'A4':250,'A9':100,'B2':700,'B3':570,
        'D4':500,'D9':100,'I2':800}

@cache
def exterior_profile(s):
    t,r=s[0],int(s[1:])
    low=_lower.get(s,0)
    g0,g1=rt(5)
    phi=(Q(3*Z+g0,8*Z),Q(3*Z+g1,8*Z))
    if t in 'HI':
        assert s in ('H3','H4','I2')
        if t=='I':
            # l >= 6 gives C_ii >= 4. Only l=5 remains.
            assert phi[0]>Q(low**2,10**6)
        else:assert low==0
        def chain(p):
            # Determinants of the leading blocks for the 5-3-3 chain.
            seq=[Q(1),Q(1),1-p]
            while len(seq)<=r:seq.append(seq[-1]-seq[-2]/4)
            assert min(seq)>0
            return [seq[i]*Q(r-i,2**(r-i-1))/seq[r] for i in range(r)]
        diam=zip(chain(phi[0]),chain(phi[1]))
    else:
        a,C,k,E=build(t,r)
        d=[C[i][i] for i in range(r)]
        assert all(x*x*10**6>=low**2*d[i]*d[j] for i,row in enumerate(C) for j,x in enumerate(row))
        diag=[Q(x*y,k) for x,y in zip(a,d)]
        diam=zip(diag,diag)
    slots=set()
    for l,h in diam:
        assert 1<=l<=h
        for v,V in [(Q(1,4),)*2,(Q(1,2),)*2,phi,(Q(3,4),)*2,(Q(81,100),Q(1))]:
            x,y=24*l*v,24*h*V
            if x>=24:continue
            lo=x//1
            hi=min(24,-(-y//1))
            if t=='A' and 13<=r<=22 and lo in (20,21):lo,hi=20,22
            assert lo<=x<=min(y,24)<=hi
            slots.add((lo,hi))
    return low,sorted(slots)

# Stock keys for convenience in the other forest checks. The factors for
# a specified diagram are always reconstructed, even if no wall occurs.
qdata={s:exterior_profile(s) for s in ['H3','H4','I2','X8','E6','E7','E8','F4']+
        [t+str(r) for t,a in [('A',1),('B',2),('D',4)] for r in range(a,26)]}

@lru_cache(2048)
def patterns(out):
    # An absent factor contributes zero. A new nonzero contribution only
    # increases q, so 24q >=24 is permanent. Factor identities are retained.
    state={():0}
    for i,s in enumerate(out):
        _,slots=exterior_profile(s)
        plus={}
        for S,tot in state.items():
            for l,h in slots:
                if tot+l<24:plus[S+((i,l,h),)]=tot+l
        state.update(plus)
    groups=defaultdict(list)
    for S,q in state.items():
        if not S:continue
        z=min(24,sum(h for i,l,h in S))
        groups[q].append((z,S))
        assert z>=q and (len(S)==1 or q>=12)
    return groups

@lru_cache(2048)
def outside(out):
    groups=patterns(out)
    ranges=[]
    for q,slots in sorted(groups.items()):
        # Two disjoint singleton contacts have 24q=12 but do not imply
        # m>=1. Keep this possibility in a mixed bin ending beyond 12.
        ranges.append((q,max(13 if q==12 and len(s)>1 else z for z,s in slots)))
    profiles=[exterior_profile(s) for s in out]
    span={}
    for q,A in groups.items():
        for p,B in groups.items():
            if (p,q) in span:
                span[q,p]=span[p,q]
                continue
            lo=24000
            hi=0
            for (_,U),(_,V) in product(A,B):
                x=y=0
                for i,a,b in U:
                    for j,c,d in V:
                        if i!=j:continue
                        x+=profiles[i][0]*isqrt(a*c)
                        y+=1000*(1+isqrt(b*d-1))
                lo=min(lo,x)
                hi=max(hi,y)
            span[q,p]=(lo,hi)
    return ranges,span,sum(bool(w)for _,w in profiles)==1

@lru_cache(250000)
def exterior_price(a,h,H):
    x=a*H//24
    y=min(J2(x,h), M-1-down(h,H)+down(x,H))
    return max(0,y)**2//M

class End(Block):
    def __init__(self,t,r,out,lo,maxout,key='all'):
        assert len(out)==len(lo) and key in ('all','finite','ideal')
        names=tuple(s.upper() for s in out)
        ex=any(s.islower() for s in out)
        ranges,outer,one=outside(names)
        super().__init__(t,r,ranges,ex,one)
        self.outer=outer
        H=self.H
        groups=patterns(names)
        original=sum(lo)
        g=geom(t,r)
        chosen=[]
        for v in self.V:
            S,m,x,y,Y,f=v
            if not m and ex and y*2<=H:continue
            if key=='finite' and 10*y<23*H:continue
            if key=='ideal' and not m and y<H:continue
            if not m:
                chosen.append(v)
                continue
            q=f.q
            _,bot,top,*_=g.supports()[S]
            def affordable(pat):
                if len(pat)==1 and top<H:return False
                rest=maxout-original
                for i,a,b in pat:
                    z=H*a//24
                    if y<z:return False
                    # In the direction of the sole contact on i, b_i^2=q_i.
                    # Invoke the b_i<A alternative only with a strict proof.
                    if y>z and (24*x>H*b or bot+(q-a)*H//24>H):
                        rest-=max(0,exterior_price(a,y,H)-lo[i])
                return rest>0
            if not any(affordable(p) for _,p in groups[q]):
                stats['outside_pruned']+=1
                continue
            if (t in 'BD' and r>=10 and S==((1,3),) and q in (6,8,12)
                    and all(z==q and len(p)==1 for z,p in groups[q])):
                j=48//q-1
                assert self.a[j]==1 and self.C[1][1]==self.C[1][j]==4*self.k
                assert self.C[j][j]*q==96*self.k
                Y[j]=max(Y[j],M-1-(down(q,24)+1)//2)
            chosen.append(v)
        self.V=chosen
        if key=='ideal':
            assert t in 'BD' and names==('A1',)
            for j in range(1,r):
                k=r if t=='D' and j==r-2 else j+1
                self.normal[j]=max(self.normal[j],down(k,8)*85//200)
            self.normal[7]=3*M//4

def Low(t,r):
    b=Block(t,r,LOW)
    chosen=[]
    for v in b.V:
        S,m,x,y,Y,f=v
        if t=='X' and S==((6,3),) and f.q==6:continue
        if y>=b.H or f.q>=10 or (f.q==6 and 4*x<=b.H):
            chosen.append(v)
    b.V=chosen
    return b

@cache
def coarse(d):
    assert d in (6,8,9,10,11,12)
    single=[(6,6),(8,8),(9,10),(10,11),(11,12),(12,12),(12,13),(13,16),(16,20),(20,24)]
    boxes=[(q,z,q,1) for q,z in single if q>=d]
    boxes.extend((q,min(q+3,24),d,2) for q in range(2*d,24,3))
    assert all(any(l<=v<h and n==1 for l,h,_,n in boxes) for v in range(max(9,d),24))
    assert all(any(l<=v<h and n==2 for l,h,_,n in boxes) for v in range(2*d,24))
    return tuple(boxes)

@lru_cache(8)
def singles(s):
    # For the threshold 2h<b_i^2, each contact satisfies beta^2 Cjj <2
    # and any four contacts have norm >2 by a split into two pairs.
    g=geom(s[0],int(s[1:]))
    H=g.H
    choices={}
    for i,a in enumerate(g.a):
        assert a*g.d[i]*123**2>2*g.k*10000
        l,u=rt(a)
        opts=[g.W[i][m] for m in range(3,7)]
        opts.extend((p*l//50,-(-((p+1)*u)//50)) for p in range(90,123))
        choices[i]=[(x,y) for x,y in opts if x*x*g.d[i]<2*H]
    cat=[]
    for size in (1,2,3):
        for ix in combinations([i for i in choices if choices[i]],size):
            if g.norm(tuple((i,3) for i in ix),0)>=2*H:continue
            # Test the complete support and every label tuple at once.
            def vector(w):
                p=[sum(row[i]*t for i,t in zip(ix,w)) for row in g.C]
                return sum(p[i]*t for i,t in zip(ix,w)),[x*x for x in p]
            for S in product(*(choices[i] for i in ix)):
                lo,hi=zip(*S)
                m,L=vector(lo)
                if m>=2*H:continue
                u,R=vector(hi)
                exact=False
                if m<=H<u:
                    assert len(ix)==1
                    i=ix[0]
                    assert any(S[0]==g.W[i][l] and g.norm_one(i,l) for l in (3,4,6))
                    exact=True
                cat.append((m,u,L,R,exact))
    return cat

def ideal(s,st,noideal=False):
    g=geom(s[0],int(s[1:]))
    I=[]
    for dd,scale in zip(g.d,g.a):
        d=dd*scale
        jump=st>0 and (d<2*g.k or (st==2 and d==2*g.k))
        y=M-1-down(g.k,d*(1+jump))
        if st:y=max(y,M-1-down(1,2))
        I.append(M if noideal else y)
    return I

@lru_cache(5000)
def solo_bins(s,st,noideal,q,z,mnh,cnt,ell):
    g=geom(s[0],int(s[1:]))
    H=g.H
    I=ideal(s,st,noideal)
    C=[min(c,J2(1,2)) for c in I]
    result=[]
    for m,u,L,R,equal in singles(s):
        if (cnt==1 and u<H) or (not q and equal):continue
        h=m-H+q*H//24
        k=u-H-(-z*H//24)
        if q:h=max(h,mnh*H//24)
        elif st:h=max(h,H//2)
        if st==2:
            if not q or z<ell:
                if k*2<=H:continue
                h=max(h,H//2)
            elif ell:h=max(h,H*ell//24)
        if h>k or k<=0 or 2*h>=u:continue
        assert h>0
        # For a finite cut choose the stronger of the individual ratio
        # and total projection bounds. No other ray is assumed finite.
        points=[]
        for i,d in enumerate(g.d):
            if 2*h*d>=R[i]:continue
            rhs=max(J2(h*d,R[i]),J2(h,h+H-q*H//24))
            if rhs<C[i]:points.append((i,rhs))
        if not points:continue
        y=[max(0,ycut(h,k,L[i],R[i],H,d,I[i])) for i,d in enumerate(g.d)]
        result.append(([(i,max(y[i],p)) for i,p in points],y))
    return result

def fixedpoint(s,st,boxes,cap,noideal=False,ell=0):
    assert st in (0,1,2) and 0<cap<=M
    g=geom(s[0],int(s[1:]))
    ceiling=[min(y,J2(1,2)) for y in ideal(s,st,noideal)]
    active=[]
    for q,z,mnh,cnt in [(0,0,0,0)]+list(boxes):
        if q<18:active.extend(solo_bins(s,st,noideal,q,z,mnh,cnt,ell))
    # Equivalent integer threshold for each direction pair. Once removed
    # from the envelope a wall cannot re-enter as the lower bounds rise.
    thresh=[(i,j,isqrt(2*cap*(M+g.K[i][j])-1)) for i in range(g.r) for j in range(i+1)]
    y=[0]*g.r
    stats['solo_entries']+=len(active)
    while True:
        stats['solo_passes']+=1
        new=ceiling[:]
        keep=[]
        for points,W in active:
            Y=list(map(max,W,y))
            if any(Y[i]+Y[j]>v for i,j,v in thresh):
                stats['solo_pruned']+=1
                continue
            for i,v in points:
                if v<new[i]:new[i]=v
            keep.append((points,W))
        if new==y:return new
        assert all(x>=w for w,x in zip(y,new))
        y,active=new,keep

def directions(s,status,out,limit):
    boxes={(q,z,max(t for i,t,h in a),len(a))
           for q,p in patterns(tuple(out)).items() for z,a in p}
    return fixedpoint(s,status,boxes,limit,any(t.startswith('H') for t in out))

def generic(s,st,d,ell,cap):
    assert (st==2 and d<=ell<=12) or (st<2 and ell==0)
    bins=coarse(d)
    Y=fixedpoint(s,st,bins,cap,False,ell)
    regions=sorted({(q,z) for q,z,_,_ in bins})
    b=Block(s[0],int(s[1:]),regions,st==2)
    init=b.normal if st else b.Y
    init[:]=list(map(max,init,Y))
    upper=dict(regions)
    selected=[]
    for v in b.V:
        S,m,x,y,V,f=v
        if st==2:
            if 24*y<ell*b.H:continue
            if 2*y<=b.H and upper.get(f.q,0)<ell:continue
        if s=='X8' and S==((6,3),) and f.q==6 and 4*y==b.H:continue
        selected.append(v)
    b.V=selected
    return b

def shortwall(kind,t,r):
    assert kind in ('a9','d9') and 4<=r<19
    b=Low('E' if t=='X' else t,r)
    fixed=kind=='a9'
    for i in range(r):
        diag=Q(b.a[i]*b.C[i][i],b.k)
        v=J2(9,20) if fixed and diag in (Q(4,3),2,4) else J2(1,2)
        b.normal[i]=max(v,b.normal[i])
    H=b.H
    selected=[]
    for v in b.V:
        S,m,x,y,Y,f=v
        if not m:valid=y>=(5 if fixed else 2)*H
        elif y>=2*H:valid=True
        else:
            valid=False
            for a,h in ([(9,9),(18,18),(16,36)] if fixed else [(10,10)]):
                if not 20*x<=H*h<=20*y:continue
                if 20*f.q<=24*a<=20*f.z or 20*f.z>=24*(a+5):
                    valid=True
        if valid:selected.append(v)
    b.V=selected
    return b

priced={'A1','A2','A3','A4','A8','A9','A11','B2','B5','D9','D10','D11','I2'}
def params24(F,i):
    out=[s for j,s in enumerate(F) if j!=i]
    st=2 if any(s.islower() for s in out) else int(F[i] in priced)
    return F[i].upper(),st,tuple(sorted(s.upper() for s in out))

def minouter(s):
    r=int(s[1:])
    return 12*r//(r+1) if s[0].upper()=='A' else 12

def make(F,P,i,mode='end',z='all'):
    assert len(F)==len(P) and 0<=i<len(F) and mode in ('end','axis','refine','option')
    s,st,exterior=params24(F,i)
    t,r=s[0],int(s[1:])
    assert s!='E8' and r>=2
    if mode=='option' and z=='low' and 'E8' not in F:
        assert F[i].isupper() and ('a9' in F or 'd9' in F)
        b=shortwall('a9' if 'a9' in F else 'd9',t,r)
        b.flag=True
        return b
    out=F[:i]+F[i+1:]
    b=End('E' if t=='X' else t,r,out,P[:i]+P[i+1:],M-P[i])
    b.flag=b.exception
    if mode in ('axis','refine'):
        if mode=='refine' and st==2:
            ell=minouter(next(v for v in out if v.islower()))
            b.V=[v for v in b.V if 24*v[3]>=ell*b.H]
        Y=directions(s,st,exterior,M-sum(P)+P[i])
        b.flag=bool(st)
        init=b.normal if st else b.Y
        init[:]=list(map(max,init,Y))
    return b
