"""Rebuild the augmented B,D tree inequalities in physical coordinates."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
from itertools import combinations,product
from collections import Counter
from wallscan import labels,gram,Z as W
import fan
if not __debug__:raise RuntimeError('Keep assertions enabled.')
Z=10**21
class Bound:
    __slots__=('l','h')
    def __init__(self,x,y=None):
        if y is not None:self.l=x;self.h=y
        elif type(x)==int:self.l=self.h=x*Z
        else:
            assert type(x)==Q,type(x)
            self.l=x*Z//1;self.h=-(-x*Z//1)
        assert self.l<=self.h
    def __neg__(self):return Bound(-self.h,-self.l)
    def __add__(self,x):
        x=iv(x)
        return Bound(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __sub__(self,x):return self+-iv(x)
    def __rsub__(self,x):return iv(x)+-self
    def __mul__(self,x):
        x=iv(x)
        p=self.l*x.l,self.l*x.h,self.h*x.l,self.h*x.h
        return Bound(min(p)//Z,-(-max(p)//Z))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=iv(x);assert x.l>0
        return self*Bound(Z**2//x.h,-(-Z**2//x.l))
    def __rtruediv__(self,x):return iv(x)/self
    def sqrt(self):
        assert self.l>=0
        return Bound(isqrt(self.l*Z),isqrt(self.h*Z)+1)
def iv(x):return x if type(x)==Bound else Bound(x)
def sq(x):return iv(x).sqrt()
def line(a,b=0):
    return tuple((k,iv(v).h)for k,v in a.items()if k),iv(b).l
def dot(x,y):return sum(u*v for u,v in zip(x,y,strict=True))
def mix(x,y,r):return [a-r*b for a,b in zip(x,y,strict=True)]
def linear(P,d):return [sum(v*P[j][k]for j,v in d.items())for k in range(len(P[1]))]
def reciproot(x):return sq(Q(1,x))
class Frame:
    def __init__(self,t,n):
        self.t=t;self.n=n
        self.f=f=fan.Fan(t,n)
        self.A,self.l,edges=gram(t,n)
        R=f.R;self.I=R
        self.D=D={i:self.A[i][i]for i in R}
        self.d2={i:Q(2*D[i],self.l[i])for i in R}
        self.d={i:sq(self.d2[i]) for i in R}
        self.y={i:reciproot(2*D[i])for i in R}
        T={j:[int(i<=j)for i in R]for j in R}
        if t=='D':T[n-1][-1]=-1
        assert set(edges)==set(f.edges)
        assert all(self.A[i][j]==dot(T[i],T[j])for i in R for j in R)
        self.T=T
        self.stats=C=Counter()
        self.cut={};self.comp={};self.co={};self.wall={};self.terms={};self.options={}
        self.plans={};self.paircache={};self.nextcache={}
        # Normalize the chamber constraints by solving in the T basis.
        self.chamber=[]
        for j in R:
            if t=='B'and j==n:a={j:1,j-1:-1}
            elif t=='D'and j>=n-1:a={j:1,n-2:-1}
            elif t=='D'and j==n-2:a={j:4,j-1:-2,n-1:-1,n:-1}
            else:a={j:2,j+1:-1,j-1:-1}
            v=linear(T,{k:u for k,u in a.items()if k})
            w=[int(i==j)-int(i==j+1)for i in R]
            if t=='D' and j==n:w[-2]=1
            assert v[j-1]>0 and v==[v[j-1]*x for x in w]
            self.chamber.append(line(a))
        for s in f.W:
            alpha={}
            for j,m in s:
                x,y=labels[m]
                alpha[j]=Bound(Q(x,2*W)*Z//1,-(-Q(y,2*W)*Z//1))*2/sq(self.l[j])
            v=linear(T,alpha)
            a=sq(dot(v,v)/2-1)
            assert a.l>0
            b={i:dot(T[i],v)*self.y[i]for i in R}
            self.co[s]=alpha
            self.wall[s]=a,b
            self.terms[s]=[line({j:-v for j,v in alpha.items()},-2*a)]
            self.options[s]=[]
            self.cut[s]=list(self.cusps(s))
            assert self.cut[s]==list(fan.radii(f,s))
            for i,H,U in self.cut[s]:
                self.terms[s].extend(self.cap(i,H,{j:w})for j,w in U.items())
                C['tangent walls']+=1
                C['individual shifts']+=len(U)
        for s in f.W:
            for i,H,U in self.cut[s]:
                opts=self.plan(s,i,H,U)
                if opts is None:continue
                if len(opts)==1:self.terms[s].extend(opts[0][1])
                else:
                    C['unions']+=1
                    C['choices']+=len(opts)
                    assert all(tag is None or tag in f.W for tag,_ in opts)
                    self.options[s].append(opts)
    def proj(self,i):
        if i not in self.comp:
            P={j:mix(self.T[j],self.T[i],Q(self.A[i][j],self.D[i]))for j in self.I}
            self.comp[i]={j:{k:dot(P[j],P[k])for k in self.I}for j in self.I}
        return self.comp[i]
    def cusps(self,s):
        if any(m not in (3,4,6,90)for j,m in s):return
        u={j:Q({3:1,4:2,6:3,90:4}[m],self.l[j])for j,m in s}
        a=next(iter(u.values()))
        w={j:Q(isqrt((v/a).numerator),isqrt((v/a).denominator))for j,v in u.items()}
        if any(w[j]**2*a!=u[j]for j in u):return
        L=linear(self.T,w)
        # a is the square factor of the vector of coefficients.
        A=a*dot(L,L)/2-1
        assert A>0
        for i in self.I:
            if a*dot(L,self.T[i])**2!=2*A*self.D[i]:continue
            H,U=self.displacement(i,a,w,A)
            yield i,H,U
    def displacement(self,i,q,w,A):
        P=self.proj(i)
        R={j:sum(v*P[j][k]for k,v in w.items())for j in self.I if j!=i}
        assert all(a>=0 for a in R.values())
        assert q*sum(v*R.get(k,0)for k,v in w.items())==2
        U={j:A/(q*x*x) for j,x in R.items()if x}
        H=max([A]+[v*self.l[j]for j,v in U.items()])
        assert H>=self.d2[i]/4
        return H,U
    def completes(self,i,U):
        P=self.proj(i)
        J=[j for j in self.I if j!=i and j not in U]
        assert all(P[j][k]==0 for j in U for k in J)
        if not J:return []
        if any(not P[j][k]for j,k in combinations(J,2)):return None
        # All single contacts, and every pair of half contacts. For a
        # pair unequal lambda values could introduce an irrational cross term.
        L=[]
        for j in J:
            c=2*P[j][j]/self.l[j]
            assert c>=1 and (len(J)==1 or c>=Q(4,3))
            for m,p in ((3,1),(4,2),(6,3),(90,4)):
                if c*p==4:L.append((((j,m),),Q(p,self.l[j]),{j:Q(1)}))
        for j,k in combinations(J,2):
            v=Q(self.l[j],self.l[k])
            g=Q(isqrt(v.numerator),isqrt(v.denominator))
            if g*g!=v:
                assert P[j][k]>0
                continue
            u=Q(1,self.l[j])
            if u*(P[j][j]+2*g*P[j][k]+g*g*P[k][k])==2:
                L.append((((j,3),(k,3)),u,{j:Q(1),k:g}))
        assert L
        out=[]
        for tag,u,v in L:
            a=u*dot(linear(self.T,v),self.T[i])**2/(2*self.D[i])
            assert a>0
            H,B=self.displacement(i,u,v,a)
            assert list(B)==J
            out.append((tag,a,H,B))
        assert out==fan.endings(self.f,i,U)
        self.stats['connected remainders']+=1
        self.stats['completions']+=len(L)
        return out
    def scale(self,i,H):
        assert H>=self.d2[i]/4
        return line({i:self.y[i]},1-reciproot(4*H))
    def cap(self,i,H,B,other=None,loose=False):
        P=self.proj(i)
        assert H>=self.d2[i]/4 and B
        assert all(P[j][k]==0 for j,k in combinations(B,2))
        L=2*sum(z*P[j][j]for j,z in B.items())
        w={j:sq(z)for j,z in B.items()}
        v=sum(x*Q(self.A[i][j],self.D[i])for j,x in w.items())
        if loose:
            a=4*sq(H).h;b=self.d[i].h
        else:
            if other is None:
                gap=L-1-2*sq(2*self.D[i])*v
                inv=1/self.d[i]
            else:
                t,f=self.wall[other]
                inv=t-f[i]
                assert inv.l>0
                c=sum(x*sum(P[j][k]*y for k,y in self.co[other].items())for j,x in w.items())
                gap=L-1+2*(t-c)/inv
            top=sq(min(4*H,Q(max(-gap.l,gap.h),Z)))
            bound=2*sq(min(z*self.l[j]for j,z in B.items())).h
            if gap.h<0:bound=0
            if gap.l>0:bound=min(bound,(gap*inv).h)
            a=max(bound,2*top.h)
            length=min(top.h,self.d[i].h)
            b=max(bound,2*length-length**2//self.d[i].h)
        assert a>=b
        slope=Q(self.d[i].l*(a-b),Z**2)
        x={j:2*y for j,y in w.items()}
        x[i]=(L+slope-1)*self.y[i]-2*v
        return line(x,1+L-Q(a,Z)+slope)
    def plan(self,s,i,H,U):
        P=self.proj(i);d=self.d2[i]
        opt=self.completes(i,U)
        if opt is None:
            if self.t!='D' or i!=self.n-2 or len(U)!=1 or min(U)<=i:return
            self.stats['fork cases']+=1
            j=next(k for k in (i+1,i+2)if k not in U)
            assert H==d/4 and 2*P[j][j]/self.l[j]==1
            for k in range(1,i):
                assert 2*P[k][k]/self.l[k]==Q(2*k*(i-k),i)
                for a,b in product([1,2,3],repeat=2):
                    assert 2*P[k][k]*a/self.l[k]+b!=4
            (tag,a,G,V),=self.completes(i,{**U,j:0})
            assert tag==((1,3),(i-1,3)) and G==H==a
            return [(u,[self.cap(i,H,{**Y,k:v*factor},loose=u is None)
                        for k,v in V.items() for Y in ({},U)])for u,factor in ((tag,1),(None,4))]
        if not opt:return [(None,[self.scale(i,H)])]
        if d<4 or d!=2*i or i>self.n-2:return
        def pick(D):return sorted(D,key=lambda j:-D[j]*P[j][j])[:3]+[None]
        result=[]
        for tag,a,G,V in opt:
            # gamma=0 or gamma>=1/2. The old multiplier uses a
            # slightly rounded-down value. Recompute the lower endpoint.
            for known in (True,False):
                y=Q(1) if known else (1+Q(sq(d/(4*a)).l,Z))**2
                rows=[self.scale(i,min(H,G*y))]
                for k,j in product(pick(U),pick(V)):
                    if j is None and (k is None or not known):continue
                    D={}
                    if k is not None:D[k]=U[k]
                    if j is not None:D[j]=y*V[j]
                    rows.append(self.cap(i,min(H,G)if known else H,D,loose=not known))
                result.append((tag if known else None,rows))
        return result
    def extra(self,s):
        R=[]
        for i in self.I:
            if self.f.cut[s][i]!=2:continue
            a=Q(self.wall[s][0].l,Z)**2
            d=self.d2[i]
            if i==1:R.append(self.scale(i,max(d/4,a)))
            if i in (2,3,4)and s==((i,3),(i+1,4)):
                U={j:0 for j in self.I if j>i}
                a=max(d/4,a)
                opts=self.completes(i,U)
                holds=[min(d,a)]
                for t,w,G,V in opts:
                    assert t in self.f.W
                    if self.f.compatible(s,t):holds.append(G)
                R.append(self.scale(i,min(holds)))
        assert len(R)==len(fan.extra_scale(self.f,s))
        return R
    def pairs(self,s,t,u):
        key=s,t,u
        if key in self.paircache:return self.paircache[key]
        R=[]
        for i,H,B in self.cut[s]:
            if t is None:
                positions=[(H,{j:z})for j,z in B.items()]
            else:
                assert all(set(B).isdisjoint(D)for a,G,D in self.cut[t]if a==i)
                positions=[(min(H,G),{j:x,k:y})for a,G,C in self.cut[t]if a==i for j,x in B.items()for k,y in C.items()]
            for Y,D in positions:
                # Use original inclusion solely for the row index.
                if u is None or fan.paircaps(self.f,i,Y,D,u) is not None:
                    R.append(self.cap(i,Y,D,other=u))
        self.paircache[key]=R
        self.stats['joint rows']+=len(R)
        return R
    def combine(self,F):
        R=[]
        for s,t in combinations(F,2):
            R.extend(self.pairs(s,None,t))
            R.extend(self.pairs(t,None,s))
            r=self.pairs(s,t,None)
            if r:
                R+=r
                for u in F:
                    if u not in (s,t):R+=self.pairs(s,t,u)
        return R
    def second(self,s,u=None):
        key=s,u
        if key in self.nextcache:return self.nextcache[key]
        f=self.f
        out=[]
        # Original masks choose a subset and an order of rows.  The
        # rational bounds used below are rebuilt from wall coefficients.
        a,b=self.wall[s]
        for (i,j),(ot,od,ol,ok,on,op,orr) in fan.moves(f,s).items():
            if u is None:oy,oz=op,orr
            else:
                oa,ob=fan.getwall(f,u)
                oy=(oa-ot*ob[i])/od
                oz=(ob[j]-ol*ob[i]+oa*ot*(ol-ok))/on
            if min(oy.l,oz.l)<=0 or (oy.l<=oz.h and oz.l<=oy.h):continue
            assert b[i].l>a.h and a.l>b[j].h
            t=a/b[i];delta=sq(1-t*t)
            k=self.A[i][j]*2*self.y[i]*self.y[j]
            # L-K=(b_j/b_i-K)/(1-t^2).
            e=(b[j]/b[i]-k)/(1-t*t)
            L=k+e
            norm=sq(1-k*k+e*e*(1-t*t))
            h0=t/(delta*self.d[i])
            z0=L/(norm*self.d[i])
            if u is None:h,z=h0,z0
            else:
                g,x=self.wall[u]
                h=(g-t*x[i])/delta
                z=(x[j]-k*x[i]+e*(g*t-x[i]))/norm
            assert min(h.l,z.l)>0
            if oy.l>oz.h:
                assert h.l>z.h and h0.l>z0.h
                v=z/h
                c=min(1/(self.d[j]*norm),h0-z0,h-z,key=lambda x:x.h)
                top=max(sq(1-v*v).h,(1-v+v*c).h)
                self.stats['next below']+=1
            else:
                assert z.l>h.h
                v=h/z
                top=sq(1-v*v).h
                self.stats['next above']+=1
            # Compare mu - v Y using y_i=X_i/sqrt(2*D_i).
            w=v/norm
            out.append(line({i:self.y[i]*(t/delta-L*w),j:self.y[j]*w},1/delta-w*t*e-Q(top,Z)))
        self.nextcache[key]=out
        return out
    def strong(self,F):
        out=[]
        for s in F:
            out.extend(self.extra(s))
            out.extend(self.second(s))
            for u in F:
                if u!=s:out.extend(self.second(s,u))
        return out

