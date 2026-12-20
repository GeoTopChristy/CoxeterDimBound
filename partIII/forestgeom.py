"""Second construction of the common-wall estimates for proper components.
The input program provides an ordered proposal of inequalities for the stored
trees.  All formulas here use our own unit Gram, scaled by a leaf recursion.
No floating point. No import from tower/ridge or the low-dimensional search.
"""
from fractions import Fraction as Q
from itertools import combinations,product
from math import isqrt,lcm
from functools import lru_cache
from collections import Counter,defaultdict
if not __debug__:raise RuntimeError('assertions required')
Z=6*10**18
M=10**9
def root(a,b=1):
    z=isqrt(a//b)
    return z,z+int(z*z*b!=a)
def J(a,b):
    # floor on the 1e-9 scale of sqrt(a)/(sqrt(b)+sqrt(b-a)), rounded out
    assert 0<=a<=b and b>0
    if a==0:return 0
    if a==b:return M
    return M*isqrt(a*Z*Z//b)//(Z+root((b-a)*Z*Z,b)[1])
def angles(d):
    # (2 beta sqrt(d))^2 for ordinary labels, plus a coarse upper tail.
    r,s=root(d*Z*Z); a,b=root(5*d*Z*Z)
    return {3:(r,s),4:root(2*d*Z*Z),5:((r+a)//2,(s+b+1)//2),
            6:root(3*d*Z*Z),7:(18018*r//10000,2*s)}
# 2 cos(pi/7) > 1.8018. The polynomial is increasing here.
assert 18018**3-18018**2*10000-2*18018*10**8+10**12<0
def diagram(name):
    t=name[0]
    n=int(name[1:])
    assert 2<=n<=39 and (t in 'AB' or t=='D' and n>=4 or name in ('E6','E7','X8','F4'))
    p=[None]+[i-1 for i in range(1,n)]
    if t=='D':p[-1]=n-3
    if t in 'EX':p[-1]=2
    d=[1]*n
    if t=='B':d[-1]=2
    if t=='F':d[2:]=[2,2]
    # The rescaled matrix has diagonal d_i and edge -d_child/2.
    E=[(p[i],i)for i in range(1,n)if d[i]==d[p[i]]]
    h=list(map(Q,d))
    for i in range(n-1,0,-1):
        assert h[i]>0
        h[p[i]]-=Q(d[i]**2,4)/h[i]
    assert h[0]>0
    A=[[Q(0)]*n for _ in range(n)]
    for i in range(n):
        A[i][i]=1/h[i]
        if i:
            a=d[i]/(2*h[i])
            for j in range(i):A[i][j]=A[j][i]=a*A[p[i]][j]
            A[i][i]+=a*a*A[p[i]][p[i]]
    k=lcm(*(x.denominator for v in A for x in v))
    C=[[int(x*k)for x in v]for v in A]
    for i in range(n):
        for j in range(n):
            assert C[i][j]>0
            assert 2*d[i]*C[i][j]-(d[i]*C[p[i]][j]if i else 0)-sum(d[m]*C[m][j]for m in range(1,n) if p[m]==i)==2*k*(i==j)
    return d,E,C,k

class Geometry:
    def __init__(self,name):
        self.name=name
        self.d,self.E,C,k=diagram(name)
        self.n=len(C); self.I=range(self.n)
        self.C=C; self.k=k
        self.D=D=[C[i][i]for i in self.I]
        self.W=[angles(d)for d in self.d]
        self.H=4*k*Z*Z
        self.K=[[root(Z*Z*C[i][j]**2,D[i]*D[j])for j in self.I]for i in self.I]
        self.Kup=[[(v*M+Z-1)//Z for _,v in r]for r in self.K]
        self.P=[]
        for i,j in self.E:
            u=self.K[i][j][0]
            assert 2*u>=Z
            self.P.append(M*(Z+u)*(Z+u-root(2*Z*(Z-u))[1])//(4*u*Z))
        self.R=[[[D[i]*C[j][l]-C[j][i]*C[l][i]for l in self.I]for j in self.I] for i in self.I]
        assert all(x>=0 for B in self.R for v in B for x in v)
        self.base=self.baseline()
        self.cover=self.enumerate()
    def ideal(self,status):
        ans=[]
        for i in self.I:
            # At an ideal endpoint s_i/d_i = 1/2 or >= 1/sqrt(2).
            dd=self.D[i]*self.d[i]
            high=(status==1 and dd<2*self.k)or(status==2 and dd<=2*self.k)
            a=M-root(M*M*self.k,dd*(1+high))[1]
            if status:a=max(a,M-root(M*M,2)[1])
            ans.append(a)
        return ans
    def baseline(self):
        bound=J(1,4); H=self.H
        for i in self.I:
            assert self.d[i]*self.D[i]*3>=4*self.k
            for m,(a,b)in self.W[i].items():
                x=self.D[i]*a*a
                if x<=H:
                    if b*b*self.D[i]>H:
                        assert m in (3,4,6)and self.d[i]*self.D[i]*{3:1,4:2,6:3}[m]==4*self.k
                else:bound=min(bound,J(x-H,x))
        # Pure walls with >=2 contacts. If the two half contacts have
        # norm exactly 1, increase either, or take a different pair.
        for i,j in combinations(self.I,2):
            x=self.product(((i,3),(j,3)),0)
            if x<=H:
                assert self.name[0]=='A'and i==0 and j==self.n-1 and x==H
                x=min(self.product(((i,3),(j,4)),0),self.product(((i,4),(j,3)),0))
            assert x>H
            bound=min(bound,J(x-H,x))
        return [min(y,bound)for y in self.ideal(0)]
    def product(self,s,g,t=None,B=None):
        if t is None:t=s
        if B is None:B=self.C
        return sum(B[i][j]*self.W[i][m][g]*self.W[j][l][g]for i,m in s for j,l in t)
    def evaluate(self,s):
        H=self.H
        m,u=[self.product(s,g) for g in (0,1)]
        if m<=H<u:
            assert len(s)==1
            (i,l),=s
            assert l in (3,4,6)and self.d[i]*self.D[i]*{3:1,4:2,6:3}[l]==4*self.k
            m=u=H
        f=[];L=[];R=[];fhi=[]
        for i in self.I:
            lo,hi=[sum(self.C[i][j]*self.W[j][a][g]for j,a in s)**2 for g in (0,1)]
            f.append(self.product(s,0,B=self.R[i]))
            fhi.append(self.product(s,1,B=self.R[i]))
            L.append(lo);R.append(hi)
        return m,u,f,L,R,fhi
    def enumerate(self):
        # At most 4 positive contacts. Both deletions cost at least
        # 1 if four all survive. This does not require a chain.
        H=self.H; D=self.D
        loc=[{j:tuple(m for m,(a,b) in self.W[j].items()if self.R[i][j][j]*a*a<=H*D[i]) for j in self.I}for i in self.I]
        out=defaultdict(list)
        for e,(i,j) in enumerate(self.E):
            labels={k:[l for l in loc[i][k]if l in loc[j][k]]for k in self.I}
            pos=[k for k in self.I if labels[k]]
            for size in range(1,5):
                for T in combinations(pos,size):
                    if size==4 and i not in T and j not in T:continue
                    low=tuple((k,3)for k in T)
                    if any(self.product(low,0,B=self.R[h])>H*D[h]for h in (i,j)):continue
                    for m in product(*(labels[k]for k in T)):
                        s=tuple(zip(T,m))
                        a=self.product(s,0,B=self.R[i])-H*D[i]
                        b=self.product(s,0,B=self.R[j])-H*D[j]
                        if max(a,b)<=0 and min(a,b)<0:out[s].append(e)
        return {s:(self.evaluate(s),ids)for s,ids in out.items()}
    def direction(self,i,x,y,L,R,ideal):
        # H*h in [x,y], H*D_i*b_i^2 in [L,R].
        a=x*self.D[i];b=y*self.D[i]
        vals=[]
        if a<R:vals.append(J(a,R))
        if a<=R and b>=L:vals.append(ideal[i])
        if b>L:
            vals.extend([J(L,b),M-root(y*M*M,self.H)[1]+root(L*M*M,self.D[i]*self.H)[0]])
        return max(0,min(vals))
    def necessary(self,facts,edges,q,z,one,status,ell):
        # q,z in units of 1/24. 'one' is guaranteed only for a
        # single nonzero exterior projection.
        m,u,F,L,R,fh=facts
        H=self.H;D=self.D;Q=H//24;assert Q*24==H
        x=m-H+Q*q
        if q:
            if one and u<H:return
            x=max(x,Q*(q if one else 6))
            if status==2:
                x=max(x,Q*ell)
                if z<ell:x=max(x,H//2)
        elif status:x=max(x,H//2)
        y=u-H+Q*z
        if y<=0 or y<x or status==2 and (not q or z<ell)and 2*y<=H:return
        assert x>0
        caps={}
        for e in edges:
            i,j=self.E[e]
            a,b=(F[k]+D[k]*q*Q for k in (i,j))
            if a>H*D[i] or b>H*D[j] or (a==H*D[i] and b==H*D[j]):continue
            if min(R[i]//D[i],R[j]//D[j])<x:continue
            if R[i]<=x*D[i]and R[j]<=x*D[j]:continue
            caps[e]=min(-(-R[i]//D[i]),-(-R[j]//D[j]))
        if not caps:return
        y=min(y,max(caps.values()))
        assert y>=x
        I=self.ideal(status)
        Y=[self.direction(i,x,y,L[i],R[i],I)for i in self.I]
        A={}
        for e in caps:
            i,j=self.E[e]
            def val(k):
                r=D[k]*(H-q*Q)-F[k]
                assert r>=0
                if not r:return I[k]
                a=x*D[k]
                y0=J(a,a+r)
                if fh[k]>=D[k]*(H-z*Q):y0=min(y0,I[k])
                return max(y0,Y[k])
            v,w=val(i),val(j)
            A[e]=max((v+w)//2,(Z+self.K[i][j][0])*max(v,w)//(2*Z))
        return x,y,Y,A
def probe(G,b,status,boxes,ell=0,omit=None):
    assert G.E==b.E and G.n==b.r
    for i,j in product(G.I,repeat=2):
        assert b.K[i][j]>=G.Kup[i][j]
        assert G.C[i][j]*b.k==b.C[i][j]*G.k and b.a[i]==G.d[i]
    assert all(x<=y for x,y in zip(b.P,G.P,strict=True))
    bykey=defaultdict(list)
    for idx,(s,mixed,x,y,Y,T)in enumerate(b.V):
        key=(s,b.out[id(T)])
        assert bool(mixed)==bool(key[1])
        bykey[key].append(idx)
    chosen=set()
    cases=0;active=0
    for s,(facts,edges)in G.cover.items():
        for q,z,one in boxes:
            if G.name=='X8'and s==((6,3),) and q==z==6:continue
            answer=G.necessary(facts,edges,q,z,one,status,ell)
            if answer is None:continue
            x,y,Y,T=answer
            if omit is not None and omit(s,q,z,x,y):continue
            cases+=len(T)
            if all(b.P[e]<=v for e,v in T.items()):continue
            active+=1
            def ok(idx):
                _,_,l,h,W,B=b.V[idx]
                if not (l*G.H<=x*b.H and y*b.H<=h*G.H):return 1
                if not all(v<=w for v,w in zip(W,Y,strict=True)):return 2
                if not all(B.get(e,b.P[e])<=v for e,v in T.items()):return 3
                return 0
            J=bykey[s,q]
            key=next((j for j in J if not ok(j)),None)
            if key is None:
                print('FAIL',G.name,status,s,q,z,one,ell,'issues',[ok(j)for j in J],flush=True)
                for j in J[:3]:
                    _,_,l,h,W,B=b.V[j]
                    print('interval',l*G.H<=x*b.H,y*b.H<=h*G.H,'directions',[(i,v,Y[i])for i,v in enumerate(W)if v>Y[i]][:3],'edges',[(e,B.get(e,b.P[e]),v)for e,v in T.items()if B.get(e,b.P[e])>v][:4],flush=True)
                raise AssertionError((s,T,b.P))
            chosen.add(key)
    return chosen,cases,active
towerboxes=[(0,0,False),(6,6,True),(8,8,True),(9,12,True),(12,16,False),(16,20,False),(20,24,False)]

def walk(G,b,chosen,normal,target,tree,initial,extra,ext=True):
    # Read the split order, row priorities and proposed inequalities as hints.
    # Prove the lower bound at every leaf using the rescaled unit directions.
    assert type(target)==int and 0<target<=M
    Y0=b.normal if normal else b.Y
    assert len(Y0)==G.n and all(x<=y for x,y in zip(Y0,initial,strict=True)),(G.name,Y0,initial)
    h=b.H
    records=b.V
    start=[i for i,(_,m,_,u,_,_)in enumerate(records)if (ext or not m)and (not normal or m or 2*u>=h)]
    stats=Counter()
    def incompatible(i,j):
        # The unknown exterior scalar product is in [0,1] when both
        # are mixed. Test all angles and retain parallel / divergent.
        s,m,x,y,_,_=records[i]
        t,q,l,u,_,_=records[j]
        lower=(isqrt(x*l)-h*int(bool(m and q)))*G.H-h*G.product(s,1,t)
        upper=root(y*u)[1]*G.H-h*G.product(s,0,t)
        H=h*G.H
        if upper<0:return True
        if lower<=0 or upper>=H:return False
        for a,d in angles(1).values():
            if 2*upper*Z>=a*H and 2*lower*Z<=d*H:return False
        return True
    def allowed(i,j):
        key=(i,j)
        if key not in extra:
            yes=b.ok(i,j)
            if not yes and i in chosen and j in chosen:
                assert incompatible(i,j),(G.name,i,j)
                stats['conflicts']+=1
            extra[key]=yes
        return extra[key]
    stack=[(start,Y0,b.P,tree)]
    while stack:
        pool,Y,T,node=stack.pop()
        assert type(node)==list and node
        if node[0] is None:
            assert len(node)==3 and pool
            i,*rest=pool
            S=records[i]
            U=list(T)
            for e,w in S[-1].items():U[e]=min(U[e],w)
            more=[j for j in rest if allowed(i,j)]
            stack.append((rest,Y,T,node[2]))
            stack.append((more,list(map(max,Y,S[-2])),U,node[1]))
            stats['splits']+=1
            continue
        stats['leaves']+=1
        U=list(T)
        for i in pool:
            for e,w in records[i][-1].items():
                if w<U[e]:U[e]=w
        linear=[(i,i,Y[i])for i in G.I if Y[i]>0]
        linear.extend((i,j,w)for (i,j),w in zip(G.E,U,strict=True)if 2*w>Y[i]+Y[j])
        # For 2 M^2 x_T . (sum z_i u_i)/(2 M), aggregate rows;
        # the squared cost uses a 6e18 denominator instead of 1e9.
        z=Counter()
        height=0
        for idx,v in node:
            assert type(idx)==type(v)==int and 0<=idx<len(linear) and v>=0
            i,j,w=linear[idx]
            z[i]+=v;z[j]+=v
            height+=v*w
        diag=sum(x*x for x in z.values())
        cov=sum(2*z[i]*z[j]*G.K[i][j][1]for i,j in combinations(z,2))
        assert (8*height-diag-4*target*M)*Z>=cov,(G.name,normal,target)
    assert stats['splits']+1==stats['leaves']
    return stats

