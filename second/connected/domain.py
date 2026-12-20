"""Independent enumeration from finite vertex roots. No external packages."""
import json
from math import isqrt
from itertools import product, combinations, chain
from pathlib import Path
from fractions import Fraction as Q
from functools import cache
from collections import Counter
assertions=False
assert (assertions:=True)
if not assertions: raise RuntimeError('Run without -O')
HOME=Path(__file__).resolve().parent
SOURCE=HOME.parents[1]/'partIII'
def strict_json(pairs):
    d=dict(pairs)
    assert len(d)==len(pairs)
    return d
def cert(stem):
    return json.loads((SOURCE/(stem+'.json')).read_bytes(),object_pairs_hook=strict_json)
def same(stem,rows):
    old=(SOURCE/(stem+'.tsv')).read_text().splitlines()[1:]
    rows=list(rows)
    assert len(rows)==len(set(rows)) and old==rows,(stem,set(old)^set(rows))
# Endpoints are multiples of 2**-132. A pair may enclose an entire range.
bits=132
S=1<<bits
class I:
    __slots__=('l','u')
    def __init__(self,l,u): self.l,self.u=l,u; assert l<=u
    def __repr__(self):return f'[{self.l/S:.14g},{self.u/S:.14g}]'
    def __neg__(self):return I(-self.u,-self.l)
    def __add__(self,b):
        if isinstance(b,(int,Q)): b=iv(b)
        if type(b)!=I:return NotImplemented
        return I(self.l+b.l,self.u+b.u)
    __radd__=__add__
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self)
    def __mul__(self,b):
        if type(b)==int:
            return I(self.l*b,self.u*b) if b>=0 else I(self.u*b,self.l*b)
        if type(b)==Q:b=iv(b)
        if type(b)!=I:return NotImplemented
        p=(self.l*b.l,self.u*b.u,self.l*b.u,self.u*b.l)
        return I(min(p)>>bits,-((-max(p))>>bits))
    __rmul__=__mul__
    def __truediv__(self,b):
        b=iv(b); assert b.l>0
        return self*I(S*S//b.u,-(-S*S//b.l))
    def __rtruediv__(self,b):return iv(b)/self
    def __pow__(self,n):
        assert n==2
        a,b=sorted((self.l*self.l,self.u*self.u))
        return I(0 if self.l<=0<=self.u else a>>bits,-(-b>>bits))
    def low(self):return Q(self.l,S)
    def high(self):return Q(self.u,S)
def iv(z):
    if type(z)==I:return z
    assert type(z) in (int,Q), z
    return I(z*S//1,-(-z*S//1))
def sqrt(z):
    z=iv(z)
    assert z.l>=0,z
    l=isqrt(z.l*S); h=isqrt(z.u*S)
    return I(l,h+(h*h!=z.u*S))
def inf(*items):return I(min(iv(a).l for a in items),min(iv(a).u for a in items))
def sup(*items):return -inf(*(-x for x in items))
def absmax(v):return iv(v).high() if v.l>=-v.u else -v.low()
def overlaps(a,b):return iv(a).l<=iv(b).u and iv(b).l<=iv(a).u
def isolate(f,a,b):
    a=iv(a).l;b=iv(b).u
    assert f(Q(a,S))<0<f(Q(b,S))
    while b-a>1:
        c=(a+b)//2
        if f(Q(c,S))>0:b=c
        else:a=c
    return I(a,b)
double={3:iv(1),4:sqrt(2),5:(sqrt(5)+1)/2,6:sqrt(3),7:isolate(lambda x:x**3-x**2-2*x+1,Q(9,5),Q(181,100)),8:sqrt(2+sqrt(2)),9:I(iv(Q(939,500)).l,2*S),'p':iv(2)}
assert Q(939,500)**3-3*Q(939,500)-1<0
exact={3:1,4:2,6:3,'p':4}
def key(labels):
    return '.'.join(str(i)+(f'/{m}' if m!=3 else '') for i,m in labels)
def dot(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def J(t2):
    assert t2.l>=0 and t2.u<=S,t2
    return sqrt(t2)/(1+sqrt(1-t2))
def conv(a,b,M):
    return sum(x*y*M[i][j] for i,x in a.items() for j,y in b.items())
# For diagonal tests square the radical analytically, including cross terms
# whenever their product square is rational and has a rational square root.
def cost(labels,L,A,P):
    vals=[]
    for (i,m),(j,r) in combinations(labels,2):
        if not P[i][j]:continue
        t=A[i,m]*A[j,r]
        if m in exact and r in exact:
            u=exact[m]*L[i]*exact[r]*L[j]
            w=Q(isqrt(u.numerator),isqrt(u.denominator))
            if w*w==u:t=w
        vals.append(2*P[i][j]*t)
    for i,m in labels:
        if P[i][i]:
            vals.append(P[i][i]*(exact[m]*L[i] if m in exact else A[i,m]**2))
    return sum(vals)/Q(2)
def decide(c):
    if type(c)!=I:return -1 if c<1 else 1 if c>1 else 0
    if c.l>S:return 1
    if c.u<S:return -1
    if c.l==c.u==S:return 0
    return None
class Vertex:
    def __init__(self,t,n,report):
        self.t,self.n,self.report=t,n,report
        self.id=t+str(n)
        self.D=t=='D'
        R=self.R=range(1,n+1)
        # physical directions, and simple roots scaled to squared norm 2 (B_n last, 1)
        T=self.T={i:tuple(int(j<=i) for j in R) for i in R}
        e=self.e={i:tuple(int(j==i)-int(j==i+1) for j in R) for i in R}
        if self.D:
            T[n-1]=(1,)*(n-1)+(-1,)
            e[n]=(0,)*(n-2)+(1,1)
        M=self.M={i:{j:dot(T[i],T[j])for j in R}for i in R}
        assert all(dot(e[i],T[j])==0 for i in R for j in R if i!=j)
        L=self.L={i:Q(dot(e[i],e[i]),2*dot(T[i],e[i])**2)for i in R}
        self.y={i:1/sqrt(2*M[i][i]) for i in R}
        self.d={i:sqrt(2*L[i]*M[i][i])for i in R}
        P=self.P={i:{j:{k:M[j][k]-Q(M[i][j]*M[i][k],M[i][i])for k in R}for j in R}for i in R}
        assert all(min(v.values())>=0 for a in P.values() for v in a.values())
        self.alpha={(i,m):sqrt(L[i])*v for i in R for m,v in double.items()}
        self.edges=[(i,j)for i,j in combinations(R,2) if dot(e[i],e[j])==-1 and dot(e[i],e[i])==dot(e[j],e[j])==2]
        self.K={(i,j):M[i][j]/sqrt(M[i][i]*M[j][j])for i,j in self.edges}
        self.fallback={ij:(1+k)*(1+k-sqrt(2-2*k))/(4*k) for ij,k in self.K.items()}
        self.label={};self.angles={};self.A={};self.B={};self.sign={};self.floor={};self.discount={};self.test=[]
        self.scan()
        self.ok={k:set()for k in self.label}
        for a,b in combinations(self.label,2):
            reason=self.conflict(a,b)
            report('compat',self.id,a,b,reason or 'allow')
            if reason is None:self.ok[a].add(b);self.ok[b].add(a)
    def conflict(self,a,b):
        for i in self.R:
            s,t=self.sign[a][i],self.sign[b][i]
            if s is None or t is None or max(s,t)>0:continue
            if min(s,t)<0:return 'finite'+str(i)
            if any(self.P[i][j][k] for j in self.angles[a]for k in self.angles[b]):return 'factor'+str(i)
        twice=2*self.A[a]*self.A[b]-conv(self.angles[a],self.angles[b],self.M)
        if twice.u<2*S and not any(overlaps(twice,v)for v in (0,*double.values())):
            return f'contact {twice.l}:{twice.u}'
    def scan(self):
        # Enumerate admissible supports by a fully tested graph of pairwise
        # projections. Any forbidden pair forbids all supersets by positivity.
        for edge,k in self.K.items():
            i,j=edge
            def fit(labels):
                return tuple(cost(labels,self.L,self.alpha,self.P[h])for h in edge)
            def allowed(v):
                return all(decide(x)!=1 for x in v) and any(decide(x)!=0 for x in v)
            options={h:[m for m in double if allowed(fit([(h,m)]))]for h in self.R}
            points=[h for h in self.R if options[h]]
            graph={ij for ij in combinations(points,2)if allowed(fit([(h,3)for h in ij]))}
            cnt=Counter()
            for size in range(1,5):
                for subset in combinations(points,size):
                    if not graph.issuperset(combinations(subset,2)):continue
                    if not allowed(fit([(h,3)for h in subset])):continue
                    for ms in product(*(options[h]for h in subset)):
                        labels=tuple(zip(subset,ms)); c=fit(labels)
                        if not allowed(c):continue
                        a2=iv(cost(labels,self.L,self.alpha,self.M))-1
                        if a2.u<=0:continue
                        assert a2.l>0,labels
                        F=[]
                        for h,z in zip(edge,c):
                            sig=decide(z)
                            # m>=9 is right-open. Use exact supremum m=parallel.
                            if sig is None and 9 in ms:
                                limit=tuple((r,'p' if m==9 else m) for r,m in labels)
                                u=cost(limit,self.L,self.alpha,self.P[h])
                                if decide(u) in (-1,0) and any(r!=h and m==9 for r,m in labels):sig=-1
                            ends=[]
                            if sig!=0:
                                ratio=a2.low()/(a2.low()+1-iv(z).low())
                                ends.append(J(iv(ratio)))
                            if sig!=-1:ends.append(1-1/self.d[h])
                            F.append(inf(*ends))
                        bound=sup(sum(F),(1+k)*sup(*F))/2
                        name=key(labels);cnt[size]+=1
                        if bound.l<self.fallback[edge].u:
                            assert 9 not in ms,(self.id,edge,name,bound)
                            self.label[name]=labels
                            self.discount.setdefault(name,{})[edge]=bound
                        self.test.append((edge,name,F))
                        self.report('candidate',self.id,edge,name,bound.l,self.fallback[edge].u,'list' if edge in self.discount.get(name,{}) else 'covered')
            self.report('edge',self.id,edge,cnt)
        for name,s in self.label.items():
            alpha=self.angles[name]={j:self.alpha[j,m] for j,m in s}
            a=self.A[name]=sqrt(cost(s,self.L,self.alpha,self.M)-1)
            self.B[name]={};self.sign[name]={};self.floor[name]={}
            for i in self.R:
                b=self.B[name][i]=sum(x*self.M[j][i]for j,x in alpha.items())*self.y[i]
                z=cost(s,self.L,self.alpha,self.P[i])
                sig=self.sign[name][i]=decide(z)
                assert sig is not None,(name,i,z)
                if sig<0:f=J((a/b)**2)
                elif sig==0:f=1-1/self.d[i]
                else:f=inf(J((b/a)**2),1-a+b)
                self.floor[name][i]=f
            # Retain a redundant allowance at a double-ideal pair for
            # compatibility with row numbering. Exact radical reduction
            # proves both costs are 1, hence this is not a triangle with
            # a finite neighbour. This can only weaken an inequality.
            for edge in self.edges:
                i,j=edge
                if self.sign[name][i]==self.sign[name][j]==0:
                    assert name=='1/4.3' and edge==(1,2)
                    a,b=self.floor[name][i],self.floor[name][j]
                    self.discount[name][edge]=sup(a+b,(1+self.K[edge])*sup(a,b))/2
                    self.report('redundant',self.id,edge,name)
if __name__=='__main__':
    for n in range(22,26):
        for t in 'BD':
            v=Vertex(t,n,lambda *a:None)
            order=cert('fan'+v.id)['order']
            print(v.id,len(v.label),len(v.test),set(v.label)^set(order),sum(len(x)for x in v.ok.values())//2,flush=True)
