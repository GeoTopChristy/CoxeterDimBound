"""Finite maximum, pi/2 and pi/3 only. Exact lower certificates for ADE forests.
Run without -O, from the directory containing this script.
"""
from math import isqrt
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from collections import defaultdict, Counter
if not __debug__:raise RuntimeError('Assertions required')
M=10**8
def rt(a):
    assert a>=0
    return isqrt((a*M*M)//1)
def J(a): # input is the square of the argument
    assert 0<=a<=1
    return rt(a)*M//(M+rt(1-a)+1)
def pair(k):
    assert k>=Q(1,4) and k<1
    l=rt(k)
    return (M+l)*(M+l-rt(2-2*Q(l,M))-1)//(4*(l+1))

indices=[(r,t) for r in range(1,25) for t in 'ADE'
         if t=='A' or t=='D' and r>=4 or t=='E' and 6<=r<=8]
@lru_cache(None)
def graph(T):
    r,t=T
    p=list(range(r-1))
    if t=='D':p[-1]=r-3
    if t=='E':p[-1]=2
    C=[[Q(1)]]
    for j in p:
        assert C[j][j]<4
        f=4/(4-C[j][j])
        d=[v/2 for v in C[j]]
        C=[[a+f*d[k]*d[l] for l,a in enumerate(row)]+[f*d[k]] for k,row in enumerate(C)]+[[f*v for v in d]+[f]]
    E=[(i,j) for j,i in enumerate(p,1)]
    N=[[] for _ in C]
    for i,j in E:N[i].append(j);N[j].append(i)
    for i in range(r):
        for j in range(r):
            assert 2*C[i][j]-sum(C[k][j]for k in N[i])==2*(i==j)
    return C,E,N
costs={T:sorted({row[i]/4 for i,row in enumerate(graph(T)[0]) if row[i]<4}) for T in indices}
# q -> least possible largest single summand, with total available rank m
def extra(m):
    L={Q(0):Q(0)}
    for T in indices:
        if T[0]>m:break
        for q in costs[T]:
            for u,b in totals[m-T[0]].items():
                if q+u<1:L[q+u]=min(L.get(q+u,1),max(q,b))
    return L
totals=[{Q(0):Q(0)}]
for m in range(1,25):totals.append(extra(m))
@lru_cache(None)
def given(out):
    R={Q(0):Q(0)}
    for T in out:
        for u,b in list(R.items()):
            for q in costs[T]:
                if q+u<1:R[q+u]=min(R.get(q+u,1),max(q,b))
    return R

class Block:
    def __init__(self,T):
        self.T=T
        self.r=r=T[0]
        C,E,N=graph(T)
        self.E=E
        I=range(r)
        D=[C[i][i]for i in I]
        B=[[C[i][j]**2/(D[i]*D[j]) for j in I]for i in I]
        self.K=[[rt(z)+1 for z in row]for row in B] # upper
        for i,j in E:assert 4*B[i][j]==D[i]*D[j]*(1-B[i][j])**2
        self.P=[pair(B[i][j])for i,j in E]
        def extend(i):
            # Any subset of remaining nodes of Schur cost <= 1 can be used.
            S=[[C[j][k]-C[j][i]*C[k][i]/D[i] for k in I]for j in I]
            assert min(map(min,S))>=0
            def rec(a,q):
                yield a
                for j in range(a[-1]+1 if a else 0,r):
                    if j==i:continue
                    z=q+S[j][j]+2*sum(S[j][k] for k in a)
                    if z<=4:yield from rec(a+(j,),z)
            yield from rec((),Q(0))
        sups={tuple(sorted(a+e)) for i in I for a in extend(i) for e in ((),(i,)) if a or e}
        for i in I:
            if len(N[i])==1:
                sups.update([(i,i),(i,i,N[i][0])])
        G=[M-rt(1/u)-1 for u in D]
        f=[min(g,J(1-1/u),J(Q(1,4)))for g,u in zip(G,D)]
        L=totals[25-r]
        V=[]
        for a in sorted(sups):
            R=[sum(z[i]for i in a)for z in C]
            m=sum(R[i]for i in a)/4
            U=[u*u/(4*d) for u,d in zip(R,D)] # b_i^2
            cap=max(min(U[i],U[j])for i,j in E)
            if m>1:
                for i in I:
                    if U[i]>m-1:f[i]=min(f[i],J((m-1)/U[i]))
            if m-1>cap:continue
            for q,b in (L.items() if len(set(a))==len(a) else [(Q(0),Q(0))]):
                h=m+q-1
                if h<=0 or h>cap or h<b:continue
                edges=[l for l,(i,j) in enumerate(E) if min(U[i],U[j])>=h and max(U[i],U[j])>h]
                if not edges:continue
                Y=[J(h/u) if u>h else g if u==h else min(J(u/h),M-rt(h)-1+rt(u))for g,u in zip(G,U)]
                w={}
                for l in edges:
                    i,j=E[l]
                    price=max((Y[i]+Y[j])//2,(M+rt(B[i][j]))*max(Y[i],Y[j])//(2*M))
                    if price<self.P[l]:w[l]=price
                if w:V.append((a,q,h,Y,w))
        V.sort(key=lambda v:sum(s-self.P[l]for l,s in v[4].items()))
        self.V=V
        self.f=f
        self.normal=[max(J(Q(1,4)),y)for y in f]
        self.ok=[set()for _ in V]
        for x,(a,q,h,_,_)in enumerate(V):
            for y in range(x):
                b,s,g,_,_=V[y]
                u=sum(C[i][j]for i in a for j in b)/4
                l=rt(h*g)-1-rt(u*u)-rt(q*s)-1
                v=rt(h*g)+1-rt(u*u)
                if l<=0<=v or l<=M//2<=v or v>=M:
                    self.ok[x].add(y);self.ok[y].add(x)
        self.memo={}
        self.cells=0
    def certify(self,Y,T):
        # Floats are used ONLY to select nonnegative integer multipliers.
        rows=[(i,i,y)for i,y in enumerate(Y)if y>0]+[(i,j,t)for (i,j),t in zip(self.E,T)if Y[i]+Y[j]<2*t]
        r=self.r
        K=self.K
        x=[0.]*r
        a=[0.]*len(rows)
        for _ in range(21):
            moved=False
            for k,(i,j,t) in enumerate(rows):
                d=max(-a[k],(2*t-x[i]-x[j])/(M+K[i][j]))
                if abs(d)<1.e-7:continue
                a[k]+=d
                moved=True
                for l in range(r):x[l]+=d*(K[i][l]+K[j][l])/2
            if not moved:break
        z=[0]*r
        value=0
        for (i,j,t),u in zip(rows,a):
            w=max(0,round(M*u))
            z[i]+=w;z[j]+=w
            value+=8*M*w*t
        value-=sum(b*sum(c*k for c,k in zip(z,row))for b,row in zip(z,K)if b)
        return value//(4*M*M)

    def lower(self,normal,out=None):
        if (normal,out,'input') in self.memo:return self.memo[normal,out,'input']
        V=self.V
        if out is None:L=totals[25-self.r]
        else:L=given(out)
        A=tuple(i for i,(_,q,h,_,_)in enumerate(V)
                if V[i][4] and (not normal or q or h>=Q(1,2)) and q in L and h>=L[q])
        key=(normal,A)
        if key in self.memo:return self.memo[key]
        best=min(M,7500000*self.r)
        def visit(A,Y,T):
            nonlocal best
            self.cells+=1
            L=T.copy()
            for v in A:
                for k,s in V[v][4].items():
                    if s<L[k]:L[k]=s
            cost=self.certify(Y,L)
            if cost>=best:return
            if not A:
                best=cost
                return
            v=A[0]
            A=A[1:]
            new=T.copy()
            for k,s in V[v][4].items():new[k]=min(new[k],s)
            visit([j for j in A if j in self.ok[v]],list(map(max,Y,V[v][3])),new)
            visit(A,Y,T)
        visit(A,self.normal if normal else self.f,self.P)
        self.memo[key]=best
        self.memo[normal,out,'input']=best
        return best

def forests(n,first=0):
    if n==0:
        yield ()
        return
    for i in range(first,len(indices)):
        T=indices[i]
        if T[0]>n:break
        for H in forests(n-T[0],i):yield (T,)+H
def name(F):
    return '+'.join(t+str(r)for r,t in reversed(F))
def calc(F,refine):
    full=loss=0
    for i,T in enumerate(F):
        if T==(1,'A'):
            lo,up=0,J(Q(1,4))**2//M
        else:
            out=F[:i]+F[i+1:] if refine else None
            lo,up=(blocks[T].lower(b,out) for b in [False,True])
        full+=up
        loss=max(loss,up-lo)
    return full-loss

if __name__=='__main__':
    blocks={}
    for T in indices[1:]:
        obj=blocks[T]=Block(T)
        print(name((T,)),len(obj.V),obj.lower(False),obj.lower(True),obj.cells,flush=True)
    for n in range(25,21,-1):
        H=[f for f in forests(n)if len(f)>1]
        B=[f for f in H if calc(f,False)<M]
        print(n,'forests',len(H),'preliminary unresolved',len(B),flush=True)
        A=[(name(f),val)for f in B if (val:=calc(f,True))<M]
        print(n,'unresolved',len(A),'cells',sum(v.cells for v in blocks.values()),flush=True)
        print(Counter(t.split('+')[0]for t,v in A))
        with open('remaining'+str(n)+'.tsv','w',encoding='utf8')as dest:
            for t,v in A:print(t,v,sep='\t',file=dest)

