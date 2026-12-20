"""Finite maximum. Integer lower bounds at arbitrary angles."""
from idealhalf.path import M,down,J2,mean
from math import isqrt
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from collections import Counter
if not __debug__:raise RuntimeError("keep assertions enabled")
Z=10**14
def rt(a,b=1):
    x=isqrt(a*Z*Z//b)
    return x,x+int(x*x*b!=a*Z*Z)
def build(t,r):
    # C_ij=c_ij*sqrt(d_i*d_j)/k ; all square roots in multipliers
    N=range(r)
    par=list(range(r-1))
    if t=='D':par[-1]=r-3
    if t=='E':par[-1]=2
    edge=list((i,j)for j,i in enumerate(par,1))
    heavy=r-1 if t=='B' else 2 if t=='F' else -1
    a=[2 if heavy>0 and i>=heavy else 1 for i in N]
    # C^-1 scaled by diag(sqrt(a))
    A=[[Q(a[i]*(i==j))for j in N]for i in N]
    for i,j in edge:A[i][j]=A[j][i]=-Q(a[j],2)
    L=[row+[Q(i==j) for j in N]for i,row in enumerate(A)]
    for i in N:
        assert L[i][i]>0
        U=L[i]=[x/L[i][i]for x in L[i]]
        for j in N:
            if j!=i and L[j][i]:L[j]=[x-y*L[j][i]for x,y in zip(L[j],U)]
    from math import lcm
    k=lcm(*(x.denominator for row in L for x in row[r:]))
    c=[[int(k*x)for x in row[r:]]for row in L]
    assert all(c[i][j]==c[j][i]>0 for i in N for j in N)
    assert all(sum(c[i][l]*A[l][j]for l in N if A[l][j])==k*(i==j) for i in N for j in N)
    return a,c,k,[(i,j)for i,j in edge if j!=heavy]
def wt(d):
    # 2 beta sqrt(d)
    return {3:rt(d),4:rt(2*d),5:((rt(d)[0]+rt(5*d)[0])//2,(rt(d)[1]+rt(5*d)[1]+1)//2),6:rt(3*d),7:(18*rt(d)[0]//10,2*rt(d)[1])}
class Block:
    ranges=[(6,6),(8,8),(9,12),(12,16),(16,20),(20,24)]
    mult=0
    only=False
    # self.out remembers the outer norm interval (lower endpoint in /24).
    exception=False
    def __init__(self,t,r):
        self.t=t;self.r=r;N=range(r)
        a,C,k,E=build(t,r)
        self.E=E
        d=[C[i][i]for i in N]
        self.K=K=[[down(C[i][j]**2,d[i]*d[j])+1 for i in N] for j in N]
        P=self.P=[mean(K[i][j]-1)for i,j in E]
        assert all(C[l][j]*d[i]>=C[i][l]*C[i][j]for l in N for j in N for i in N)
        V=[];self.V=V
        w=list(map(wt,a))
        G=[M-1-down(k,a[i]*d[i])for i in N]
        if self.exception and t in "BD":G[0]=M//2
        self.Y=[max(0,u) for u in G]
        H=4*k*Z*Z
        # lower bound on t^2 for any finite pure wall based on its full norm
        base=min([Q(1,4)]+[1-Q(4*k*Z*Z,d[i]*b*b) for i in N for b,B in w[i].values()if d[i]*B*B>H and d[i]*b*b>H])
        for i in N:
            for m,(b,B)in w[i].items():
                if d[i]*b*b<=H<d[i]*B*B:
                    assert m in (3,4,6) and d[i]*{3:1,4:2,6:3}[m]*a[i]==4*k
        for i,j in combinations(N,2):
            x=d[i]*w[i][3][0]**2+d[j]*w[j][3][0]**2+2*C[i][j]*w[i][3][0]*w[j][3][0]
            if x<=H:
                assert d[i]*a[i]+d[j]*a[j]+2*C[i][j]*isqrt(a[i]*a[j])==4*k and a[i]==a[j] and t=='A'
                x+=min(d[i],d[j])*(w[i][4][0]**2-w[i][3][0]**2)
            assert x>H
            base=min(base,Q(x-H,x))
        self.Y=[min(y,J2(base.numerator,base.denominator))for y in self.Y]
        self.normal=[max(y,J2(1,4))for y in self.Y]
        self.a=a;self.k=k
        self.C=C;self.H=H;self.w=w
        self.out={}
        cand={}
        def evaluate(S):
            def vec(z):
                L=[sum(row[i]*w[i][m][z] for i,m in S) for row in C]
                u=sum(L[i]*w[i][m][z]for i,m in S)
                return u,[x*x for x in L]
            U,L=vec(0);W,R=vec(1)
            def term(i,h,u):
                if h<=0:return 0
                if h*d[i]>=u:return M
                return J2(h*d[i],u)
            def prices(x,y):
                Y=[]
                for i in N:
                    A=x*d[i];B=y*d[i]
                    if A>R[i]:
                        v=min(J2(L[i],B),M-down(y,H)-1+down(L[i],d[i]*H))
                    elif B<L[i]:v=term(i,x,R[i])
                    else:
                        v=min(G[i],term(i,x,R[i]))
                        if B>L[i]:v=min(v,J2(L[i],B),M-down(y,H)-1+down(L[i],d[i]*H))
                    Y.append(v)
                return Y
            out=[]
            for mixed,q,z in ([(0,0,0)]+[(1,a,b)for a,b in self.ranges]):
                if mixed:
                    if W<H and (self.only or z<=12):continue
                    x=max(H//4,U-H+q*H//24)
                    y=min(W-H+(z*H+23)//24,max(min((R[i]+d[i]-1)//d[i],(R[j]+d[j]-1)//d[j])for i,j in E))
                    if z<=12:x=max(x,q*H//24)
                else:x,y=U-H,W-H
                if y<max(1,x):continue
                if not mixed and x<=0<y:
                    assert len(S)==1 and S[0][1]in (3,4,6) and a[S[0][0]]*d[S[0][0]]*{3:1,4:2,6:3}[S[0][1]]==4*k
                    continue
                Y=prices(x,y)
                f={}
                def res(i):
                    return sum(w[j][m][0]*w[l][p][0]*(d[i]*C[j][l]-C[i][j]*C[i][l])for j,m in S for l,p in S)+q*H*d[i]//24
                def price(i):
                    v=res(i)
                    if v>H*d[i]:return M
                    if v==H*d[i]:return G[i]
                    Y0=J2(x*d[i],x*d[i]+H*d[i]-v)
                    if (W-U)==0 and z==q and (q*H*d[i])%24==0:return max(Y[i],Y0)
                    return max(Y[i],min(G[i],Y0))
                F=list(map(price,N))
                for e,(i,j)in enumerate(E):
                    if max(F[i],F[j])==M:continue
                    if min(R[i]//d[i],R[j]//d[j])<x:continue
                    if max(R[i]//d[i],R[j]//d[j])==x and R[i]==x*d[i] and R[j]==x*d[j]:continue
                    v=max((F[i]+F[j])//2,(M+K[i][j]-1)*max(F[i],F[j])//(2*M))
                    if v<P[e]:f[e]=v
                if f:
                    self.out[id(f)]=q
                    out.append((S,mixed,max(x,0),y,Y,f))
            return out
        for i,j in E:
            L=[]
            for l in N:
                for m,(b,B)in w[l].items():
                    if all((d[l]*d[h]-C[l][h]**2)*b*b<=H*d[h] for h in [i,j]):L.append((l,m))
            def visit(s,u,x,y):
                for b in range(u,len(L)):
                    l,m=L[b]
                    if s and l==s[-1][0]:continue
                    z=w[l][m][0]
                    def delta(h):
                        return (d[l]*d[h]-C[l][h]**2)*z*z+2*z*sum(w[k][a][0]*(C[l][k]*d[h]-C[l][h]*C[k][h])for k,a in s)
                    p,q=x+delta(i),y+delta(j)
                    if p>H*d[i] or q>H*d[j] or p==H*d[i] and q==H*d[j]:continue
                    T=s+((l,m),)
                    if T not in cand:cand[T]=evaluate(T)
                    visit(T,b+1,p,q)
            visit((),0,0,0)
        for values in cand.values():V+=values
        V.sort(key=lambda z:sum(v-P[e] for e,v in z[-1].items()))
        self.cells=0
        self.compat={}
    def ok(self,i,j):
        if (i,j)in self.compat:return self.compat[i,j]
        s,b,x,y,_,_=self.V[i];t,e,l,h,_,_=self.V[j]
        w=self.w;C=self.C

        def prod(z):return sum(C[p][q]*w[p][u][z]*w[q][v][z]for p,u in s for q,v in t)
        H=self.H
        L=isqrt(x*l)-prod(1)-(b*e*H)
        U=isqrt(y*h)+1-prod(0)-H*self.mult*isqrt(self.out[id(self.V[i][-1])]*self.out[id(self.V[j][-1])])//24000
        result= U>=0 and (L<=0 or U>=H or any(2*L*Z<=a*H and 2*U*Z>=b*H for b,a in wt(1).values()))
        self.compat[i,j]=result
        return result
    def linear(self,Y,T):
        return [(i,i,y)for i,y in enumerate(Y)if y>0]+[(i,j,t)for (i,j),t in zip(self.E,T)if Y[i]+Y[j]<2*t]
    def cost(self,Y,T,weights):
        rows=self.linear(Y,T)
        z=[0]*self.r
        value=0
        for idx,w in weights:
            assert type(idx)==int and 0<=idx<len(rows) and type(w)==int and w>=0
            i,j,t=rows[idx]
            z[i]+=w;z[j]+=w
            value+=8*M*w*t
        I=[(i,v)for i,v in enumerate(z) if v]
        value-=sum(a*b*self.K[i][j]for i,a in I for j,b in I)
        return value//(4*M*M)
    def check(self,normal,cap,tree,propose=None,ext=True):
        V=self.V
        A=[i for i,(_,b,_,y,_,_)in enumerate(V)if (ext or not b)and (not normal or b or 2*y>=self.H)]
        def dfs(A,Y,T,item):
            self.cells+=1
            if propose or item is not None:
                P=T.copy()
                for v in A:
                    for k,s in V[v][-1].items():
                        if s<P[k]:P[k]=s
                if propose:
                    res=propose(self,Y,P)
                    if self.cost(Y,P,res)>=cap:
                        item.extend(res)
                        return True
                    if not A:return False
                    item.extend([None,[],[]])
                elif item and item[0] is not None:
                    assert self.cost(Y,P,item)>=cap
                    return True
            assert A and len(item)==3 and item[0] is None
            v=A[0];A=A[1:]
            L=T.copy()
            for k,s in V[v][-1].items():L[k]=min(L[k],s)
            return (dfs([j for j in A if self.ok(v,j)],list(map(max,Y,V[v][-2])),L,item[1])
                    and dfs(A,Y,T,item[2]))
        return dfs(A,self.normal if normal else self.Y,self.P,tree)
import json
from pathlib import Path
base=Path(__file__).resolve().parent
def shapes():
    for r in range(2,40):
        for t in ('AB'+('D'if r>=4 else '')+('E'if r in (6,7,8)else '')+('F'if r==4 else '')):
            if r!=39 or t=='A':yield ('X' if (t,r)==('E',8)else t),r
def prepare(t,r):
    b=Block(t if t!='X'else 'E',r)
    if t=='X':
        assert r==8 and b.C[6][6]*4*Z*Z==4*b.H
        b.V=[row for row in b.V if not(row[0]==((6,3),) and row[1] and row[3]*4==b.H and b.out[id(row[-1])]==6)]
    return b
def table():
    ds=[(1,'A',0,71796000),(2,'I',70000000,70000000),(3,'H',140000000,140000000),(4,'H',150000000,150000000)]
    data=json.loads((base/'tower.json').read_text())
    total=0
    for t,r in shapes():
        b=prepare(t,r)
        u,v,left,right=data[t+str(r)]
        assert 0<u<=v<=M and b.check(False,u,left)
        if v>u:assert b.check(True,v,right)
        ds.append((r,t,u,v))
        total+=b.cells
    print('checked',len(data),'blocks,',total,'nodes')
    return sorted(ds)

