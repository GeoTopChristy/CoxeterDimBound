"""Exact verifier of the two final D25 supports. No optimization or numerical packages."""
from fractions import Fraction as Q
from math import isqrt
from functools import lru_cache
from pathlib import Path
from itertools import combinations
import json
if not __debug__:raise RuntimeError("enable assertions")
root=Path(__file__).resolve().parent
ONE=Q(1)
def dot(u,v):
    assert len(u)==len(v)
    return sum((a*b for a,b in zip(u,v)if a and b),Q(0))
def lor(u,v):return dot(u,v)-2*u[0]*v[0]
def mul(a,u):return tuple(a*x for x in u)
def add(*u):return tuple(map(sum,zip(*u)))
def lin(A,c):
    assert len(A)==len(c)
    return tuple(dot(c,v)for v in zip(*A))
def tr(X):return list(zip(*X))
def elimination(A,Y):
    n=len(A)
    assert n==len(Y) and all(len(r)==n for r in A)
    L=[list(map(Q,r))+list(map(Q,t)) for r,t in zip(A,Y)]
    for j in range(n):
        s=next(i for i in range(j,n)if L[i][j])
        L[j],L[s]=L[s],L[j]
        if L[j][j]!=1:L[j]=[u/L[j][j]for u in L[j]]
        for k in range(n):
            if k!=j and L[k][j]:
                c=L[k][j]
                L[k]=[u-c*v if v else u for u,v in zip(L[k],L[j])]
    return [v[n:]for v in L]
def solve(A,b):return [x for x, in elimination(A,[[k]for k in b])]
def invert(A):return elimination(A,[[int(i==j)for j in range(len(A))]for i in range(len(A))])
def lo(v):
    v=Q(v);n=10**20
    return Q(isqrt(v.numerator*n*n//v.denominator),n)
def hi(v):return lo(v)+Q(1,10**20)
def T(i):
    assert 1<=i<=25
    return tuple(Q(1 if k<=i else -1 if i==24 else 0)for k in range(1,26))
def W(a,*pairs):
    return (Q(a),)+add(*(mul(Q(b),T(i))for i,b in pairs))
def simple(i):
    return (Q(0),)+tuple(Q(int(k==i+1)-int(k==i)) if i<25 else Q(-int(k>=24))for k in range(1,26))
R=[None]+[simple(i)for i in range(1,26)]+[
    W(1,(3,1)), W(3,(11,1)), W(4,(1,1),(15,1)), W(4,(18,1)), W('5/2',(1,1),(25,'1/2')),
    W(6,(6,1),(20,1)), W('9/2',(8,1),(24,'1/2')), W('11/2',(13,1),(24,'1/2')),
    W(6,(7,1),(17,1)), W('15/2',(5,1),(16,1),(24,'1/2')), W(8,(2,1),(12,1),(20,1)),
    W(7,(10,1),(21,1)), W(7,(1,1),(9,1),(19,1))]
Klist=[
 W(10,(4,1),(20,2)),W('9/2',(7,1),(25,'1/2')),W(12,(15,2),(24,'1/2'),(25,'1/2')),
 W(14,(9,1),(13,1),(17,2)), W(18,(3,2),(16,3),(24,'1/2'),(25,'1/2')),
 W(18,(2,3),(14,1),(16,1),(20,2)), W(12,(12,1),(21,2)), W(8,(1,2),(11,1),(19,1))]
@lru_cache(None)
def gram(i,j):return lor(R[i],R[j])/2
def pieces(K):
    H=[i for i in range(1,31)if not lor(K,R[i])]
    G=[]
    while H:
        p=[H.pop()]
        for i in p:
            for j in H.copy():
                if gram(i,j):
                    H.remove(j);p.append(j)
        G.append(tuple(sorted(p)))
    return sorted(G)
def kernel(M):
    # If singular, solve a dependence with the last coordinate fixed to 1.
    v=solve([r[:-1]for r in M[:-1]],[-r[-1]for r in M[:-1]])+[ONE]
    z=dot(M[-1],v)
    assert z>=0 and min(v)>0
    return None if z else [a/min(v)for a in v]
class Step:
    def __init__(self,index,K):
        self.id=index;self.K=K
        assert lor(K,K)==0 and K[0]>0
        self.O=[i for i in range(1,31)if lor(K,R[i])]
        D=[-lor(K,R[i])for i in self.O]
        assert min(D)==1
        self.L=[];self.S=None
        for g in pieces(K):
            A=[[gram(i,j)for j in g]for i in g]
            m=kernel(A)
            if m:
                assert min(m)==1 and lin([R[i]for i in g],m)==K
                self.L.append(g)
            else:
                assert not self.S
                self.S=g;self.C=invert(A)
        S=self.S;C=self.C
        assert sum(len(g)-1 for g in self.L)+len(S)==24
        assert all(C[i][j]>0 for i in range(len(S))for j in range(len(S)))
        self.roots=[R[i]for i in S]
        # C_jj rational, all entries of the contact vector at most sqrt(3)/2 here.
        n=len(S)
        assert min(C[i][i]for i in range(n))>Q(3,2)
        choices=[]
        for j in range(n):
            for label,h in [(3,Q(1,4)),(4,Q(1,2))]:
                if C[j][j]*h==1:choices.append((label,[j]))
        for i,j in combinations(range(n),2):
            norm=(C[i][i]+2*C[i][j]+C[j][j])/4
            assert norm>=1
            if norm==1:choices.append((3,[i,j]))
        assert sorted(a for a,b in choices)==([3]if index==32 else [3,4])
        self.q=Q(12,5)if index==38 else Q(2)
        for label,ind in choices:
            c=[sum(r[j]for j in ind)/2 for r in C]
            T0=[-dot(c,[gram(j,k)for j in S])for k in self.O]
            if label==3:
                self.c=c
                assert add(K,mul(-1,lin(self.roots,c)))==R[index]
                assert any(d==1 and t==Q(1,2)for d,t in zip(D,T0))
            else:
                # Here the true coefficients are sqrt(2)*c.
                self.alt=c
                pairs=set(zip(D,T0))
                if (1,Q(1,2))not in pairs:
                    assert (2,Q(3,4))in pairs and (1,Q(1,4))in pairs
                if index==38:assert (1,Q(1,2))in pairs and (1,Q(1,4))in pairs
        print(index,'known',self.L,'rest',S,'standard', [S[i]for i in next(ind for label,ind in choices if label==3)])
    @lru_cache(None)
    def origin(self,drop):
        L=self.L
        assert len(drop)==len(L) and all(i in g for i,g in zip(drop,L))
        J=list(self.S)+[i for g in L for i in g if i not in drop]
        assert len(J)==24
        U=[self.K]+[R[i]for i in J]
        y=(Q(0),)+tuple(solve([u[1:]for u in U],[-2]+[0]*24))
        z=add(y,mul(lor(y,y)/4,self.K))
        assert lor(z,z)==0 and lor(z,self.K)==-2 and all(lor(z,R[i])==0 for i in J)
        assert all(lor(z,R[i])<0 for i in drop)
        return z
    def pos(self,drop,j):
        i=self.S.index(j)
        if self.id!=32:assert self.c[i]==2*self.alt[i]
        w=lin(self.roots,self.C[i])
        l=self.q/self.c[i]
        z=add(self.origin(tuple(drop)),mul(-l,w),mul(l*l*self.C[i][i]/2,self.K))
        assert lor(z,z)==0 and lor(z,self.K)==-2
        u=add(z,mul(2,self.K))
        return u[1:],lo(2)*u[0]-4

@lru_cache(None)
def finite(I,J,alternative):
    assert len(I)==len(J)>0 and len(set(I))==len(I)and len(set(J))==len(J)
    assert min(J)>25
    U=[add(R[j],Klist[-1])if alternative and j==38 else R[j]for j in J]
    assert all(lor(r,r)==2 for r in U)
    S=[T(i)for i in I]
    b=solve([[dot(r[1:],s)for s in S]for r in U],[r[0]for r in U])
    v=lin(S,b)
    assert all(dot(v,r[1:])==r[0]for r in U)
    assert all(not dot(v,R[i][1:])for i in range(1,26)if i not in I)
    d=1-dot(v,v)
    assert d>0
    return v,d
def obtain(item,limit,alternative=False):
    I,J=item
    assert max(J)<=limit
    return finite(tuple(I),tuple(J),alternative)
def bound(S,proof,alternative=False):
    total=Q(0);v=(Q(0),)*25
    for weight,item in proof:
        assert type(weight)==int and weight>0
        t=Q(weight,10**12)
        if item[0]=='pos':
            assert not alternative
            a,b=S.pos(*item[1:])
        else:
            a,d=obtain(item,S.id-1+int(alternative),alternative)
            b=lo(2)*(1-hi(d))
            assert b>=0
        total+=t*b
        v=add(v,mul(t,a))
    value=total-dot(v,v)/2
    assert value>1
    print('lower',value*10**10//1,'/1e10',len(proof),'terms')
def cone(items):
    assert len(items)==25
    rho=tuple(Q(i,70)for i in reversed(range(25)))
    assert dot(rho,rho)==1
    rows=[obtain(item,38)for item in items]
    for w,d in rows:
        g=1-dot(w,rho)
        assert g>0 and g*g==d
    L=[w for w,d in rows]
    mu=solve(tr(L),rho)
    assert min(mu)>0 and lin(L,mu)==rho
    print('cone',len(mu),'exact positive coefficients, minimum',min(mu))
    return mu
def verify():
    source=(root/'opposite25.tsv').read_text().splitlines()[1:]
    assert source==['D\tc3\t3+11+1.'+str(j)+'+18+1.15'for j in (24,25)]
    for i in range(1,39):
        assert gram(i,i)==1 and all(gram(i,j)in (0,Q(-1,2))for j in range(1,i))
    data=json.loads((root/'cone25.json').read_text())
    assert len(data)==10
    for i,K in enumerate(Klist):
        step=Step(31+i,K)
        bound(step,data[i])
    bound(step,data[8],True)
    mu=cone(data[9])
    coeff=(root/'cone25.tsv').read_text().splitlines()
    assert coeff==['index\tcoefficient']+[str(j+1)+'\t'+str(q)for j,q in enumerate(mu)]
    print('connected 25: two symmetric inputs, zero left')
if __name__=='__main__':verify()
