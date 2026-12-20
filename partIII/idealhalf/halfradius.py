"""Exclude the half-radius ball at a connected D22 or D23 maximum."""
from fractions import Fraction as Q
import json
from pathlib import Path
from fork import run
import fourth
from fourth import Lin
from math import lcm
from path import M,down
if not __debug__:raise RuntimeError('Enable assertions')
def cases(n,W,ok,cost,row):
    e=[Lin(int(i==j)for j in range(n+1))for i in range(n+1)]
    one=fourth.one=e[0]
    X=[0*one]+[sum(e[1:i+1])for i in range(1,n-1)]+[(sum(e[1:n])+j*e[n])/2 for j in (-1,1)]
    def visit(F,A):
        yield F
        for j,S in enumerate(A):yield from visit(F+(S,),[T for T in A[j+1:]if T in ok[S]])
    def base(F):
        rows=[(q*one-sum(v*X[i]for i,v in coeff))/M for coeff,q in cost(F,raw=True)]
        for S in F:
            w=sum(X[i]for i in S)
            h=2*sum(t*t for t in w)-4
            assert h==Q(W[S][0],2)>0
            rows.append(w-Q(1+down(h.numerator,h.denominator),M))
        rows.extend(e[i+1]-e[i]for i in range(1,n))
        rows.append(-e[n-1]-e[n])
        return rows
    # A final coordinate represents 1/sqrt(2); truncate only after combining.
    s=Lin([0]*(n+1)+[1])
    def extend(z):return Lin((*z,0))
    N=n-1
    def tests():
        x=list(map(extend,X))
        def bound(z):
            c=z[-1]
            return Lin(z[:-1])+Q(down(1,2)+int(c<0),M)*c
        a=s-x[1]/2
        def V(j):
            y=x[j+1]if j<=N-2 else x[n-1]+x[n]
            assert 2<=j<=N-2 or j==N
            return (Q(j,2)+2)*s-(Q(j,4)-2)*x[1]-y
        U=V(N)
        common=[bound(a)-Q(1,2),bound(V(8))-1,bound(V(12))-1,bound(V(13))-Q(1,4),bound(V(14))-Q(1,2)]
        def eight(b):
            j=[3,0,2,1,4,5,6,7,8][b]
            m=[6,3,4,2,5,4,3,2,1][b]
            Z=Q(n-9,2)+Q(2*j*(9-j),9*m*m)
            v=Q(16,25) if b==7 and n==22 else 1 if b>=7 else Q(2,3)
            E=(3*Z+Q(2,3))*s-(Z/2-Q(10,9)-Q(2*j,9*m))*x[9]-x[n-1]-x[n]-2*x[j]/m
            return bound(E)-v
        C=[eight(b)for b in (0,1,2,4,5,6,7,8)]
        def high(m,h,g=2,k=N,last=10,derivative=True):
            L=Q(k-m,2)
            Y=V(k)
            if m==20:Y+=x[n-1]-x[n]
            if derivative:yield bound((h*L-1)*V(m)+Y-L*a)
            for j in range(2,last+1):
                d=Q(m-j,2)
                yield bound((2-h*L-g*d)*a+((h*h*L+g*g*d)/2-h-g)*V(m)+h*Y+g*V(j))-g
        P=list(high(12,2,1,derivative=False))
        def stages():
            if n==22:
                yield '14-large',[],list(high(14,4))
                yield '14-middle',[],list(high(14,3,last=5))
            else:
                yield '14-large',[],list(high(14,3))
                yield '14-spin',[],list(high(14,10,k=15))
            late=[bound(V(15))-Q(1,4)]
            yield '16-large',late+[bound(V(16))-Q(1,2)],list(high(16,3))
            yield '16-double',late,[bound(V(17))-Q(1,4)]
            if n==22:
                A=U-a/2
                yield 'mid-seven',late,[bound((2-d)*a+d*A/2+V(j))-1 for j in range(2,9)for d in [Q(20-j,2)]]
            else:
                yield '20-large',late,list(high(20,2,1))
                yield 'square',late,[bound(-d*a+(d/2-2)*V(20)+2*U+V(j))-1 for j in range(2,8)for d in [Q(20-j,2)]]
        return common,C,P,list(stages())
    common,C,P,groups=tests()
    assert all(s in W for s in [(3,),(11,),(1,15)])
    for F in visit((),list(W)):
        if (3,)in F and (11,)in F and (1,15)not in F:
            for key,fixed,rows in groups:
                yield F,key,base(F)+common+fixed,C,P,rows
def integers(blocks):
    m=lcm(*(t.denominator for V in blocks for r in V for t in r))
    return [[[t.numerator*(m//t.denominator)for t in r]for r in V]for V in blocks]
def verify(n,T,w):
    v=[0]*(n+1)
    assert w and len({j for j,a in w})==len(w)
    for j,a in w:
        assert type(j)==type(a)==int and a>0 and 0<=j<len(T)
        v=[u+a*t for u,t in zip(v,T[j],strict=True)]
    D=2*sum(u*u for u in v[1:])
    assert v[0]>0 and v[0]**2>D>=0
    return 10**9*v[0]**2//D if D else 10**12
def geometry():
    # Four adjacent points in a D14 simplex, units 1/sqrt(2).
    def d(x,y):return Q(sum((u-v)**2 for u,v in zip(x,y,strict=True)),2)
    def W(i):return [int(j<i)for j in range(14)]
    tips=[W(0),[2]+[0]*13,W(14),[1]*13+[-1]]
    mids=[[Q(a+b,2)for a,b in zip(x,y,strict=True)]for x in tips for y in tips]
    centers=tips+mids+[W(j)for j in range(2,13)]
    assert d(W(2),W(5))==Q(3,2)
    assert min(max(d(c,W(j))for j in (2,5))for c in centers)>=Q(3,4)
    print('D14 projection distances verified')
def main():
    geometry()
    data=json.loads(Path(__file__).with_suffix('.json').read_text())
    for n,weights in zip((22,23),data,strict=True):
        stats={}
        sets=set()
        it=iter(weights)
        for F,key,A,C,P,B in run(n,cases):
            sets.add(F)
            assert len(C)==8 and len(P)==9
            A,C,P,B=integers([A,C,P,B])
            for c in C:
                for q in P:
                    for b in B:
                        stats.setdefault(key,[]).append(verify(n,A+[c,q,b],next(it)))
        assert next(it,None)is None
        assert len(sets)=={22:2,23:4}[n]
        print('n',n,'compatible subsets',len(sets),'checks',len(weights))
        for k,v in stats.items():print(k,len(v),'min energy x 10^9',min(v))
if __name__=='__main__':main()
