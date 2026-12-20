"""No c4 at a connected finite maximum D22 or D23. See fourth.md."""
from fractions import Fraction as Q
from pathlib import Path
import json
from fork import run
from path import M,down
if not __debug__:raise RuntimeError("Enable assertions")
class Lin(tuple):
    def __add__(s,t):
        if not isinstance(t,Lin):t=t*one
        return Lin(a+b for a,b in zip(s,t,strict=True))
    __radd__=__add__
    def __mul__(s,k):return Lin(a*k for a in s)
    __rmul__=__mul__
    def __neg__(s):return s*(-1)
    def __sub__(s,t):return s+(-t)
    def __rsub__(s,t):return -s+t
    def __truediv__(s,t):return s*Q(1,t)
def cases(n,W,ok,cost,row):
    global one
    # Basis of linear functions on (1,sqrt(2)*x).
    e=[Lin(int(i==j)for j in range(n+1))for i in range(n+1)]
    one=e[0]
    X=[0*one]+[sum(e[1:i+1])for i in range(1,n-1)]+[(sum(e[1:n])+j*e[n])/2 for j in (-1,1)]
    def visit(F,A):
        yield F
        for j,S in enumerate(A):yield from visit(F+(S,),[T for T in A[j+1:]if T in ok[S]])
    def base(F):
        rows=[]
        for coeff,q in cost(F,raw=True):
            rows.append((q*one-sum(v*X[i]for i,v in coeff))/M)
        for S in F:
            w=sum(X[i]for i in S)
            h=2*sum(t*t for t in w)-4
            assert h==Q(W[S][0],2)>0
            rows.append(w-Q(1+down(h.numerator,h.denominator),M))
        rows.extend(e[i+1]-e[i]for i in range(1,n))
        rows.append(-e[n-1]-e[n])
        return rows
    a=one-X[2]/2
    b=X[1]-X[2]/2
    t=a-2*b
    def V(j):
        x=X[j+2] if j<=n-4 else X[n-1]+X[n]
        assert j<=n-4 or j==n-2
        return one+3*X[2]/2+t+j*a/2-x
    U=V(n-2)
    def checks(F):
        if (10,)not in F:
            yield "D-high2",[4-X[9]]
            Z=Q(9*(n-8),2)+4
            yield "D-high3",[2*Z+Q(1,2)-4-(Z/2-Q(1,8)-3)*X[8]-6*X[j]for j in (n-1,n)]
            return
        if (1,1)not in F:
            yield "A-high",[2*a-b]
            for k in range(n-8,n-1):
                yield "A-high",[4*a-4*b+(k-2)*a/2+3*X[2]/2-X[k]]
            return
        L=Q(n-10,2)
        yield "8",[(2-2*L)*a+2*L*V(8)+2*U-4]
        for m,k,h in ([(12,13,6)]if n==22 else [])+[(12,n-2,2),(16,n-2,2)]:
            L=Q(k-m,2)
            name='spin' if h==6 else str(m)
            yield name,[(h*L-1)*V(m)+V(k)-L*a]
            for j in range(2,11):
                d=Q(m-j,2)
                yield name,[(2-h*L-d)*a+((h*h*L+d)/2-h-1)*V(m)+h*V(k)+V(j)-1]
        if n==23:
            A=U-a/2
            for j in range(2,11):
                d=Q(20-j,2)
                yield 'mid',[(2-d)*a+d*A/2+V(j)-1]
        else:
            for k in (0,1,2):
                name='side'+str(k)
                if k:yield name,[k*U-a-t]
                for j in range(2,11 if k==2 else 7):
                    d=Q(20-j,2)
                    yield name,[(2-k-d)*a+((k*k+d)/2-1)*U+V(j)-k*t-1]
    assert all(s in W for s in [(1,1),(4,),(10,)])
    for F in visit(((4,),),[s for s in W if s in ok[(4,)]]):
        T=base(F)
        if (10,)in F and (1,1)in F:T.append(V(8)-1)
        for key,v in checks(F):
            yield F,key,T+v
def geometry():
    # D20 in units 1/sqrt(2). Internal W_j, vertices and midpoints.
    e=[Lin(int(i==j)for j in range(20))for i in range(20)]
    def norm(v):return Q(sum(t*t for t in v),2)
    def w(j):return sum(e[:j],0*e[0])
    tips=[w(0),2*e[0],w(20),w(20)-2*e[19]]
    centers=tips+[w(j)for j in range(2,19)]+[(x+y)/2 for x in tips for y in tips]
    assert min(max(norm(v-w(j))for j in (2,6))for v in centers)==1
    assert norm(w(2)-w(6))==2
    assert min(norm(v-w(6))for v in tips[2:])==7
    assert norm(tips[0]-tips[1])==2
    print('D20 five-point distances verified')
def verify(n,rows,sparse):
    assert sparse and len({i for i,w in sparse})==len(sparse)
    r=Lin(0 for i in range(n+1))
    for i,w in sparse:
        assert type(i)==type(w)==int and 0<=i<len(rows)and w>0
        r+=rows[i]*w
    D=2*sum(v*v for v in r[1:])
    assert r[0]>0 and r[0]**2>D>=0
    return r[0]**2*10**9//D if D else 10**12
def main():
    geometry()
    data=json.loads(Path(__file__).with_suffix('.json').read_text())
    for n,weights in zip((22,23),data,strict=True):
        sets=set()
        stats={}
        for (F,k,rows),w in zip(run(n,cases),weights,strict=True):
            sets.add(F)
            stats.setdefault(k,[]).append(verify(n,rows,w))
        assert len(sets)=={22:40,23:44}[n]
        print('n',n,'compatible subsets',len(sets),'checks',len(weights))
        for k,v in stats.items():print(k,len(v),'min energy x 10^9',min(v))
if __name__=='__main__':main()
