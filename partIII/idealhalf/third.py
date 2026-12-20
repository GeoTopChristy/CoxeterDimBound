"""Connected D22,D23 with c3: c11 and height two over W12 are necessary."""
from fractions import Fraction as Q
import json
from pathlib import Path
from fork import run
import fourth
from fourth import Lin,verify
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
    def checks(F):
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
        common=[bound(a)-Q(1,2),bound(V(8))-1]
        if (11,)not in F:
            Z=Q(9*(n-9),2)+4
            yield '8-high3',common+[bound((3*Z+Q(2,3))*s-(Z/2-Q(1,9)-3)*x[9]-6*x[j])-4 for j in (n-1,n)]
            D=common+[bound(6*s-x[10]),bound((10-N)*a+(N-9)*V(8)+2*U-4*s)]
            if n==23:
                yield '8-high2',D
            else:
                yield '8-high2',D+[bound(U+Q(7,10)*a)-Q(2*(1+down(7,10)),M)]
                yield '8-high2',D+[bound(V(19)+Q(3,10)*a)-Q(2*(1+down(3,10)),M)]
                yield '8-high2',D+[bound(V(19))-1]
            return
        common.append(bound(V(12))-1)
        def eight(b):
            j=[3,0,2,1,4,5,6,7,8][b]
            m=[6,3,4,2,5,4,3,2,1][b]
            Z=Q(n-9,2)+Q(2*j*(9-j),9*m*m)
            v=Q(16,25) if b==7 else 1 if b==8 else Q(2,3)
            E=(3*Z+Q(2,3))*s-(Z/2-Q(10,9)-Q(2*j,9*m))*x[9]-x[n-1]-x[n]-2*x[j]/m
            return bound(E)-v
        def high(m,h):
            Y=U if m!=20 else U+x[n-1]-x[n]
            L=Q(N-m,2)
            yield bound((h*L-1)*V(m)+Y-L*a)
            for j in range(2,11):
                d=Q(m-j,2)
                yield bound((2-h*L-d)*a+((h*h*L+d)/2-h-1)*V(m)+h*Y+V(j))-1
        if (1,15)not in F:
            for z in high(12,3):
                if n==22:
                    for b in (0,1,2,4,5,6,7,8):yield '12-high3',common+[z,eight(b)]
                else:yield '12-high3',common+[z]
            return
        common.append(bound(V(16))-1)
        for z in high(16,2):yield '16-high',common+[z]
        if n==22:
            A=U-a/2
            for j in range(2,11):
                d=Q(20-j,2)
                yield 'mid',common+[bound((2-d)*a+d*A/2+V(j))-1]
        else:
            for z in high(20,2):yield '20-high',common+[z]
            for j in range(2,8):
                d=Q(20-j,2)
                yield 'square',common+[bound(-d*a+(d/2-2)*V(20)+2*U+V(j))-1]
    assert all(s in W for s in [(3,),(11,),(1,15)])
    for F in visit(((3,),),[s for s in W if s in ok[(3,)]]):
        T=base(F)
        for key,v in checks(F):
            yield F,key,T+v
def main():
    assert Q(8,4+1+4*Q(15,8))==Q(16,25)
    data=json.loads(Path(__file__).with_suffix('.json').read_text())
    for n,weights in zip((22,23),data,strict=True):
        sets=set()
        stats={}
        for (F,k,rows),w in zip(run(n,cases),weights,strict=True):
            sets.add(F)
            stats.setdefault(k,[]).append(verify(n,rows,w))
        assert len(sets)=={22:8,23:16}[n]
        print('n',n,'compatible subsets',len(sets),'checks',len(weights))
        for k,v in stats.items():print(k,len(v),'min energy x 10^9',min(v))
if __name__=='__main__':main()
