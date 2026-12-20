"""D22,D23 without c3 or c4. See bare.md; the empty D22 list stays open."""
from fractions import Fraction as Q
from pathlib import Path
import json
import fourth
from fourth import Lin,verify
from fork import run
from path import M,down
if not __debug__:raise RuntimeError('Enable assertions')
def cases(n,W,ok,cost,row):
    e=[Lin(int(j==k)for k in range(n+1))for j in range(n+1)]
    one=fourth.one=e[0]
    X=[0*one]+[sum(e[1:j+1])for j in range(1,n-1)]+[(sum(e[1:n])+k*e[n])/2 for k in (-1,1)]
    def visit(F,A):
        yield F
        for j,S in enumerate(A):yield from visit(F+(S,),[T for T in A[j+1:]if T in ok[S]])
    def base(F):
        rows=[(q*one-sum(v*X[j]for j,v in coeff))/M for coeff,q in cost(F,raw=True)]
        for S in F:
            w=sum(X[j]for j in S)
            h=2*sum(t*t for t in w)-4
            assert h==Q(W[S][0],2)>0
            rows.append(w-Q(1+down(h.numerator,h.denominator),M))
        rows.extend(e[j+1]-e[j]for j in range(1,n))
        rows.append(-e[n-1]-e[n])
        return rows
    def extra(F):
        a=one-X[2]/2
        if (1,1) in F:
            assert (4,)in W and (4,)not in F
            L=Q(n-2,2)
            yield 'first',[one+X[2]/2+(4*L+4)*a-2*(X[n]+X[n-1]-X[2])-4]
            return
        pure=[k for k in range(5,19)if (k,)in F]
        spin=[k for k in (n-1,n)if (k,)in F]
        repeat=[k for k in (n-1,n)if (k,k)in F]
        if pure:i=pure[0]-2
        elif spin:i=n-8
        elif not repeat:
            yield 'chamber',[]
            return
        else:
            assert repeat
            i=n-2
        assert (1,i-1)in W
        x=[Lin((*v,0))for v in X]
        s=Lin([0]*(n+1)+[1])
        a=s-x[i]/2
        zero=2*s/i+x[i]/i
        def bound(v):
            return Lin(v[:-1])+Q(down(i,2)+int(v[-1]<0),M)*v[-1]
        def shift(j,h):
            D=Q(2*j*(i-j),i)
            b=x[j]-j*x[i]/i
            return h*h*D*a-2*h*b,h*D*a-b
        def high(j,h,kind):
            p,der=shift(j,h)
            yield kind+'-slope',[bound(der)]
            O=zero+p
            if kind=='short':
                for k in range(n-8,n-1):
                    yield kind,[bound(O+Q(k-i,2)*a-x[k]+x[i])-1]
            elif kind=='spin':
                yield kind,[bound(O+2*a)-Q(2*(down(2)+1),M)]
            elif kind=='repeat':
                yield kind,[bound(O+4*a)-4]
            else:
                yield kind,[bound(O+(Q(n-i,2)+4)*a-x[n]-x[n-1]+x[i])-4]
        if pure:
            if (1,i-1)not in F:
                yield from high((58*i+50)//100,2,'short' if i<5 else 'ring')
                if i==8:
                    assert (4,)not in F
                    yield from high(7,3,'E7')
                if i==9:
                    assert (3,)not in F and (6,)not in F
                    yield from high(8,4,'E8a')
                    yield from high(1,5,'E8b')
                return
            assert i==3 and n==22
            N=19
            O=zero+shift(2,1)[0]
            def V(j):
                return O+Q(j,2)*a+x[i]-(x[i+j]if j!=N else x[n]+x[n-1])
            U=V(N)
            common=[bound(V(8))-1]
            L=Q(N-8,2)
            yield 'A2-8',common+[bound((2-2*L)*a+2*L*V(8)+2*U)-4]
            for m,h in [(12,2),(16,1)]:
                L=Q(N-m,2)
                name='A2-'+str(m)
                yield name,common+[bound((h*L-1)*V(m)+U-L*a)]
                for j in range(2,11):
                    d=Q(m-j,2)
                    v=(2-h*L-d)*a+((h*h*L+d)/2-h-1)*V(m)+h*U+V(j)
                    yield name,common+[bound(v)-1]
            return
        if spin:
            assert len(spin)==1
            if (1,i-1)not in F:
                yield from high(8,2,'spin')
                return
            j=i-6
            O=zero+shift(j,1)[0]
            tip=spin[0]
            for z,m in [(2*n-1-tip,3),(tip,4),(i+6,6),(i+5,5),(i+4,4),(i+3,3)]:
                v=x[z]-x[i]/(2 if z>=n-1 else 1)
                D=2*sum(u*u for u in v)
                yield 'spin-unit',[bound(O+D*a/(m*m)-2*v/m)-Q(2,3)]
            return
        assert (1,i-1)not in F
        yield from high(12,2,'repeat')
    for F in visit((),[S for S in W if S not in [(3,),(4,)]]):
        if n==22 and not F:
            yield F,'open',None
            continue
        _,v=cost(F)
        if v>=M:
            yield F,'initial',v
        else:
            T=base(F)
            for key,V in extra(F):yield F,key,T+V
def main():
    data=json.loads(Path(__file__).with_suffix('.json').read_text())
    for n,table in zip((22,23),data,strict=True):
        for i in [n-8]:
            j=i-6
            d=Q(2*5*(i-5),i)
            assert d>4 and all(7<d+k<9 for k in [1,2])
            assert Q(i,2)<8
        sets=set()
        rem=[]
        stats={}
        stream=iter(table)
        for F,k,rows in run(n,cases):
            sets.add(F)
            if k=='open':
                rem.append(F)
                continue
            if k=='initial':
                assert type(rows)==int and rows>=M
                v=rows
            else:
                v=verify(n,rows,next(stream))
            stats.setdefault(k,[]).append(v)
        assert next(stream,None) is None
        assert len(sets)=={22:829,23:1102}[n]
        assert rem==([()] if n==22 else [])
        print(n,len(sets),'subsets',len(table),'extra checks','remaining',rem)
        for k,v in stats.items():print(k,len(v),'min energy x 10^9',min(v))
if __name__=='__main__':main()
