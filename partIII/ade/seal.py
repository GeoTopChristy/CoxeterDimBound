"""Short pure wall at D21+A1, D22+A1. Rational checks, see seal.md."""
from short import Q,M,d,decode,graph,rem,Path,json
from anchor import leaf,estimate
from joined import System
if not __debug__:raise RuntimeError('Enable assertions')
def check(n,record):
    one,u=d.e[:2]
    lin=d.lin
    X=[None]+[d.summ(d.e[2:2+i]) for i in range(1,n-1)]
    X.extend([lin((Q(1,2),d.summ(d.e[2:n+1])),(Q(k,2),d.e[n+1]))for k in [-1,1]])
    D=[None]+[Q(2*i)for i in range(1,n-1)]+[Q(n,2)]*2
    dirs=[None]+[d.mul(d.up(1/D[j]),X[j])for j in range(1,n+1)]
    F0=decode('D%d+A1'%n)
    o=System(F0)
    listed={o.A[k][1]for k in o.initial('isolated')[0]}
    G,edges,*_=graph(F0[1])
    assert edges==[(i,i+1)for i in range(n-2)]+[(n-3,n-1)]
    assert all(2*d.dot(X[i+1],X[j+1])==G[i][j]for i in range(n)for j in range(n))
    counts={}
    def watch(F,A,K,Y,L,label):
        if leaf(F,A,K,Y,L,label):return True
        assert F==F0 and label=='isolated'
        T=[lin((Q(y,M),one),(-1,v))for y,v in zip(Y[1],dirs[1:],strict=True)]
        T.extend(lin((Q(y,M),one),(-Q(1,2),dirs[i+1]),(-Q(1,2),dirs[j+1]))for y,(i,j)in zip(L[1],edges,strict=True))
        T.extend(d.sub(d.e[j+1],d.e[j])for j in range(2,n+1))
        T.extend([lin((-1,d.e[n]),(-1,d.e[n+1])),d.mul(-1,u)])
        W={}
        for k in K:
            _,(a,b),h,*_=A[k]
            assert len(a)<=1
            S=tuple(j+1 for j in b)
            W[len(a),S]=h
            w=lin(*([(Q(1,2),X[j])for j in S]+[(Q(len(a),2),u)]))
            T.append(lin((1,w),(-d.up(h),one)))
        def emit(key,z):
            counts[key]=counts.get(key,0)+1
            record(key,T+[z])
        def setup(i,b,flip):
            # b=B^2, W0 is a lower bound, U0 an upper bound.
            T.extend([lin((d.down(b)/(1+d.up(1+b)),one),(-1,u)),
                      lin((1,u),(-d.up(b/(1+b)),one))])
            w=lin((d.down(1+b),one),(-d.up(b),u))if flip else one
            v=lin((d.up(b),one),(-d.down(1+b),u))if flip else u
            a=lin((d.down(Q(i,2)),w),(-Q(1,2),X[i]))
            O=lin((d.down(Q(2,i)),w),(Q(1,i),X[i]))
            return a,O,v
        def shift(i,j,a,H):
            D=Q(2*j*(i-j),i)
            v=lin((1,X[j]),(-Q(j,i),X[i]))
            return lin((D*H*H,a),(-2*H,v)),lin((D*H,a),(-1,v))
        small=[(k,m)for k in (4,6)for m in (0,1)if (m,(k,))in W]
        spins=[(p,m)for p in (n-1,n)for m in (0,1)if (m,(p,))in W]
        if small:
            k,m=small[0];i=k-2
            assert W[m,(k,)]==Q(i,2)+Q(m,4) and not (k==4 and m==1)
            b=Q(1,2*i)
            a,O,v=setup(i,b,m)
            t2=4*(1+b)
            emit('tangent'+str(k),lin((1,O),(4+t2,a),(-2*d.up(t2),v),(-1,X[i+8]),(1,X[i]),(-1,one)))
        elif spins:
            p,m=spins[0];i=n-8
            assert W[m,(p,)]==Q(i,8)+Q(m,4)
            b=Q(2,i)
            a,O,v=setup(i,b,m)
            # A_{i-1} cannot pair with the isolated root.
            assert all(2*j*(i-j)!=3*i for j in range(1,i))
            P,z=shift(i,8,a,2)
            emit('spin-slope',z)
            emit('spin-high',lin((1,O),(1,P),(2,a),(-2*d.up(2),one)))
            j=i-6
            P=shift(i,j,a,1)[0]
            def ring(l,k):
                r=abs(l-k)
                return Q(2*r*(i-r),i)
            for l in range(i):
                assert ring(l,i-1)<8
                if ring(l,i-1)+1>=8:assert ring(l,j)+1>=4
            assert ring(i-1,j)>4 and all(7<ring(i-1,j)+k<9 for k in (1,2))
            for z,mz in [(2*n-1-p,3),(p,4),(i+6,6),(i+5,5),(i+4,4),(i+3,3)]:
                b=lin((1,X[z]),(-Q(1,2) if z>=n-1 else -1,X[i]))
                D0=2*d.dot(b[2:],b[2:])
                emit('spin-unit',lin((1,O),(1,P),(D0/(mz*mz),a),(-Q(2,mz),b),(-Q(2,3),one)))
        elif (1,(18,))in W:
            assert n==21 and W[1,(18,)]==Q(33,4)
            bad=[i for i in range(20)if not estimate(F,A,K,Y,L,Q(i,60),Q(i+1,60))]
            assert bad==[7]
            lo,hi=Q(7,60),Q(8,60)
            assert d.down(lo*Q(33,4))-d.up(1+hi)/2>0
            assert d.up(hi*Q(33,4))-d.down(1+lo)/2<1
            b=Q(33,256)
            assert b*Q(33,4)==Q(33,32)**2 and 1+b==Q(17,16)**2
            setup(2,b,False)
            y=Q(17,25)
            assert 1/b>(2*y/(1-y*y))**2
            assert 1+1/(4*b)==Q(97,33)<4
            assert (8*Q(97,33)).denominator!=1
            emit('e18',lin((2*y,one),(-1,X[2])))
        else:
            if (0,(n-1,n))in W:i=n-3
            elif any((0,(k,k))in W for k in (n-1,n)):i=n-2
            else:
                k=next(k for k in (16,18,19)if (0,(k,))in W)
                i=k-2
            assert i in range(14,20)
            assert all(sum(1 for z in a if z>0)==len(a)for m,a in W)
            assert ((),(0,i-2))in listed and (0,(1,i-1))not in W
            assert all(2*j*(i-j)!=q*i for j in range(1,i)for q in (2,3,4))
            assert any(not m and h==Q(i,2) and
                       (S==(i+2,) or i==n-3 and S==(n-1,n) or i==n-2 and S in [(n-1,n-1),(n,n)])
                       for (m,S),h in W.items())
            a=lin((d.down(Q(i,2)),one),(-Q(1,2),X[i]))
            O=lin((d.down(Q(2,i)),one),(Q(1,i),X[i]))
            P,z=shift(i,(3*i+2)//5,a,2)
            emit('ring-slope',z)
            emit('ring',lin((1,O),(1,P),(4,a),(-4,one)))
        return True
    rem('D%d+A1'%n,'isolated',watch)
    return counts
def main():
    weights=json.loads(Path(__file__).with_suffix('.json').read_text())
    for n,W in zip([21,22],weights,strict=True):
        stats={}
        stream=iter(W)
        def record(key,T):
            w=next(stream)
            assert len({i for i,a in w})==len(w)
            assert all(type(i)==type(a)==int and 0<=i<len(T)and a>0 for i,a in w)
            v=d.summ(d.mul(a,T[i])for i,a in w)
            D=v[1]**2+2*d.dot(v[2:],v[2:])
            assert not any(v[n+2:])and v[0]>0 and v[0]**2>D>=0
            stats.setdefault(key,[]).append(v[0]**2*10**9//D if D else 10**12)
        counts=check(n,record)
        assert next(stream,None)is None
        total=counts.get('tangent4',0)+counts.get('tangent6',0)+counts.get('e18',0)+counts['spin-high']+counts['ring']
        assert total=={21:33,22:17}[n]
        print('rank',n,'leaves',total,'calculations',len(W))
        for k,v in stats.items():print(k,len(v),'min energy x 10^9',min(v))
if __name__=='__main__':main()
