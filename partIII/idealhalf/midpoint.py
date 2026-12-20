"""D21+A1 and D22+A1, minimal isolated cusp. Exact arithmetic only."""
from top import Path,json,F,e,lin,mul,summ,sub,dot,up
if not __debug__:raise RuntimeError('Enable assertions')
def geometry():
    # Distances on the left D20, and on the unit square on the right.
    # Coordinates in horizontal units 1/sqrt(2).
    def sq(x):return F(dot(x,x),2)
    def dist(x,y):return sq(sub(x,y))
    o=mul(0,e[0])
    w=[summ(e[:j])if j else o for j in range(21)]
    left=[o,mul(2,e[0]),w[20],sub(w[20],mul(2,e[19]))]
    centers=left+w[2:19]+[mul(F(1,2),summ([a,b]))for i,a in enumerate(left)for b in left[:i]]
    assert min(max(dist(x,w[j])for j in [2,7])for x in centers)>=F(3,4)
    assert dist(w[2],w[7])==F(5,2)
    assert min(dist(w[7],v)for v in left[2:])>=4
    sqr=[o,summ(e[20:22]),sub(e[20],e[21]),mul(2,e[20])]
    old=summ([left[-1],sqr[-1]])
    for y in left[:2]:
        for z in sqr:
            D=dist(summ([y,z]),old)
            assert D in [10,11,12]
            if D==12:assert dist(z,sqr[-1])==2 and dist(y,w[7])+2>=4
    print('D20 endpoint and square distances verified')
def check(N,weights):
    one,u=e[:2]
    a=mul(F(1,2),sub(one,u))
    C=mul(2,summ([one,u]))
    B=lin((3,one),(1,u),(-2,e[2]))
    V={j:lin((1,C),(F(j,2),a),(-1,summ(e[2:j+2])))for j in range(2,N+1)}
    Yplus=V[N]
    Yminus=lin((1,Yplus),(2,e[N+1]))
    T=[mul(-1,u)]+[sub(e[j+1],e[j])for j in range(2,N+1)]
    T.extend([mul(-1,summ(e[N:N+2])),sub(summ(e[1:4]),one),sub(V[8],one),
              lin((1,B),(2,a),(-2*up(2),one))])
    assert len(T)==N+4
    def tests():
        yield '8',T,lin((10-N,a),(N-9,V[8]),(2,Yplus),(-2*up(2),one))
        if N==21:
            cases=[('12small',12,T+[lin((1,Yplus),(F(13,20),a),(-2*up(F(13,20)),one))]),
                   ('12other',12,T+[lin((1,V[19]),(F(7,20),a),(-2*up(F(7,20)),one))]),('16',16,T)]
        else:
            cases=[('12',12,T+[lin((1,Yplus),(1,a),(-2,one))]),('16',16,T),('20',20,T)]
        for name,m,S in cases:
            L=F(N-m,2)
            yield name,S,lin((2*L-1,V[m]),(1,Yplus),(-L,a))
            for n in range(2,11):
                D=F(m-n,2)
                yield name,S,lin((2-2*L-D,a),((4*L+D)/2-3,V[m]),(2,Yplus),(1,V[n]),(-1,one))
        if N==21:
            M=lin((F(1,2),Yplus),(F(1,2),Yminus),(-F(1,2),a))
            assert M==V[20]
            for n in range(2,11):
                D=F(20-n,2)
                yield 'midpoint',T,lin((2-D,a),(D/2,M),(1,V[n]),(-1,one))
        else:
            for n in range(2,8):
                D=F(20-n,2)
                yield 'square',T,lin((-D,a),(D/2-2,V[20]),(1,Yplus),(1,Yminus),(1,V[n]),(-1,one))
    stats={}
    for (name,S,r),cs in zip(tests(),weights,strict=True):
        assert all(type(t)==int and t>=0 for t in cs)
        w=summ([r]+[mul(F(t,10**8),v)for t,v in zip(cs,S,strict=True)])
        den=w[1]**2+2*dot(w[2:],w[2:])
        assert not any(w[N+2:])and w[0]>0 and w[0]**2>den>0
        stats.setdefault(name,[]).append(w[0]**2/den)
    for k,v in stats.items():
        print('dimension',N+1,k,len(v),'energy x 10^9 floor',min(v)*10**9//1)
    assert len(weights)==(40 if N==21 else 37)
if __name__=='__main__':
    geometry()
    for N,W in zip([21,22],json.loads(Path(__file__).with_suffix('.json').read_text()),strict=True):
        check(N,W)
