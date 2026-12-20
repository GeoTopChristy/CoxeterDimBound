"""D23+A1 at a finite maximum, last ideal case in dimension 24."""
from top import Path,json,F,e,lin,mul,summ,sub,dot,up
if not __debug__:raise RuntimeError('Enable assertions')
def ideal():
    weights=json.loads(Path(__file__).with_suffix('.json').read_text())
    one,u=e[:2]
    a=mul(F(1,2),sub(one,u))
    C=mul(2,summ([one,u]))
    B=lin((3,one),(1,u),(-2,e[2]))
    V={j:lin((1,C),(F(j,2),a),(-1,summ(e[2:j+2])))for j in range(2,24)}
    V[0]=C
    V[1]=B
    T=[mul(-1,u)]+[sub(e[j+1],e[j])for j in range(2,24)]
    T.extend([mul(-1,summ(e[23:25])),sub(summ(e[1:4]),one),sub(V[8],one),
              lin((1,B),(2,a),(-2*up(2),one))])
    assert len(T)==27
    def eight():
        L=F(15,2)
        for b,i,f in [(1,1,F(1,3)),(2,0,F(1,4))]+[(j,j-1,F(2,9-j))for j in range(4,9)]+[(0,2,F(1,3))]:
            D=F(8-i,2) if i!=1 else F(4)
            c=1 if b in [7,8]else F(2,3)
            yield lin((2-L-f*D,a),((L+f*f*D)/2-1-f,V[8]),(1,V[23]),(f,V[i]),(-c,one))
    def tests():
        yield '8',lin((-13,a),(14,V[8]),(2,V[23]),(-2*up(2),one))
        for name,m,h in [('12',12,2),('16',16,2),('20',20,2),('20unit',20,1)]:
            L=F(23-m,2)
            if h>1:yield name,lin((h*L-1,V[m]),(1,V[23]),(-L,a))
            for n in range(2,6 if h==1 else 11):
                D=F(m-n,2)
                yield name,lin((2-h*L-D,a),((h*h*L+D)/2-h-1,V[m]),(h,V[23]),(1,V[n]),(-1,one))
    stats={}
    for (name,r),ws in zip(tests(),weights,strict=True):
        rows=[T]if len(ws)==1 else [T+[c]for c in eight()]
        if name=='8':assert len(ws)==1
        for S,cs in zip(rows,ws,strict=True):
            assert all(type(t)==int and t>=0 for t in cs)
            w=summ([r]+[mul(F(t,10**8),v)for t,v in zip(cs,S,strict=True)])
            den=w[1]**2+2*dot(w[2:],w[2:])
            assert w[-1]==0 and w[0]>0 and w[0]**2>den>0
            stats.setdefault(name,[]).append(w[0]**2/den)
    for name,L in stats.items():
        print(name,len(L),'energy x 10^9 floor',min(L)*10**9//1)
    assert sum(map(len,stats.values()))==56
if __name__=='__main__':ideal()
