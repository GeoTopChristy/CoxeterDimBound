"""Check W20 without treating an edge midpoint as an old vertex."""
from fractions import Fraction as F
from math import isqrt
from frame24 import chain,dot,dist,left
from reedcheck import energy,add
import vale,json
if not __debug__:raise RuntimeError('Keep assertions enabled.')
def geometry():
    left(20)
    P=[1]*20+[0]
    ball=[1]*18+[0]*3
    # Old normals are for the chamber x1+x2<=2 and x1>=x2>=...>=x20.
    normals=[[1,1]+[0]*19]+[[-x for x in u]for u in chain(21)]
    c=[a-b for a,b in zip(ball,P)]
    assert dot(c,c)==1
    m=[1,1]+[2]*17+[1]
    assert all(sum(u*v[j]for u,v in zip(m,normals[:20]))+c[j]==0 for j in range(21))
    assert all(dot(a,P)==int(i==0)for i,a in enumerate(normals[:20]))
    for s in (-1,1):
        Y=P[:-1]+[s]
        assert dist(P,Y)==F(1,2)
        assert all(dot(n,[a-b for a,b in zip(Y,P)])==0 for n in normals[:20]+[c])
        for j in range(4,9):
            W=[1]*j+[0]*(21-j)
            assert dist(W,P)==F(20-j,2)
            assert dist(W,Y)==dist(W,P)+dist(P,Y)
    print('W20, W18 and the last coordinate verified')
def direct(single,j):
    # 2a + sum(-2 a(q-P).shift) + |shift|^2*V(P)/2.
    # The last coordinate contribution vanishes in the signed average.
    m=F(20-j,2)
    a={0:1,1:F(-1,2)}
    def V(i):
        v={0:2+F(i,2),1:2-F(i,4),i+1:-1}
        if i==21 and not single:v[21]=v[22]=F(-1,2)
        return v
    P=V(20) if single else add((1,V(21)),(-F(1,2),a))
    Z=add((2,a),(1,V(j)),(-1,P),(-m,a),((m+2)/2,P))
    if single:Z=add((1,Z),(2,V(21)),(-2,P),(-1,a))
    d=10**14
    r=isqrt(d*d//2)
    c=Z[0]
    b=c*F(r+int(c<0),d)-1
    return tuple((i,-(v*10**9//1))for i,v in sorted(Z.items())if i and v),b*10**9//1
def main():
    geometry()
    data=json.loads((vale.root/'vale.json').read_text())
    cnt=0
    v=F(2)
    for f,g,G in vale.records():
        table=iter(data.pop(f.kind+':'+g))
        for X in G:
            for j in range(4,9):
                last=direct(f.B,j)
                assert vale.cap(f,j)==last
                v=min(v,energy(f,X+[last],next(table)))
                cnt+=1
        assert not list(table)
    assert not data and v>1 and cnt==40
    print('certificates',cnt,'minimum margin ppb',int((v-1)*10**9))
if __name__=='__main__':main()
