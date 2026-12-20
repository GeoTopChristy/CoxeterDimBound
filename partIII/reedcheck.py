"""Coordinate and arithmetic cross-check for reed.py. No solver."""
from math import isqrt
from fractions import Fraction as F
from collections import Counter
from itertools import product
import json
import reed
if not __debug__:raise RuntimeError('Keep assertions enabled.')
def geometry():
    # Work in the D3 block in ordinary coordinates multiplied by sqrt(2).
    vec=[(2,0,0),(1,1,-1),(1,1,1)]
    D=[[F(sum(x*y for x,y in zip(a,b)),2) for a in vec] for b in vec]
    assert D==[[2,1,1],[1,F(3,2),F(1,2)],[1,F(1,2),F(3,2)]]
    ps=[b for b in product(range(2),repeat=3)if sum(b)>=2 and
        sum(D[i][j]*b[i]*b[j]for i in range(3)for j in range(3))<=4]
    assert ps==[(0,1,1)]
    assert (3+F(22361,10000))/8<F(2,3)<F(3,4)
    # A3 at the central vertex. Distinct chamber directions are acute.
    K=[[2,-1,0],[-1,2,-1],[0,-1,2]]
    I=[[F(min(i,j)*(4-max(i,j)),2)for j in range(1,4)] for i in range(1,4)]
    assert [[sum(K[i][k]*I[k][j]for k in range(3))for j in range(3)]for i in range(3)]==[[2,0,0],[0,2,0],[0,0,2]]
    assert min(I[i][i]for i in range(3))==F(3,2)
    assert F(5,2)+min(I[i][i]for i in range(3))>=4
    # Small radius, multiple contacts.
    assert F(1,8)+F(1,4)==F(3,8) and (1+F(7,10))**2>F(8,3)
    assert F(4,9)-F(1,4)<F(2,9)
    for j in [4,5]:
        assert F((j-1)*(15-j),28)>1
        assert 0<(F(16-j,2)-5)/4<F(1,2)
    assert 4-F(5,2)-F(4,3)==F(1,6)
    # G2 contact exclusions. The positive roots of 2x^2=1, 4x^2=3,
    # 4x^2-2x-1=0 are isolated without binary floating point.
    a,b,c=F(70710,100000),F(80901,100000),F(86602,100000)
    d=F(1,100000)
    assert a*a<F(1,2)<(a+d)**2 and c*c<F(3,4)<(c+d)**2
    assert 4*b*b-2*b<1<4*(b+d)**2-2*(b+d)
    for g,s,l,u in [(F(1,2),c,0,F(1,2)),(a,1,0,F(1,2)),(a,c,F(1,2),a),
                    (b,1,F(1,2),a),(b,c,a+d,b),(c,1,a+d,b)]:
        assert l<2*g-s-d and 2*(g+d)-s<u
    assert 8*F(9,10)**3-4*F(9,10)**2-4*F(9,10)+1<0
    assert 4*(F(1,2)+2*F(4,5))==F(42,5)
    print('D3 duals, A3 loss, two-point bounds and G2 contact gaps checked')
def sqrtbound(q,up=True):
    q=F(q)
    step=10**14
    m=isqrt(q.numerator*step**2//q.denominator)
    if up and m*m<q*step**2:m+=1
    return F(m,step)
def add(*terms):
    res=Counter()
    for c,p in terms:
        for i,x in p.items():res[i]+=F(c)*x
    return res
def direct(f,z,i,k,h,j,t,extra=0):
    four=z=='c4'
    l=int(four)
    s=1 if four else F(3,2)
    a={0:1,2 if four else 3:F(-1,2)}
    def V(j,r=l):
        if four:
            v={0:1+F(j,2)+r,2:F(3+r,2)-F(j,4),1:-2*r}
        else:
            p=2-r
            L=F(j,2)+F(p*p,3)
            v={0:L+F(2,3),3:F(4+p*p,3)-L/2}
            if p:v[p]=-p
        m=j+(2 if four else 3)
        if m==22 and not f.B:v[21]=v[22]=F(-1,2)
        else:v[m]=-1
        return v
    P=V(i)
    form=add((2,a))
    def shift(form,v,u,d):
        return add((1,form),(u,v),(-u*d,a),(F(u*u,2)*d-u,P))
    derivative=(j==-1)
    if derivative:
        L=F(k-i,2)
        form=add((h*L-1,P),(1,V(k)),(-L,a))
        j=0
    else:form=shift(form,V(k),h,F(k-i,2))
    if j:form=shift(form,V(j),1,F(i-j,2))
    if extra:form=shift(form,V(i,extra),F(9,5)if extra==1 else 1,1 if extra==1 else F(4,3))
    form=add((1,form),(F(t,2),P))
    b=form[0]*sqrtbound(s,form[0]<0)-(2*sqrtbound(t) if t else int(not derivative))
    return tuple((j,-(c*10**9//1))for j,c in sorted(form.items())if c and j),b*10**9//1
def suffixes(f,z,g):
    def move(k,h,j):
        return [direct(f,z,16,k,h,j0,t)for j0,t in [(6,1),(0,4),(j,0)]]
    if z=='c4':
        yield '8',[direct(f,z,8,20,2,0,2)]
        yield 'special',[direct(f,z,12,13,F(42,5),0,4)]
        for j in range(6):
            R=[direct(f,z,12,20,2,0,4),direct(f,z,12,20,2,6,1)]
            R.append(direct(f,z,12,20,2,j+3 if j else -1,0))
            yield '12',R
    for q in range(4,9):
        k0=20 if z=='c4'else 19
        pre=[direct(f,z,12,k0,1,6,1),direct(f,z,12,k0,1,q,0)]
        if z=='c4' or f.B or len(g.split('+'))==3 and g.endswith('/6'):
            for j in range(4,9):yield 'first',pre+move(17,2,j)
        else:
            for k,h,key in [(19,2,'far'),(17,4,'large'),(17,2,'pair')]:
                for j in range(4,6 if key=='pair'else 9):
                    yield key,pre+move(k,h,j)
            for j in range(6,9):
                yield 'tall',pre+move(17,2,j)+[direct(f,z,16,17,2,j,0,1)]
                yield 'short',pre+move(17,2,j)+[direct(f,z,16,17,2,5,F(1,6),2)]
def energy(f,L,W):
    # Standard orthonormal basis, no Gram or exact() call.
    c=[0]*22
    r=0
    for i,w in W:
        assert type(i)==type(w)==int and 0<=i<len(L) and w>=0
        v,b=L[i]
        r+=w*b
        for j,x in v:
            assert 1<=j<=22
            if not f.B and j==21:c[-1]-=w*x
            for m in range(j):c[m]+=w*x
    return F(r,10**17)-F(sum(x*x for x in c),2*10**34)
def main():
    geometry()
    data=json.loads((reed.root/'reed.json').read_text())
    cnt=check=0
    floor=F(2)
    for f,z,g,X,Y in reed.ctrial():
        assert len(X)==1
        key=f.kind+':'+g
        for (a,L),(b,R),w in zip(reed.cases(f,z,g,X[0],Y),suffixes(f,z,g),data.pop(key),strict=True):
            assert a==b
            assert L[-len(R):]==R,(a,g,L[-len(R):],R)
            floor=min(floor,energy(f,L,w))
            cnt+=1
            check+=len(R)
    assert not data and cnt==411 and floor>1
    print('certificates',cnt,'recomputed row occurrences',check,'energy margin in parts per billion',int((floor-1)*10**9))
if __name__=='__main__':main()

