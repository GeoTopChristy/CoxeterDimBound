"""D20 and B20 at remote endpoints. Cross-check each final linear functional."""
import flint,reedcheck as rc
from frame24 import dot,dist,dual,chain,right
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
import json
if not __debug__:raise RuntimeError('Keep assertions enabled.')
def remote(spin):
    n=20
    old=[[-1,-1]+[0]*18]+chain(n)
    W=dual(old)
    c=[0]*19+[2] if spin else [0]*18+[1,1]
    R2=dot(c,c)
    assert R2==1+int(spin)
    m=[-dot(c,w)for w in W]
    assert m==[1,1]+[2]*17+[1+int(spin)]
    assert all(sum(v[i]*t for v,t in zip(old,m))+c[i]==0 for i in range(n))
    V=[[-x/a for x in w] for a,w in zip(m,W)]+[[0]*n]
    assert all(dot(c,v)==1 for v in V[:-1])
    for j in range(4,9):
        assert V[j]==[0]*j+[1]*(20-j)
        if j>4:assert dist(V[j-1],V[j])==Q(1,2)
    assert dist(V[4],V[8])==2
    leaf=[0,1,20]if spin else [0,1,19,20]
    assert all(max(dist(V[j],V[k])for j in (4,8))>=4 for k in leaf)
    assert all(max(dist(V[j],y)for j in (4,8))>=1 for y in V)
    for i,k in combinations(leaf,2):
        mid=[(Q(a)+b)/2 for a,b in zip(V[i],V[k])]
        assert max(dist(V[j],mid)for j in (4,8))>=1
    print('remote',('B'if spin else 'D')+str(n),'center norm squared',R2,'marks and distances checked')
def projections(t):
    right(t,4)
    roots=chain(4)+[[0,0,int(t=='D'),1]]
    U=dual(roots)
    cases=[]
    for i,(v,a) in enumerate(zip(U,roots)):
        d=dot(v,v)*dot(a,a)
        assert d in (2,4,6)
        for merge in (0,1):
            if merge and d!=2 or d>4:continue
            # At gamma=0, C-P has right coordinates v/v[0] (in array units).
            q=[Q(x,v[0])for x in v]
            R2=dot(q,q)*(1+merge)
            if merge and dot(q,q)>1:
                assert i>=2
                cases.append('outside')
            elif i==0:
                assert all(dot(q,[1,1,1,s])==Q(1,2)for s in (1,-1))
                cases.append('far')
            elif i==1:
                assert q==[1,1,0,0] and R2==1
                cases.append('second')
            else:
                assert R2==2 and q[:3]==[1]*3 and abs(q[3])==1
                cases.append('spin')
    assert Counter(cases)==Counter(far=2,second=1,spin=1 if t=='B'else 2,outside=0 if t=='B'else 2)
    assert (Q(1707,500)-2)**2<2
    print(t,sorted(cases))
def finalrows(f,g):
    if g=='4+10':
        # M_{u,j}=1+j/2+u^2+(3/2-j/4+u-u^2/2)X2-X_{j+2}-2u X1
        for tag,u,j,t,b in [('width2',Q(2),6,0,1),('widthlarge',Q(1207,500),2,4,4)]:
            assert u==2 or (u-1)**2<2
            co={1:2*u,2:Q(j,4)-Q(3,2)-u+u*u/2+Q(t,2),j+2:Q(1)}
            v=tuple((k,-((-x*10**9)//1))for k,x in co.items() if x)
            yield tag,(v,(1+Q(j,2)+u*u+t-b)*10**9//1)
        return
    yield '8',rc.direct(f,'c4',8,20,2,0,2)
    if not f.B:yield 'spin8',rc.direct(f,'c4',12,13,Q(42,5),0,4)
    for j in [-1,4,5,6,7,8]:yield '12',rc.direct(f,'c4',12,20,2,j,0)
    for q in range(4,9):
        for j in range(4,9):
            yield 'step17',rc.direct(f,'c4',16,17,Q(1707,500),j,0)
            yield 'step20',rc.direct(f,'c4',16,20,2,j,0)
            for d in ([22] if f.B else [21,22]):
                # coefficient of M_{1,20} is (20-j)/4 - 1
                k=Q(16-j,4)
                r={1:2*(1+k),2:-(2-Q(j,4))+3*k+Q(j-16,4),j+2:1,d:k}
                rhs=Q(j,2)+2+12*k+Q(j-16,2)-1
                assert all((x*10**9)%1==0 for x in r.values())
                yield 'leaf'+str(d),(tuple((m,int(x*10**9))for m,x in r.items()if x),int(rhs*10**9))
        if f.B:
            for j in range(4,9):
                yield 'derivative',at18(j,0)
                yield 'large',at18(j,2)
            for j in [2,3]:yield 'unit',at18(j,1)
def at18(j,u):
    # At l=0 replace M by the affine functional directly.
    def V(i):return {0:1+Q(i,2),2:Q(3,2)-Q(i,4),i+2:-1}
    a={0:1,2:Q(-1,2)}
    m=Q(18-j,2)
    P=V(18)
    B=rc.add((2,a),(2,V(19)),(-2,P),(-1,a),(1,P))
    if u:
        s=rc.add((1,B),(u,V(j)),(-u,P),(-u*m,a),(m*u*u/2,P))
    else:s=rc.add((2*m,P),(-1,B))
    return tuple((k,int(-c*10**9))for k,c in sorted(s.items())if k and c),int((s[0]-u)*10**9)
def branchB():
    # The coordinates of vectors are given in array units (divide by sqrt(2)).
    assert Q(2,9)>Q(4,9)-Q(1,4)
    assert Q(2*14,32)>Q(3,4)
    assert Q(1,2)<Q(5,8)and Q(5,8)**2<Q(1,2)<Q(3,4)**2
    assert Q(9,32)>Q(1,4) and Q(9,32)<Q(1,2)
    # Four vertices of the rank 3 right simplex. y,z are array coordinates,
    # t is the ordinary interval coordinate. The wall inequalities are
    # 0 <= z <= y, 0 <= t, t+(y+z)/2 <= 1.
    for y,z,t in [(0,0,0),(2,0,0),(1,1,0),(0,0,1)]:
        assert Q(z*z,2)<=Q(1,2) and (1-t-Q(y+z,2))**2/2<=Q(1,2)
    assert Q(3,2)+3>4
    # Round-trip near-leaf centers of radius 2.
    for b in (0,1):
        base=[1]*18+[0,0]
        c=[2*b-1]+[-1]*17+[2,0]
        assert dot(c,c)==11
        R=Q(4,7)
        U=[a+Q(2,7)*v for a,v in zip(base,c)]
        contact=(1+dist(U,[2]+[0]*19)-R**2-4)/(4*R)
        assert contact==[Q(7,8),Q(5,8)][b]
    assert Q(3,4)<Q(7,8)**2<Q(81,100)
    print('right simplex, small spheres and both radius-2 contacts checked')
def main():
    for t in 'BD':projections(t)
    branchB()
    remote(False)
    remote(True)
    data=json.loads((flint.root/'flint.json').read_text())
    floor=Q(2)
    num=0
    for f,g,Y in flint.records():
        assert len(Y)==1
        for (a,L),(b,last),w in zip(flint.test(f,g,Y[0]),finalrows(f,g),data.pop(f.kind+':'+g),strict=True):
            assert a==b and L[-1]==last,(a,b,L[-1],last)
            if a=='unit':assert L[-2]==rc.direct(f,'c4',12,13,2,4,0)
            floor=min(floor,rc.energy(f,L,w))
            num+=1
    assert floor>1 and not data and num==468
    print(num,'final rows and orthogonal energies, margin ppb',int((floor-1)*10**9))
if __name__=='__main__':main()
