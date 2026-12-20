"""Reconstruct the cusp factors from root vectors alone. No project imports."""
from fractions import Fraction as Q
from itertools import combinations
if not __debug__:raise RuntimeError("Keep assertions enabled")
# Coordinate tuples for vectors divided by sqrt(2).
def dot(x,y):
    assert len(x)==len(y)
    return Q(sum(a*b for a,b in zip(x,y)),2)
def dist(x,y):
    v=[a-b for a,b in zip(x,y)]
    return dot(v,v)
def dual(R):
    n=len(R)
    A=[list(map(Q,r))+[Q(2*int(i==j))for j in range(n)]for i,r in enumerate(R)]
    for i in range(n):
        k=next(k for k in range(i,n)if A[k][i])
        A[i],A[k]=A[k],A[i]
        a=A[i][i]
        A[i]=[t/a for t in A[i]]
        for j in range(n):
            if j==i:continue
            a=A[j][i]
            if a:A[j]=[s-a*t for s,t in zip(A[j],A[i])]
    W=[list(row)for row in zip(*(r[n:]for r in A))]
    assert all(dot(x,y)==int(i==j)for i,x in enumerate(R)for j,y in enumerate(W))
    return W
def chain(n):
    return [[int(j==i)-int(j==i+1)for j in range(n)]for i in range(n-1)]
def left(n):
    R=[[-1,-1]+[0]*(n-2)]+chain(n)
    W=dual(R)
    radius=2 if n==8 else 1
    c=[Q(1,2)]*8 if n==8 else [0]*(n-2)+[1,1]
    assert dot(c,c)==1 and [dot(c,x)for x in R]==[-Q(int(i==(0 if n==8 else n-2)),2)for i in range(n)]
    m=[-radius*dot(c,x)for x in W]+[radius]
    assert min(m)==1 and all(sum(m[j]*x[k]for j,x in enumerate(R+[c]))==0 for k in range(n))
    V=[[-a/m[i]for a in w]for i,w in enumerate(W)]+[[0]*n]
    assert all(dot(c,x)==Q(1,radius)for x in V[:-1])
    assert all(dot(x,r)==-Q(int(i==j),m[j])for i,x in enumerate(V)for j,r in enumerate(R))
    leaf=[i for i,z in enumerate(m)if z==1]
    if n==8:
        assert m==[4,3,6,5,4,3,2,1,2] and dist(V[7],V[-1])==2
        print('left E8: marks, height, distance squared 2')
        return
    assert m==[1,1]+[2]*(n-3)+[1,1]
    for j in range(4,9):
        assert V[j]==[0]*j+[1]*(n-j)
        if j>4:assert dist(V[j],V[j-1])==Q(1,2)
    assert dist(V[4],V[8])==2
    assert all(dist(V[6],V[i])>=3 and max(dist(V[j],V[i])for j in (4,8))>=4 for i in leaf)
    assert all(max(dist(V[j],v)for j in (4,8))>=1 for v in V)
    for i,k in combinations(leaf,2):
        y=[Q(a+b,2)for a,b in zip(V[i],V[k])]
        assert all(dist(V[j],y)>=Q(3,2) for j in (4,8))
    print('left D'+str(n)+': marks, five vertices, four leaves, six midpoints')
def right(t,d,interval=False):
    # Final B normal is e_d/sqrt(2) before unit normalization.
    R=chain(d)+[[0]*(d-2)+[int(t=='D'),1]]
    W=dual(R)
    D=[dot(x,x)*dot(r,r)for x,r in zip(W,R)]
    assert D==([2*j for j in range(1,d)]+[d]if t=='B'else [2*j for j in range(1,d-1)]+[Q(d,2)]*2)
    assert min(D)*3>4
    pairs=[]
    for i,j in combinations(range(d),2):
        c=dot(W[i],W[j])
        assert c>0
        # (Di+Dj+2*c*sqrt(ri^2 rj^2))/4 compared with 1.
        a=4-D[i]-D[j]
        delta=4*c*c*dot(R[i],R[i])*dot(R[j],R[j])-a*a
        assert a<0 or delta>=0
        if a>=0 and delta==0:pairs.append((i,j))
    assert pairs==([(1,2)]if t=='D'and d==3 else [])
    # beta^2=1/D. Above label 5, the next value is 3/4.
    assert 5*9<49  # (3+sqrt(5))/8 < 2/3
    def label(x):
        if x==Q(1,4):return 3
        if x==Q(1,2):return 4
        assert x<Q(1,4)or Q(1,4)<x<Q(1,2)or x==Q(2,3)
        return None
    one=[(j,label(1/a))for j,a in enumerate(D)if label(1/a)]
    assert one==[(0,4)]+([]if t=='D'and d==3 else [(1,3)])+(
        [(3,3)]if t=='B'and d==4 else [(d-2,3),(d-1,3)]if t=='D'and d==8 else [(2,4),(3,4)]if t=='D'and d==4 else [])
    if interval:
        assert d in (12,16)and D[0]==2 and min(D[1:])>=4
    # entries are (support, squared multiplier of sum of rational duals, case)
    L=[((i,),dot(R[i],R[i])*(Q(1,4)if k==3 else Q(1,2)),'single')for i,k in one]
    L.extend((p,Q(1,4),'double')for p in pairs)
    if interval:L.append(((0,),Q(1,4),'interval'))
    for S,a,kind in L:
        w=[sum(W[i][j]for i in S)for j in range(d)]
        assert dot(w,w)*a==(Q(1,2)if kind=='interval'else 1)
        # 1/R=2*gamma+sqrt(b), from horizontal projection on old root i.
        assert w[0]>0
        b=w[0]**2*a
        leaf=d>=5 and not(t=='D'and d==8 and S[0]>=6)
        for last in ((1,-1)if t=='D'and leaf else (1,)):
            y=([1]*(d-1)+[last])if leaf else [1]+[0]*(d-1)
            c=dot(w,y)**2*a
            assert dot(w,y)>0
            assert b/c==(1 if leaf and S==(1,) else 4)
            if leaf:
                expected=Q(1)if S==(1,)else Q(1,4)if kind=='interval'else Q(1,2)
                assert c==expected
                if S==(1,):assert w==[2,2]+[0]*(d-2)and a==Q(1,4)
            elif d==8:
                assert c==Q(1,16)and b==Q(1,4)and a==Q(1,4)and abs(w[-1])==1
            else:
                assert d in (3,4)
                assert c==(Q(1,2)if S==(0,)else Q(1,4)if S==(1,)or kind=='double'else Q(1,8))
    return len(L)
def compare():
    # Test both formulas on a basis for (a,A,Vk,Vj).
    # Each identity has degree at most two in h and degree one in each length.
    for mask in (1,2,4,8):
        a,A,Y,B=(Q(int(mask==i))for i in (1,2,4,8))
        for L in (Q(1,2),Q(3)):
            for m in (Q(2),Q(5)):
                for h in map(Q,(0,1,2)):
                    g=2*a+h*(Y-A-a*L)+(B-A-a*m)+A*(h*h*L+m)/2
                    assert g==(2-h*L-m)*a+h*Y+B+(h*h*L/2-h+m/2-1)*A
                    assert (Y-A-a*L)+h*L*A==Y-L*a+(h*L-1)*A
    print('comparison and derivative identities verified')
def main():
    compare()
    for n in (8,12,16,20):left(n)
    tot=0
    for n,r,indices in [(24,23,(8,12,16,20)),(25,24,(8,12,16,20)),(26,24,(8,12)),(26,25,(8,12,16,20))]:
        v=[right(t,r-i,n==26 and r==24)for i in indices for t in ('B','D')]
        tot+=sum(v)
        print(n,r,'right options by step (B,D)',v)
    print('all right options',tot)
if __name__=='__main__':main()
