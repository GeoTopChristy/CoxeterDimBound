"""Connected maximal affine cusps, n=22,23. Exact weighted squared distances."""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError('Use ordinary Python with assertions.')
def sep(i,j):
    if i==j:return Q(0)
    i,j=sorted((i,j))
    return Q(2) if j==1 else Q(j-(i if i>=2 else 0),2)
def cap_test(s,u):
    # f(sqrt(s)) < u
    assert 16*s < (s+u)**2
def apart(L,u,v):
    assert L-u-v>0 and (L-u-v)**2>4*u*v
def arithmetic():
    assert Q(21*23,6*22)>Q(3657,1000)
    assert 2*2**2<Q(2829,1000)**2
    cap_test(Q(2),Q(3657,1000))
    cap_test(Q(1,2),Q(2329,1000))
    cap_test(Q(1,6),Q(147,100))
    cap_test(Q(19,81),Q(7,4))
    cap_test(Q(69,100)**2,Q(23,10))
    cap_test(Q(10,17),Q(5,2))
    assert Q(69,100)**2>Q(47,100)
    # cos(pi/7) is above .9; cos(pi/5)^(-2) in (1.5, 1.53).
    x=Q(9,10)
    assert 8*x**3-4*x*x-4*x+1<0
    assert Q(2236,1000)**2<5<Q(2237,1000)**2
    assert Q(3,2)<6-2*Q(2237,1000)<6-2*Q(2236,1000)<Q(153,100)
    # D
    assert 4*Q(5,2)==10
    apart(Q(9),Q(5,2),Q(7,4))
    apart(Q(17,2),Q(5,2),Q(147,100))
    r,s=Q(31,40),Q(22,25)
    assert 4*r-r*r<Q(5,2) and 4*s-s*s<Q(11,4) and r*r+s*s+r*s>2
    # B
    apart(Q(21,2),Q(2829,1000),Q(2329,1000))
    apart(Q(10),Q(5,2),Q(2329,1000))
    apart(Q(19,2),Q(2743,1000),Q(2))
    print('Basic bounds and separations: OK')
def check(N,label,weights):
    # row (positive multiplier, upper bound, array of pairs (point, coefficient))
    a=[Q(0)]*(N+1)
    U=Q(0)
    for w,u,terms in weights:
        assert w>0
        U+=w*u
        for i,c in terms:
            assert c>0 and 0<=i<=N
            a[i]+=w*c
    z=sum(a)
    gap=(sum(a[i]*a[j]*sep(i,j)for i in range(N+1)for j in range(i))/z-U)/z
    assert gap>0,(N,label,gap)
    print('B',N,label,'gap >',int(gap*10**8),'/10^8')
    return gap
def one(i,b,w):
    return (Q(w),Q(b),[(i,Q(1))])
def wide(i,j,w):
    L=sep(i,j)
    return (Q(w)/(1+L),3+L,[(i,L),(j,Q(1))])
def diagram(t,r):
    # squared positive null labels plus finite edge labels
    if t=='F':
        assert r==4
        marks=[1,4,9,8,2]
        edges=[(j,j+1,m)for j,m in enumerate([3,3,4,3])]
    elif t=='C':
        marks=[1]+[2]*(r-1)+[1]
        edges=[(j,j+1,4 if j in (0,r-1)else 3)for j in range(r)]
    else:
        assert t in 'BD'
        marks=[1,1]+[4]*(r-3)+([4,2] if t=='B' else [1,1])
        edges=[(0,2,3),(1,2,3)]+[(j,j+1,3)for j in range(2,r-1)]
        edges.append((r-1,r,4) if t=='B' else (r-2,r,3))
    from math import isqrt
    rows=[0]*(r+1)
    for i,j,m in edges:
        v=marks[i]*marks[j]*(m-2)
        k=isqrt(v)
        assert k*k==v
        rows[i]+=k;rows[j]+=k
    assert rows==[2*w for w in marks]
    return marks
def attachments():
    # Check inverse-diagonal claims from a tridiagonal path or end-fork.
    for r in range(9,23):
        for t in ('B','D'):
            # diagonal conjugation by (1,...,1, sqrt(2)) on the short B root
            d=[1]*(r-1)+[2 if t=='B' else 1]
            M=[[Q(d[i]if i==j else 0)for j in range(r)]for i in range(r)]
            for i in range(1,r):
                j=i-2 if i==r-1 and t=='D' else i-1
                M[j][i]=M[i][j]=-Q(1 if d[i]==1 else 2,2)
            for i,row in enumerate(M):row.extend(Q(i==j)for j in range(r))
            for i in range(r):
                x=M[i][i];assert x>0
                M[i]=[a/x for a in M[i]]
                for j in range(r):
                    if i!=j and M[j][i]:
                        M[j]=[a-M[j][i]*b for a,b in zip(M[j],M[i])]
            diag=[M[i][r+i]*d[i]for i in range(r)]
            assert diag==([2*j for j in range(1,r)]+[r] if t=='B' else
                          [2*j for j in range(1,r-1)]+[Q(r,2)]*2)
            assert all(M[i][r+j]>0 for i in range(r)for j in range(r))
    for r in range(4,23):
        for t in 'BCD':diagram(t,r)
    diagram('F',4)
    print('Affine null vectors, finite inverse diagonals and positivity: OK')
def verify(N):
    D=Q(2329,1000);B=Q(2829,1000);Y=Q(3657,1000)
    def right(k,u,v,w):
        Z=[one(N-2*k,2,u),one(N-2*k+1,D,v)]
        if k==2:Z.append(one(N,Y,w))
        return Z
    for k in (1,2):
        def engine(tag,a,u,v,w):
            return check(N,'Y'+str(k)+'_'+tag,a+right(k,u,v,w))
        yield engine('W2',[one(2,'1.75',517)],310,150,57)
        yield engine('W3',[one(3,'1.47',538)],291,114,57)
        yield engine('low',[one(0,3,70),one(1,'2.30',420)],338,114,57)
        yield engine('pair',[one(0,'2.5',250),one(1,'2.5',250)],328,114,57)
        if k==1 or N==22:yield engine('unit',[one(2,2,500)],328,150,57)
        if k==1:yield engine('sqrt2',[one(1,B,293),one(4,2,207)],328,172,0)
    if N==21:
        yield check(N,'unit_L2',[one(17,2,257),one(18,D,111)]+[wide(2,N,631)])
        for i in (17,13):
            yield check(N,'unit_R'+str(i),[one(2,2,358),wide(i,0,195),wide(i,1,195)]+right(2,80,114,57))
    for i in (N-4,N-8):
        yield check(N,'sqrt2_R'+str(i),[one(1,B,264),one(4,2,63),wide(i,0,432)]+right(2,69,114,57))
    for i in ([4]if N==21 else [4,8]):
        yield check(N,'sqrt2_L'+str(i),[one(1,B,259),wide(i,N,419)]+right(2,206,114,1))
    for i,j in [(N-10,6 if N==21 else 10)]+([(N-10,4)]if N==21 else []):
        # centers of two unit balls
        c=(sep(i,j)-2)/2
        assert c<Q(0) or 0<c<Q(1,2) or Q(1,2)<c and 2*c*c>1 and c<Q(4,5)
        print('Forbidden unit contact',i,j,c)
if __name__=='__main__':
    arithmetic()
    attachments()
    gaps=[x for N in [21,22] for x in verify(N)]
    print('Verified',len(gaps),'variance certificates. Minimum exact gap',min(gaps))
