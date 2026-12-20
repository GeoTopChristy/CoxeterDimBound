"""The ordinary labels of D21+A1 and D22+A1."""
from short import Q,M,d,decode,dual,graph,scale,rem,Path,json,J
from anchor import leaf,estimate
if not __debug__:raise RuntimeError('Enable assertions')
weights=json.loads(Path(__file__).with_suffix('.json').read_text())
assert len(weights)==11
counts=[]
def verify(N,Y,L,key):
    one,u=d.e[:2]
    X=[None]+[d.summ(d.e[2:2+i]) for i in range(1,N-1)]
    X.extend([d.lin((Q(1,2),d.summ(d.e[2:N+1])),(Q(k,2),d.e[N+1]))for k in [-1,1]])
    D=[None]+[Q(2*i)for i in range(1,N-1)]+[Q(N,2)]*2
    dx=[None]+[d.mul(d.up(1/D[j]),X[j])for j in range(1,N+1)]
    G,edges,*_=graph(decode('D%d'%N)[0])
    assert edges==[(i,i+1)for i in range(N-2)]+[(N-3,N-1)]
    assert all(2*d.dot(X[i+1],X[j+1])==G[i][j]for i in range(N)for j in range(N))
    T=[d.lin((Q(y,M),one),(-1,v))for y,v in zip(Y,dx[1:],strict=True)]
    T.extend(d.lin((Q(y,M),one),(-Q(1,2),dx[i+1]),(-Q(1,2),dx[j+1]))for y,(i,j)in zip(L,edges,strict=True))
    if key==0:
        # P=-(omega8-8/13 omega13)-(omega14-omega13)-2e
        P=d.lin((1,X[8]),(-Q(21,13),X[13]),(1,X[14]),(2,u))
        size=2*d.dot(P[2:],P[2:])+P[1]**2
        assert size==Q(80,13)+2+4
        a=d.lin((d.down(26)/2,one),(-Q(1,2),X[13]))
        T+=[d.lin((Q(34543,100000),one),(-1,u)),
            d.lin((4*d.down(Q(1,26))-4,one),(size+4-Q(2,13),a),(-2,P))]
    elif key==7:
        T.append(d.lin((Q(3354,10000),one),(-1,u)))
    elif key>=8:
        a=d.lin((d.down(Q(1,2)),one),(-Q(1,2),X[1]))
        T+=[d.lin((Q(317837,10**6),one),(-1,u)),
            d.lin((2*d.down(2)-1,one),(8,a),(-1,X[9]),(1,X[1]),(-2*d.up(6),u))]
    else:
        h=Q(17,5) if key%2==1 else Q(0)
        r=2 if h else 1
        P=d.lin((1,X[21]),(-Q(1,2),X[1]),(h,u))
        assert 2*d.dot(P[2:],P[2:])==10
        a=d.lin((d.down(Q(1,2)),one),(-Q(1,2),X[1]))
        c=Q(317837,10**6)if h else Q(41421,10**5)
        T+=[d.lin((c,one),(-1,u)),
            d.lin((2*d.down(2)-2*r,one),(10+h*h+r*r-2,a),(-2,P))]
    assert all(type(c)==int and c>=0 and type(i)==int and 0<=i<len(T)for i,c in weights[key])
    v=d.summ(d.mul(c,T[i])for i,c in weights[key])
    den=v[1]**2+2*d.dot(v[2:],v[2:])
    assert v[0]>0 and v[0]**2>den>0
    print(N,key,'energy x 10^9 floor',v[0]**2*10**9//den)
    counts.append(key)
def watch(F,A,K,Y,L,label):
    if leaf(F,A,K,Y,L,label):return True
    N=F[1][0]
    base=dual(F[1],Y[1],tuple(L[1]))
    assert base>M*3//4
    if len(K)==1:
        k=K[0]
        assert A[k][1]in [((),(N-2,)),((),(N-1,))] and A[k][2]==Q(N-8,8)
        assert base+J(Q(1,2))**2//M>M
        bad=[i for i in range(20,60)if not estimate(F,A,K,Y,L,Q(i,60),Q(i+1,60))]
        assert bad and min(bad)>=34 and max(bad)<=42
        assert Q(34,60)*Q(N-8,8)>Q(1,4)
        assert J(Q(8,N))>=(34543000 if N==21 else 33540000)
        if N==21:
            # alpha=sqrt(26)/2, gamma=B alpha-sqrt(1+B^2)
            assert d.down(Q(26*34,240))-d.up(Q(103,60))>Q(1,2)
            assert d.up(Q(26*43,240))-d.down(Q(94,60))<1
        verify(N,Y[1],L[1],0 if N==21 else 7)
    else:
        assert N==21
        assert all(A[k][1][0]==() and len(A[k][1][1])==1 and
                   A[k][2]==Q(A[k][1][1][0]-1,2)for k in K)
        supp=tuple(sorted(A[k][1][1][0]for k in K))
        index={(2,17):1,(2,10):3,(2,10,17):5}[supp]
        assert J(Q(1,3))>=31783700 and J(Q(1,2))>=41421000
        assert d.down(Q(3,2))>Q(6,5)
        for t in [index,index+1,8+(index-1)//2]:verify(N,Y[1],L[1],t)
    return True
if __name__=='__main__':
    for N in [21,22]:rem('D%d+A1'%N,'ordinary',watch)
    assert sorted(counts)==[0,0,1,2,3,4,5,6,7,7,8,9,10]

