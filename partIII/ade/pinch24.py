"""D23+A1 in dimension 24, pure short finite wall. See top24.md."""
from anchor import *
if not __debug__:raise RuntimeError('Enable assertions')
counts=Counter()
def corner(k,H,alpha,beta,rhs):
    lo,hi=Q(H,10**5),Q(H+1,10**5)
    assert Q(15,2)<lo<hi<Q(576,49)*(1-k*k)
    def dn(x):return Q(rt(x),M)
    def up(x):return dn(x)+Q(1,M)
    t,T=dn(Q(17,23)),up(Q(17,23))
    l,L=dn(Q(1,2)),up(Q(1,2))
    s,S=dn(1+lo-k*k),up(1+hi-k*k)
    u,U=dn(lo)/S,up(hi)/s
    r,R=(1+k/S)*l,(1+k/s)*L
    assert 0<r<=R and R*L<1
    y,Y=(u-R*T)/(1-r*l),(U-r*t)/(1-R*L)
    x,X=t-L*Y,T-l*y
    assert 0<x<=X<=Q(alpha,1000) and 0<y<=Y<=Q(beta,1000)
    assert X*X+Y*Y+2*L*X*Y<1
    assert x*x+y*y+2*l*x*y>=1-(1-Q(rhs,1000))**2
    assert J(lo/(1+lo-k*k))>=70*M//100
    print('corner h x 10^5 floor',H,'row x 1000',alpha,beta,rhs)
    return ([(1,alpha*(M//1000)),(2,beta*(M//1000))],rhs*(M//1000))
def gaps():
    result=[]
    for b in (Q(0),Q(1,2)):
        for j,k in ((Q(0),Q(0)),(Q(1,2),Q(0)),(Q(0),Q(1,2))):
            q=j*j+k*k
            def gap(h):
                return rt((Q(15,8)+b*b)*h)-rt(Q(23,16)*(1+h-q))-rt(Q(23,16)*k*k)-int(M*b*j)
            lo=gap(Q(15,2))-2
            hi=gap(Q(576,49)*(1-q))+1
            if b and not j:
                H,alpha,beta,rhs=(842397,437,599,714) if k else (755554,391,664,798)
                point=0 if k else M//2
                assert (-M if k else 0)<lo<point<hi<(M//2 if k else M)
                assert gap(Q(H,10**5))+1<point<gap(Q(H+1,10**5))-2
                result.append(corner(k,H,alpha,beta,rhs))
            else:
                assert hi<0 or 0<lo<=hi<M//2 or M//2<lo<=hi<M
            print('b,j,k',b,j,k,'gap x 10^8',lo,hi)
    assert len(result)==2
    return result
def listwalls(o):
    C=graph(o.F[1])[0]
    assert C[0][0]==C[0][1]==2 and C[1][1]==4
    assert all(C[i][i]>=4 for i in range(1,23))
    actual=set()
    for length in range(1,5):
        for a in combinations(range(23),length):
            if dot(o.F[1],a,a)!=Q(23,8):continue
            for p in [(),(0,)]:
                h=Q(15,8)+Q(len(p),4)
                if not geom(o.F[1],a,h)[2]:continue
                assert any(j==1 and b==(p,a) and g==h for j,b,g,*_ in o.A)
                actual.add((p,a))
    assert actual=={(p,(i,))for p in [(),(0,)] for i in [21,22]}
    print('simple finite walls of D norm squared 23/8:',len(actual))
def watch(F,A,K,Y,L,label):
    if leaf(F,A,K,Y,L,label):return True
    bad=[i for i in range(20)if not estimate(F,A,K,Y,L,Q(i,60),Q(i+1,60))]
    if 14 in bad:
        assert set(bad)<={14,15}
        assert any(A[k][2]==1 and not A[k][1][0]for k in K)
        assert estimate(F,A,K,Y,L,Q(1,4),Q(1,4))
        counts['quarter']+=1
        return True
    B=Q(2,15)
    assert bad==[7,8] and len(K)==1
    k=K[0]
    assert A[k][1][1]in [(21,),(22,)]
    assert A[k][2]==Q(15,8)+Q(len(A[k][1][0]),4)
    C=graph(F[1])[0]
    seen=set(A[k][3][1][2])
    assert not {0,1}&seen
    y=list(Y[1])
    for i in range(1,len(y)):
        if i not in seen:
            s=1 if C[i][i]>=Q(15,2) else Q(1,4)
            y[i]=max(y[i],min(J(Q(15,17)),M-rt(s/C[i][i])-1))
    if estimate(F,A,K,(Y[0],tuple(y)),L,B,B):
        counts['updated']+=1
        return True
    assert not A[k][1][0]
    high=y.copy()
    high[0]=M-rt(B)-1
    assert estimate(F,A,K,(Y[0],tuple(high)),L,B,B)
    yy=y.copy()
    yy[0]=max(yy[0],J(Q(17,23)))
    yy[1]=max(yy[1],70*M//100)
    assert all(fused(F,A,K,(Y[0],tuple(yy)),L,[row])for row in corners)
    y[0]=max(y[0],J(Q(15,23)))
    y[1]=max(y[1],3*M//4)
    val=dual(F[1],tuple(y),tuple(L[1]))+J(Q(2,17))**2//M
    print('first two directions',A[k][1],'energy x 10^8',val)
    assert val>=M
    counts['endpoint']+=1
    return True
def check():
    global corners
    corners=gaps()
    F=decode('D23+A1')
    o=System(F);o.info();listwalls(o)
    assert o.close('isolated',leaf=watch)
    print('closed',o.nodes,counts)
    assert counts==Counter(quarter=3,updated=2,endpoint=2)
if __name__=='__main__':check()
