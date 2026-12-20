"""D24+A1. Exclusion of the pure finite isolated wall, B^2 <= 1/3."""
from anchor import *
def signatures():
    for b in [Q(0),Q(1,2)]:
        for j,k in [(Q(0),Q(0)),(Q(1,2),Q(0)),(Q(0),Q(1,2))]:
            q=j*j+k*k
            upper=Q(576,49)*(1-q)
            def gap(h):
                return (rt((2+b*b)*h)-rt(Q(3,2)*(1+h-q))
                        -rt(Q(3,2)*k*k)-int(M*b*j))
            lo=gap(Q(8))-2
            hi=gap(upper)+1
            assert hi<0 or 0<lo<=hi<M//2 or M//2<lo<=hi<M
            print('contacts b,j,k',b,j,k,'gap x 10^8',lo,hi)
def listwalls(o):
    C=graph(o.F[1])[0]
    assert C[0][0]==2 and all(C[i][i]>=4 for i in range(1,24))
    assert C[0][1]==2 and C[1][1]==4
    count=0
    for length in range(1,5):
        for a in combinations(range(24),length):
            if dot(o.F[1],a,a)!=3:continue
            for p in [(),(0,)]:
                h=Q(2)+Q(len(p),4)
                if not geom(o.F[1],a,h)[2]:continue
                assert any(j==1 and b==(p,a) and g==h for j,b,g,*_ in o.A)
                count+=1
    print('all simple finite walls of D norm squared 3 in list:',count)
counts=Counter()
def watch(F,A,K,Y,L,label):
    if leaf(F,A,K,Y,L,label):return True
    bad=[i for i in range(20)if not estimate(F,A,K,Y,L,Q(i,60),Q(i+1,60))]
    C=graph(F[1])[0]
    if bad==[7] and any((A[k][2]==Q(9,4) and A[k][1][0] or A[k][2]==2 and not A[k][1][0]) for k in K):
        counts['eighth']+=1
        seen={i for k in K for i in A[k][3][1][2]}
        y=list(Y[1])
        for i in range(1,len(y)):
            if i not in seen:y[i]=max(y[i],min(J(Q(8,9)),M-rt((1 if C[i][i]>=8 else Q(1,4))/C[i][i])-1))
        if estimate(F,A,K,(Y[0],tuple(y)),L,Q(1,8),Q(1,8)):return True
        assert len(K)==1 and A[K[0]][1]in [((),(22,)),((),(23,))]
        assert not {0,1}&seen
        high=y.copy()
        high[0]=M-rt(Q(1,8))-1
        assert estimate(F,A,K,(Y[0],tuple(high)),L,Q(1,8),Q(1,8))
        y[0]=max(y[0],J(Q(2,3)))
        y[1]=max(y[1],3*M//4)
        v=dual(F[1],tuple(y),tuple(L[1]))+J(Q(1,9))**2//M
        print('endpoint 1 forced',A[K[0]][1],'energy x 10^8',v)
        assert v>=M
        counts['endpoint']+=1
        return True
    if bad==[14] and any(A[k][2]==1 and not A[k][1][0]for k in K):
        counts['quarter']+=1
        assert estimate(F,A,K,Y,L,Q(1,4),Q(1,4))
        return True
    return False
if __name__=='__main__':
    signatures()
    F=decode("D24+A1")
    o=System(F);o.info();listwalls(o)
    assert o.close("isolated",leaf=watch)
    print('closed',o.nodes,counts)
    for n in range(22,26):
        s=Path('after_scale'+str(n)+'.tsv').read_text()
        if n==25:
            title,cases=s.strip().split('\t')
            assert title=='D24+A1' and len(cases.split())==2
            assert cases.startswith('isolated=') and cases.split()[1].startswith('idealA1=')
            s=title+'\t'+cases.split()[1]+'\n'
        Path('unresolved'+str(n)+'.tsv').write_text(s,encoding='utf8')

