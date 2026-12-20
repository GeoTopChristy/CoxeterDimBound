"""Independent enumeration of all right-block contacts used at the inversions."""
from special import solve
from domain import *
def block(t,r):
    # Invert twice the simple unit Gram with rationalized short-root entries.
    scale=[1]*r
    if t=='B':scale[-1]=2
    graph=[[0]*r for j in range(r)]
    for i,h in enumerate(scale):
        graph[i][i]=2*h
        if i:
            j=i-1-int(i==r-1 and t=='D')
            graph[i][j]=graph[j][i]=-h
    C=[[2*x for x in solve(graph,[int(i==j)for j in range(r)])]for i in range(r)]
    D=[C[i][i]*scale[i] for i in range(r)]
    assert D==([Q(r,2)]*2 if r==2 and t=='D' else [2*(i+1)for i in range(r-(1 if t=='B'else 2))]+([r]if t=='B'else [Q(r,2)]*2))
    delta=[iv(2)]*r
    if t=='B':delta[-1]=sqrt(2)
    else:delta[-2:]=[iv(1)]*2
    def data():
        for i,d in enumerate(D):
            for m,x in double.items():
                if m not in exact:
                    assert not overlaps(x**2*d,4)
                elif exact[m]*d==4:yield [(i,m)]
        for i,j in combinations(range(r),2):
            assert D[i]+D[j]>=3
            if D[i]+D[j]<=4:
                c=(D[i]+D[j]+2*C[i][j]*sqrt(scale[i]*scale[j]))/4
                if c.l==c.u==S:yield [(i,3),(j,3)]
                else:assert c.l>S
    classified=set()
    for A in data():
        # Independent choice of the first and far multipliers.
        norm=sum(delta[i]*double[m]/2 for i,m in A)
        def multiplier(k):
            return norm*delta[k]/sum(C[i][k]*sqrt(scale[i]*scale[k])*double[m]/2 for i,m in A)
        h=multiplier(0)
        assert overlaps(h,2)
        if r>=5 and A[0][0]in(0,1):
            assert overlaps(multiplier(-1),2-A[0][0])
        if r==2:
            assert t=='B' and overlaps(multiplier(-1),2-A[0][0])
        classified.add(tuple((i+1,m)for i,m in A))
    if t=='D' and r==3:expect={((1,4),),((2,3),(3,3))}
    elif r==2:expect={((1,4),),((2,4),)}
    else:
        expect={((1,4),),((2,3),)}
        if t=='B'and r==4:expect.add(((4,3),))
        if t=='D'and r in [4,8]:
            expect.update(((i,m),) for i in (r-1,r)for m in ([4] if r==4 else [3]))
    assert classified==expect,(t,r,classified,expect)
    if r>=8:
        # Possible residual interval A1. A proper projection must cost
        # <=3/4. Two contacts or an extra I2(6) already fill the budget.
        assert min(D)==2 and min(D[1:])==4
        assert all(Q(1,4)*d+Q(1,4)>1 for d in D[1:])
        assert D[0]/4+Q(1,2)==1 and min(D)*double[5].low()**2/4>1
    return sorted(classified)
def circle(m):
    lo=Q(314159,100000*m);hi=Q(314160,100000*m)
    return 1-hi**2/2+hi**4/24-hi**6/720,1-lo**2/2+lo**4/24
def numerical():
    # D8, B7, D9 and the narrow height bands in the manuscript.
    assert circle(10)[1]<Q(1,4)+sqrt(Q(1,2)).low()<Q(1,4)+sqrt(Q(1,2)).high()<circle(11)[0]
    assert Q(1,2)<Q(3,4)<double[5].low()/2 and Q(7,16)<Q(1,2)
    assert 1+sqrt(2).low()>Q('2.4142') and 2+4*sqrt(2).low()>Q('7.65')
    assert 1+double[5].low()>Q('2.618') and 2+4*double[5].low()>Q('8.4')
    assert 1+sqrt(3).low()>Q('2.732') and 2*double[5].low()>Q('3.236')
    assert sqrt(2).high()+Q('.28')<Q('1.7')
    assert 0<Q(121,32)<4 and Q(121,32).denominator>1
    assert Q(3,2)-Q(4,3)==Q(1,6)
    z=6-2*sqrt(5)
    assert Q(3,2)<z.low()<z.high()<Q(3,2)+Q(1,6)
    h=(3+sqrt(5))/2
    assert double[8].u<(h/sqrt(2)).l and (h/sqrt(2)).u<double[9].l
    assert double[3].u<(h/2).l and (h/2).u<double[4].l
    h=1+sqrt(2)
    assert double[5].u<(h/sqrt(2)).l and (h/sqrt(2)).u<double[6].l
    assert double[3].u<(h/2).l and (h/2).u<double[4].l
    # The mutual contact with the radius 2/3 sphere at gamma=1/2.
    s=Q(2,3)
    d=Q(7,9)+Q(3,2)*(s/2)**2+Q(5,2)*(s/2)**2
    assert (d-2*s*s)/(2*s*s)==Q(3,8)
if __name__=='__main__':
    numerical()
    with (HOME/'right.tsv').open('w',encoding='utf8')as f:
        for t in ('B','D'):
            for k in range(2+(t=='D'),18):
                print(t,k,block(t,k),sep='\t',file=f)
    print('right factors ok')
