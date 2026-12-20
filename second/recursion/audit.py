"""Self-contained face enumeration, polynomial proof and A-chain bounds."""
from fractions import Fraction as Q
from itertools import product,combinations
from collections import Counter
from math import isqrt
from pathlib import Path
if not __debug__:raise RuntimeError("enable assertions")
here=Path(__file__).resolve().parent
class Poly(dict):
    def __add__(p,q):
        z=Counter(p)
        z.update(q if isinstance(q,Poly)else {():q})
        return Poly((t,c)for t,c in z.items()if c)
    __radd__=__add__
    def __mul__(p,q):
        if not isinstance(q,Poly):return Poly((k,v*q)for k,v in p.items()if v*q)
        z=Counter()
        for i,a in p.items():
            for j,b in q.items():z[tuple(sorted(i+j))]+=a*b
        return Poly((t,c)for t,c in z.items()if c)
    __rmul__=__mul__
    def __neg__(p):return p*(-1)
    def __sub__(p,q):return p+(-q)
    def __rsub__(p,q):return -p+q
def algebra():
    K,t,w,x,y=[Poly({(i,):1})for i in range(5)]
    B=1-K*K;D=1-t*t
    R=B*D+(w-K)*(w-K)
    a=t*t-w*w;b=w-K*t*t
    assert not (t*t*R-b*b-D*a)
    assert not (t*R*(1-t*x)-b*(D*(y-K*x)+(w-K)*(t-x))-D*(t*(1-K*w)-a*x-b*y))
    assert not (R*(t*t*R-b*b)-D*R*a)
    assert not (a+b-t*(1-K*w)-(t-w)*((1-K)*t+w-1))
    assert not (B*b-K*R-(w-K)*(1-K*w))
    assert not (w*(1-K*w)-b-K*a)
    assert not ((1-w)*(t+w)-(t-w)*(1+w)-2*w*(1-t))
    assert 16<27 and 3**2<4*4
    assert (Q(99,100)-Q(9,10))*((1-Q(4,5))*Q(99,100)+Q(9,10)-1)>0
def inverse(G):
    n=len(G)
    A=[list(map(Q,row))+[int(i==j)for j in range(n)] for i,row in enumerate(G)]
    for i in range(n):
        assert A[i][i]>0
        row=[x/A[i][i] for x in A[i]]
        A=[row if j==i else [x-A[j][i]*y for x,y in zip(r,row)] for j,r in enumerate(A)]
    return [a[n:]for a in A]
def faces(log):
    # Use u=cos(pi/5), with u^2=u/2+1/4.  Reduce each
    # cleared identity by division by the minimal polynomial.
    u=Poly({(0,):1})
    d=(3-2*u)*Q(1,5)
    def reduce(z):
        while z and len(max(z,key=len))>=2:
            k=max(z,key=len)
            z=z-Poly({k[2:]:z[k]})*(u*u-u*Q(1,2)-Q(1,4))
        return z
    assert not reduce(4*(1-d)*(1-u*u)-1)
    assert not reduce(2*d*(1+u)-1)
    p=reduce(u*(1-d)-d)
    assert p[(0,)]>0 and p.get((),0)+p[(0,)]*Q(3,4)>0
    y=Q(1,2);h=1-Q(1,4)/(1-y)
    assert Q(1,4)/h==h==y and (1-h)/h==1
    assert Q(1,4)/(1-Q(3,4))>=1 and Q(1,2)/(1-y)>=1
    for m in (4,5):
        a=Q(1,2) if m==4 else (3+lo(5))/8
        b=Q(1,2) if m==4 else (3+hi(5))/8
        # The diagonal norm retained by a wall on either dihedral root.
        L=1-Q(1,4)/(1-b);H=1-Q(1,4)/(1-a)
        assert L>0 and H<=Q(1,2)
        assert (a*(1-H)**2>H**2 if m==5 else a*(1-H)**2==H**2/2)
        log('dihedral',m,L*M//1,H*M//1)
    G=[[1 if i==j else -Q(1,2)if 0 in (i,j)else 0 for i in range(4)]for j in range(4)]
    C=inverse(G)
    def inner(I,J):return sum(C[i][j]for i in I for j in J)/Q(4)
    feasible=[]
    for mask in range(16):
        I=[j for j in range(4)if mask>>j&1]
        z=1-inner(I,I)
        log('D4',mask,z)
        if z>0:feasible.append((I,z))
    assert [x for x,y in feasible]==[[],[1],[2],[3]]
    classes=set()
    for (I,v),(J,w),edge in product(feasible,feasible,range(2)):
        q=(Q(edge,2)+inner(I,J))**2/(v*w)
        log('D4_pair',I,J,edge,q)
        if q<1:classes.add(q)
    assert classes=={0,Q(1,4),Q(1,2)}
# Each row is the numerical certificate in the paper, Table three:tab:chain.
W=[
'2810','2251 953','1732 1795','808 0 3218','520 0 3836','304 0 4329 0','210 0 4114 561',
'120 0 4056 0 954','49 0 3982 0 1313','0 0 4030 0 819 699','0 0 4021 0 545 1183',
'0 0 3965 0 678 668 623','0 0 3928 0 721 394 1064','0 0 3912 0 603 621 575 557',
'0 0 3893 0 546 706 319 957','0 0 3871 0 519 656 472 555 489','0 0 3848 0 489 655 509 352 843',
'1683 0 2487 0 886 369 623 405 512 441','682 0 3283 0 648 522 537 447 494 446',
'0 3181 0 1173 289 736 424 499 473 452','0 0 3806 0 473 607 477 501 307 770']
PUBLISHED=[1956931451,2471983970,2945937879,4616065205,5309308795,5885203520,6379425148,6868771417,7290374475,7678063988,8034530219,8367582654,8677864850,8970178350,9245314160,9502889482,9746148273,10217627166,10017785115,10260441221,10200122295]
M=10**24
def lo(a):return Q(isqrt((a*M*M)//1),M)
def hi(a):return lo(a)+Q(1,M)
def J(a):return lo(a)/(1+hi(1-a))
def metric(r):
    return inverse([[Q(1) if i==j else -Q(1,2) if abs(i-j)==1 else 0 for i in range(r)] for j in range(r)])
def small():
    assert 21*min(J(Q(1,5))**2,Q(2,3)*J(Q(1,4))**2,J(Q(1,3))**2/2)>1
    for r in (2,3):
        C=metric(r)
        m=sum(C[i][j]for i,j in product(range(2),repeat=2))/4
        v=(C[0][0]+C[0][1])**2/(4*C[0][0])
        assert (m,v)==((1,Q(3,4))if r==2 else(Q(11,8),Q(25,24)))
        assert max(m-1,Q(1,4))/v>=Q(1,3)


def chain(r,log):
    C=metric(r)
    D=[C[i][i] for i in range(r)]
    V=range(r)
    raw=[[(int(j<=i)-Q(i+1,r+1))for j in range(r+1)]for i in V]
    assert all(2*sum(x*y for x,y in zip(raw[i],raw[j]))==C[i][j] for i,j in product(V,repeat=2))
    def adjacent(i):
        # Generate all subsets which give a forest at the first deletion:
        # at most one incidence into each connected component.
        for a,b,k in product([None,*range(i)],[None,*range(i+1,r)],[None,i]):
            yield sum(1<<j for j in (a,b,k) if j is not None)
    possible=[set(adjacent(i))for i in V]
    P=[]
    for i in range(r-1):
        j=i+1
        both=possible[i]&possible[j]
        assert [s for s in both if s&(s>>1)]==[3<<i]
        c=C[i][j]**2/(D[i]*D[j]);k=lo(c)
        assert k>=Q(1,2)and (1-c)**2*D[i]*D[j]==4*c
        def mean(x,y):return max(x+y,(1+k)*max(x,y))/2
        def cut(S,h):
            a=sum(C[x][y] for x,y in product(S,repeat=2))/4-1
            b=sum(C[h][x]for x in S)**2/(4*D[h])
            return a,b
        choices=[(1+k)*(1+k-hi(2-2*k))/(4*hi(c))]
        def finite(h):
            a,b=cut([i,j],h)
            assert 0<a<b
            return J(a/b)
        choices.append(mean(finite(i),finite(j)))
        for f,g in [(i,j),(j,i)]:
            direction=g-f
            T=list(range(0 if direction>0 else r-1,f+direction,direction))
            # Null sum of the primitive affine A cycle gives the row sums
            # of its retained Gram matrix. At length one the contact is 1.
            support=[]
            for h in T:
                q=2-sum(abs(h-u)==1 for u in T)
                support.extend([h]*q)
            assert len(support)==2 and support==[T[0],f]
            bounds=[]
            for extra in [[],[g]]:
                S=support+extra
                if len(T)>2 and (f-1)not in S and (f+1)not in S:
                    log('D4_exclusion',r,f+1,g+1)
                    continue
                a,b=cut(S,f)
                assert a==cut(S,g)[1]==D[g]*Q((1+len(extra))**2,4)
                assert a/b==(4*c/(1+c)**2 if extra else c)
                assert b-a==(1/D[f] if extra else Q(len(T)+1,2*len(T)))
                u=mean(J(a/b),1-hi(1/D[g]))
                log('mixed',r,f+1,g+1,[x+1 for x in S],a,b,u*M//1)
                bounds.append(u)
            choices.append(min(bounds))
        P.append(choices)
        log('edge',r,i+1,len(both),[v*M//1 for v in choices])
    assert all(abs(P[i][2]-P[-1-i][3])<Q(100,M)for i in range(r-1))
    m=(r-1)//2
    # A separate witness without the tabulated multipliers. Each basis
    # element is the sum of the reflected edge averages. Solve the
    # normal equations on decreasing subsets, then certify the result.
    axes=[(i,i+1,r-2-i,r-1-i) for i in range(m)]
    cos=[[hi(C[i][j]**2/(D[i]*D[j])) for j in V] for i in V]
    B=[[sum(cos[i][j]for i,j in product(X,Y))/4 for Y in axes] for X in axes]
    for left,right in (product((1,2),repeat=2) if r==21 else [(0,0)]):
        case=17+left+right-2 if r==21 else 20 if r==22 else r-4
        w=[Q(int(z),10000)for z in W[case].split()]
        assert len(w)==m and min(w)>=0
        # Expand the norm in the ambient sum-zero coordinate system.
        Y=[Q(0)]*(r+1);Z=Y.copy()
        objective=0
        val=[]
        for e,U in enumerate(P):
            value=min(v for j,v in enumerate(U)if not(j==2 and e+1==left or j==3 and r-e-1==right))
            val.append(value)
            a=min(e,r-e-2)
            if a>=m:continue
            objective+=2*w[a]*value
            for i in (e,e+1):
                d=2/D[i]
                for j,t in enumerate(raw[i]):
                    co=t*w[a]/2
                    Y[j]+=co*(lo(d) if co>0 else hi(d))
                    Z[j]+=co*(hi(d) if co>0 else lo(d))
        bound=objective-sum(max(x*x,y*y) for x,y in zip(Y,Z))
        assert bound*10**10>=PUBLISHED[case] and 21*bound>min(r,21),(r,left,right,bound*10**10//1)
        log('energy',r,left,right,bound*10**10//1, PUBLISHED[case])
        assert bound*10**10//1==PUBLISHED[case]
        price=[val[i]+val[-i-1] for i in range(m)]
        active=list(range(m))
        while active:
            A=inverse([[B[i][j]for j in active]for i in active])
            pos=[sum(c*price[j]for c,j in zip(row,active))for row in A]
            if min(pos)>=0:break
            del active[pos.index(min(pos))]
        assert active
        new=[Q(0)]*m
        for i,x in zip(active,pos):new[i]=Q((x*10**12)//1,10**12)
        assert min(new)>=0
        energy=2*sum(x*v for x,v in zip(new,price))-sum(B[i][j]*new[i]*new[j]for i,j in product(range(m),repeat=2))
        assert energy*21>min(r,21),(r,left,right,energy)
        log('fresh',r,left,right,energy*10**12//1,[x*10**12//1 for x in new])
        print(r,left,right,bound*10**10//1)
def run():
    algebra();small()
    cnt=Counter()
    with (here/'branches.tsv').open('w',encoding='utf8')as file:
        def emit(k,*v):
            cnt[k]+=1
            print(k,*v,sep='\t',file=file)
        faces(emit)
        for r in range(4,23):chain(r,emit)
    assert cnt==Counter(dihedral=2,D4=16,D4_pair=32,edge=228,mixed=532,D4_exclusion=380,energy=22,fresh=22)
    print(cnt)
if __name__=='__main__':run()
