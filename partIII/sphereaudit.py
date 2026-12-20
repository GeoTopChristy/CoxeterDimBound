"""Second support and continuous-height check of the E7 and E8 thresholds."""
from itertools import combinations,product
from functools import lru_cache
from collections import Counter
from fractions import Fraction as Q
from math import isqrt,lcm
from highideal import exceptional
from wallscan import labels,Z
from forestroot import Z as R,ceilroot,floorroot
if not __debug__:raise RuntimeError('Keep assertions enabled')
def sq(x):return Q(ceilroot(x),R)
C=Q(3657,1000)
V0=Q(7,4)
@lru_cache(None)
def model(n):
    m,D=exceptional('E'+str(n))
    assert all(isqrt(x)**2==x for x in m)
    return list(map(isqrt,m)),D,(C-V0)/(Q(3,4)if n==7 else Q(1,2))
def supports(n):
    m,D,U=model(n)
    I=range(len(m))
    L=lcm(*(v.denominator for row in D for v in row))*2
    # Origin for the quadratic form varies with the currently tested
    # vertex. No subtraction of two uncertain projection estimates.
    B=[[[int((D[i][j]+D[i][k]-D[j][k])*L/2)for k in I]for j in I]for i in I]
    assert all(v>=0 for p in B for row in p for v in row)
    assert U*16<V0*V0*m[0]**2 and Q(939,1000)**2>Q(7,8)
    assert Q(939,1000)**2*m[0]**2>=4*U
    den=4*Z**2
    assert all(B[0][i][i]*m[i]**2>=L for i in I if i)
    available=[[]for _ in I]
    for i in I:
        for t in range(3,9):
            r,h=labels[t]
            if 8*B[0][i][i]*(r*m[i])**2>=7*den*L or (r*m[i])**2>=den*4*U:continue
            available[i].append(t)
    cases=[];cnt=Counter()
    for size in range(1,5):
        for nodes in combinations(I,size):
            if size==4 and 0 not in nodes:continue
            for tags in product(*(available[i]for i in nodes)):
                w=tuple(zip(nodes,tags))
                a=[(i,m[i]*labels[t][0])for i,t in w]
                b=[(i,m[i]*labels[t][1])for i,t in w]
                A=sum(v for i,v in a)**2
                if A>=4*U*den or 2*sum(v for i,v in b)**2<den:continue
                def norm(i,g):return Q(sum(u*v*B[i][j][k]for j,u in g for k,v in g),L*den)
                Z0=norm(0,a)
                cut=max(Q(1,8),Q(A,den)/(4*U))
                end=1-Z0-cut
                if end<=0:continue
                cnt[size]+=1
                spans=[(x,x)for x in (Q(0),Q(1,4)) if x<end]
                if Q(1,3)<end:spans.append((Q(1,3),end))
                for i in reversed(range(1,n+1)):
                    # gap/R^2 in [p+Q,q+Q]. A nonzero gap has
                    # magnitude strictly larger than 'cut'.
                    p=norm(i,a)-1
                    q=norm(i,b)-1
                    keep=set()
                    for x,y in spans:
                        if x+p < -cut:keep.add((x,min(-p-cut,y)))
                        if y+q > cut:keep.add((max(cut-q,x),y))
                        if x+p<=0<=y+q:keep.add((max(x,-q),min(y,-p)))
                    spans=keep
                    if not spans:break
                for x,y in spans:
                    if x<end:cases.append((w,x,y))
    import central
    expected=central.branches(n)
    assert all(any(w==t and a<=x<=y<=b for t,a,b in expected)for w,x,y in cases),cases
    assert len(cases)==len(expected)==(11 if n==7 else 5)
    print(n,'admissible before gaps',sorted(cnt.items()),'after',len(cases))
def maximum(c,a,b,l,u):
    assert b<0 and l<=u
    v=min(u,max(l,-a/(2*b)))
    return c+a*v+b*v*v
def bound(n,j,loss,weights,linear=(),constant=(),penalty=0,limit=None):
    m,D,U=model(n)
    k=Q(m[j],2)
    upper=sq(min(U,2*k*k))
    if limit is not None:upper=min(limit,upper)
    total=sum(weights.values())
    c,a,b=Q(penalty),Q(0),-Q(penalty)
    for i,x in weights.items():
        w=Q(x,total)
        t=D[j][i]-(1-loss)/(k*k)
        if i in constant:c+=w*C
        elif t==0:
            if i in linear:a+=w*4/m[i]
            else:c+=w*sq(Q(8))
        else:
            if t>0:
                assert t*upper**2<4 and t*(2*k+upper)**2<=16
            else:assert -t<=1/(k*k)
            a+=w*4*sq(abs(t))
            b-=w*abs(t)
        for h,y in weights.items():b-=w*Q(y,2*total)*D[i][h]
    return maximum(c,a,b,1,upper)
def check():
    supports(7);supports(8)
    A={2:14,5:14,3:13,6:13,4:23,7:23}
    tests=[
        (bound(7,1,0,{3:32,6:32,4:18,7:18}),V0),
        (bound(7,3,0,{1:50,4:25,6:15,7:10},[6]),V0),
        (bound(7,1,Q(7,12),{2:38,5:38,4:12,7:12},[2,5],[4,7]),V0),
        (bound(7,1,Q(1,4),A,[3,6],penalty=Q(1,4)),Q('1.871')),
        (bound(7,1,Q(1,4),{2:36,3:464,5:36,6:464},[3,6],penalty=1),V0),
        (bound(8,1,Q(3,8),{2:44,3:2,5:38,8:16},[5],[8]),V0),
        (bound(8,3,Q(1,3),{1:28,5:9,6:47,8:16},[6],[8]),V0),
        (bound(8,7,0,{1:54,2:15,8:31}),V0),
        (bound(8,1,0,{2:78,3:86,5:220,6:417,8:199},[6],[8]),Q('1.764')),
        (bound(8,3,0,{1:215,6:457,7:36,8:292},[7]),Q('2.315')),
        (bound(8,1,0,{2:148,5:217,6:468,8:168},[6],[8],limit=sq(Q(2))),Q('1.756')),
        (bound(8,1,0,{2:148,5:217,6:468,8:168},[6],[8],limit=Q('1.38')),V0)]
    for v,x in tests:assert v<x,(v,x)
    print('single-support strict upper thresholds',[-(-v*10**9//1)for v,x in tests])
    m,D,U=model(7)
    def gap(S,i):
        k=sum(Q(m[j],2)for j in S)
        return (sum((D[i][j]+D[i][p]-D[j][p])*Q(m[j]*m[p],8)for j in S for p in S)-1)/k**2
    assert D[4][1]==Q(7,4) and 2-D[4][1]==Q(1,4)
    assert D[4][7]==3 and gap((4,7),4)==gap((4,7),7)==-Q(1,4)
    assert maximum(0,Q(2),Q(-1),1,sq(Q(2)))<V0
    assert gap((1,4),2)==-Q(1,9) and D[2][7]*Q(9,4)>3
    assert 4*sq(U)/3-U/9<Q('1.85') and (sq(Q('0.1'))+sq(C-V0))**2<3
    assert D[3][6]==1 and gap((1,),3)==gap((1,),6)==-Q(1,4)
    g=Q(11,24)-Q(1,4)
    assert 2*g*sq(Q(2))<V0
    assert maximum(0,4*sq(g),-g-Q(1,4),1,sq(Q(2)))<V0
    print('E7 exceptional contacts and two-position estimates checked')
if __name__=='__main__':check()

