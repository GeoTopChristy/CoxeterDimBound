"""One affine E8 and no E7. Direct check of intervals, moves and end cases."""
from cuspmetric import *
from sphereaudit import maximum,bound
L0=Q(7,4)
@lru_cache(None)
def top(y):
    return min(bound(8,3,0,w,[7],limit=y)for w in (
        {6:536,7:464},{1:95,6:503,7:268,8:134},
        {1:138,6:486,7:185,8:191},{1:215,6:457,7:36,8:292}))
def bands():
    assert 6-2*lo(Q(5))<Q('1.24')**2
    yield Q(2),Q(2),Q('2.315'),Q('1.756')
    for j in range(100,124):
        a=Q(j,100);b=Q(j+1,100)
        yield a*a,b*b,top(b),L0
def survive(F,band):
    a,b,U,B=band
    R=variance(F)
    assert U>B and R>=L0
    if R<B:return True
    return R+sum(min(P[t]*(U-B),V[t]*(a-1))for t in F)<U
def prep():
    m,D,_,_=metric('E8')
    # support 1. If h>sqrt2 the ideal endpoint has a stronger bound.
    assert m[1]==9 and m[3]==4 and m[6]==9
    assert D[1][3]==D[1][6]==Q(4,9)
    w={3:Q(458,1000),6:Q(342,1000),8:Q(1,5)}
    b=sum(w[i]*w[j]*D[i][j]for i,j in combinations(w,2))
    assert maximum(w[8]*C,w[3]*hi(Q(2))+w[6]*Q(4,3),-b,1,2)<L0
    assert bound(8,1,0,{2:148,5:217,6:468,8:168},[6],[8],limit=hi(Q(2)))<Q('1.756')
    assert bound(8,1,0,{2:148,5:217,6:468,8:168},[6],[8],limit=Q('1.38'))<L0
    # Residual at the maximum requires a shift in the A1 coordinate.
    assert 4*(Q('1.756')-L0)+1-Q('1.38')**2*4/9<Q('.18')
    assert finite(Q('.18'))<down(Q('1.744')) and Q('.36')/(Q('1.38')*2/3)<1
    assert Q('1.756')+Q('1.744')==2*L0
def inputs(n):
    for F in rows(('product' if n<=23 else 'open')+str(n)):
        if 'E7'not in F and F.count('E8')==1:
            G=tuple(t for t in F if t!='E8')
            if variance(G)<Q('1.756'):assert 'A1'in G
            yield G
@lru_cache(None)
def vector(b,l,r,skip):
    # The gap is h^2*(x + D_3i - 1), x in [l,r].
    m,D,_,_=metric('E8')
    c=[]
    for i,d in enumerate(D[3]):
        x=l+d-1;y=r+d-1
        v=finite(b*max(abs(x),abs(y)))
        if y>=0:
            z=ideal(b,m[i])
            if x>0 or (skip and i==3):
                z=min(z,up(2*hi(b)*y))
            v=max(v,z)
        c.append(v)
    return tuple(c)
def possible(F,t,band):
    a,b,U,B=band
    rest=variance(F)-V[t]
    m,D,p,K=metric(t)
    center=vector(b,0,0,False)
    def fit(k,l,r,special,X):
        H=max(Q(1),a*l)
        if special:
            if any(not list(ratios(m[j],l,r))for j in X):return False
            for i,j in combinations(X,2):
                d=D[i][j]
                if d*r<2 or (d*l>2 and d*r<3):return False
                if (l,r)!=(1,1) and d==2 and r<Q(3,2):return False
            mass=sum(p[j]for j in X)
            lower=max(B,B+(rest+H*V[t]-B)/mass)
        else:lower=rest+H*V[t]
        if lower>=U:return False
        caps=[]
        for j in range(len(D)):
            cut=up(B-lower)if special and j in p and j not in X else 0
            values=[vector(b,l*D[i][j],r*D[i][j],special and (l,r)!=(1,1) and D[i][j]==1)for i in X]
            if j in p:values.append(tuple(x+cut for x in center))
            caps.extend(map(min,zip(*values)))
        return not certify(t,H,caps,rest,'E8',a,200)
    keep=set()
    for k in K:
        for x,y in ratios(m[k],1/b,(U-rest)/(a*V[t])):
            if not fit(k,x,y,False,(k,)):continue
            # Even for b=2 the definition X={u>B} is valid; when
            # variance(F)<B, k may not be in X and we simply retain.
            if variance(F)<B:
                keep.add((k,'weak',()))
                continue
            branches=[(x,y)]
            if x<=1<=y and x!=y:branches.append((Q(1),Q(1)))
            for l,r in branches:
                flag='one' if l==r==1 else 'below' if r<1 else 'other'
                for sz in range(len(p)):
                    for S in combinations([j for j in p if j!=k],sz):
                        X=(k,)+S
                        if fit(k,l,r,True,X):keep.add((k,flag,X))
    return keep
def endcases():
    U=Q('1.905')
    assert top(Q(1))<U and top(Q('1.16'))<Q('2.13')
    # All height squares are equal for the remaining products except B13,
    # so the minimum normalization forces 1 in those products.
    assert variance(('B9','F4'))+Q(15,16)*(U-L0)>=U
    assert sum(metric('B9')[2][j]for j in (0,1))==Q(9,16)
    assert variance(('F4','F4','F4','A1'))==L0
    # D13. The default mean, the radius bound at 6, and the forced
    # new ball over 8 give a ten-point contradiction.
    m,D,X,_=metric('D13')
    e,E,Y,_=metric('E8')
    assert V['D13']==Q(15,8) and 4*V['D13']-3*U>Q('1.78')
    assert finite(Q(1,3))<down(Q('1.977')) and Q('1.977')-V['D13']<Q('.32')**2
    assert E[6][8]>Q('1.15')**2 and Q('1.78')+Q('.83')**2>Q(39,16)
    assert min(e[j]*E[8][j]for j in range(8))>=4
    assert min(m[j]*D[k][j]for k in X for j in range(14)if j!=k)>=2
    assert all(D[k][j]>=2 for k in X for j in X if j!=k)
    assert E[8][3]==2 and (1-Q(9,16))/(2*Q(3,4))<Q(1,2)
    assert D[0][2]==D[13][11]==1 and m[2]==m[11]==4
    positions=list(product(X,(6,7)))+[(2,8),(11,8)]
    cost=sum(D[i][j]+E[p][q]for (i,p),(j,q)in combinations(positions,2))/100
    assert cost==Q(401,200) and cost>(4*Q('1.977')+12)/10
    # B13. Test all three possible support positions at the far end.
    m,D,X,_=metric('B13')
    assert D[0][13]-D[0][1]/4==6
    assert max(U,(Q('2.13')+L0)/2)-Q(1,2)<=Q('1.44')
    assert (hi(Q('1.56'))+Q('1.2'))**2<6
    assert m[13]==2 and m[12]*D[13][12]==2
    assert min(m[j]*D[13][j]for j in range(12))>=4
    assert 2*Q('1.16')**2<4 and e[3]==e[7]==4 and e[8]==1
    for k in (3,7,8):
        R2=2 if k==8 else 1
        caps=[]
        for j in range(14):
            for i in range(9):
                z=D[0][j]+E[3][i]-1
                c=gap(z,z,1,ideal(1,e[i]))
                if j in X:c=min(c,vector(Q(1),0,0,False)[i])
                y=D[13][j]+E[k][i]-R2
                caps.append(min(c,gap(y,y,R2,ideal(1,e[i]))))
        assert certify('B13',1,caps,0,'E8',1,400)
    print('four end cases checked; ten-point variance',cost)
def check():
    prep()
    T=list(bands())
    for n in [24,25,26,23,22]:
        cnt=Counter();tail=Counter()
        for F in inputs(n):
            cnt['total']+=1
            live=[s for s in T if survive(F,s)]
            if live:cnt['moved']+=1
            cnt['bands']+=len(live)
            for band in live:
                a,b,U,B=band
                kept={}
                for t in sorted(set(F)):
                    S=possible(F,t,band)
                    if not S:break
                    kept[t]=S
                else:
                    tail['+'.join(F)]+=1
                    assert n==22 and F in [('D13',),('B13',),('B9','F4'),('F4','F4','F4','A1')],(F,band,kept)
                    assert b<2
                    for t,S in kept.items():
                        for k,f,X in S:
                            assert k==0
                            if f!='one':
                                assert f=='below'and t=='B13' and b<=Q('1.16')**2 and X==(0,)
                            if t=='D13':assert X==(0,1,12,13)
                            elif t[0]=='B':assert X in [(0,),(0,1)]
                            else:assert X==(0,)
        print(n,sorted(cnt.items()),'special cases',sorted(tail.items()),flush=True)
    endcases()
    print('variance',sorted(ST.items()))
if __name__=='__main__':check()
