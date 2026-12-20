"""Single E8. Closed height boxes, point branch y=1 and complement."""
from centres import *
def bands():
    for i in range(100,124):
        lo,hi=F(i,100),F(i+1,100)
        yield i,lo*lo,hi*hi,top(hi),B0
    yield 124,F(2),F(2),F('2.315'),F('1.756')
@cache
def costs(name,p,a,b,x,y,point):
    t=factor(name)
    def cost(i,j):
        d,l=D8[3][i]-1,t.d[p][j]
        lo,hi=d+l*x,d+l*y
        u=min(C,f2(min(2,b*max(abs(lo),abs(hi)))))
        if hi>=0:
            v=min(capd(b,VIII.m[i]),capd(b*y,t.m[j]))
            if lo>0 or (i==3 and l==1 and not point):v=min(v,2*roof(b)*hi)
            u=max(u,v)
        return u
    return tuple(tuple(cost(i,j) for j in t.ix) for i in VIII.ix)
def consider(name,S,band,out):
    i,a,b,M,B=band
    t=factor(name)
    V=vs(S)
    base=V-t.v
    for k in t.reps:
        for label,ab in ratios(t.m[k],1/b,(M-base)/(a*t.v)):
            cut=[]
            if ab[0]<=1<=ab[1]:cut.append((ONE,ONE,True))
            if ab!=(1,1):cut.append((*ab,False))
            for x,y,point in cut:
                ctx=dict(row=title(S),band=i,factor=name,k=k,label=label,ratio=(x,y),point=point)
                J=max(ONE,a*x)
                cap=costs(name,k,a,b,x,y,point)
                obj=[list(rr) for rr in cap]
                farther(obj,s=t,l=k)
                pr=witness(VIII,a,base,obj,t,J)
                if pr:
                    write(out,**ctx,stop='first sphere',proof=pr)
                    continue
                if V<B:
                    write(out,**ctx,stop='defer, no subset')
                    yield (k,x,y,point,None)
                    continue
                for mask in range(1<<len(t.w)):
                    X=tuple(q for j,q in enumerate(t.w) if mask>>j&1)
                    if k not in X:continue
                    if not all(ratio_ok(t.m[q],(x,y)) for q in X):
                        write(out,**ctx,X=X,stop='labels')
                        continue
                    if any(y*d<3 and (x*d>2 or y*d<2 or (d==2 and not point)) for d in
                           (t.d[u][v] for u,v in pairs_of(X,2))):
                        write(out,**ctx,X=X,stop='pair')
                        continue
                    mu=sum(t.w[q] for q in X)
                    lower=max(B,B+(base+t.v*J-B)/mu)
                    if lower>=M:
                        write(out,**ctx,X=X,stop='mean',lower=lower)
                        continue
                    arr=[list(rr) for rr in obj]
                    for p in X:
                        if p!=k:improve(arr,costs(name,p,a,b,x,y,point))
                    for rr in arr:
                        for j in t.w:
                            rr[j]=min(rr[j],rr[k]+(0 if j in X else B-lower))
                    proof=witness(VIII,a,base,arr,t,J)
                    write(out,**ctx,X=X,stop='variance' if proof else 'defer',proof=proof)
                    if proof is None:yield (k,x,y,point,X)
def moves(links):
    todo=Counter();count=Counter();last=Counter()
    assert len(links['8'])==1823
    with logs('moves') as out,logs('bands') as bo:
        for n,row in links['8']:
            S=list(row);S.remove('E8')
            V=vs(S)
            assert V>=B0 and (V>=F('1.756') or 'A1' in S)
            entered=False
            for band in bands():
                i,a,b,M,B=band
                assert M>B
                gap=V+sum(min(factor(t).v*(a-1),factor(t).p*(M-B)) for t in S)-M
                if V>=B and gap>=0:
                    write(bo,row=title(S),band=i,stop='concavity',gap=gap)
                    continue
                entered=True
                count[n]+=1
                remain={}
                for name in dict.fromkeys(S):
                    remain[name]=list(consider(name,S,band,out))
                    if not remain[name]:
                        write(bo,row=title(S),band=i,stop=name)
                        break
                else:
                    write(bo,row=title(S),band=i,stop='endcase',remain=remain)
                    last[title(S)]+=1
                    print('endcase',n,title(S),i,remain)
                    assert n==22 and B==B0
                    for name,poss in remain.items():
                        for k,x,y,pt,X in poss:
                            assert X and (pt or (name=='B13' and X==(0,) and k==0 and b<=F('1.16')**2 and y<=1))
                            if name=='D13':assert X==(0,1,12,13)
                            if name=='B9':assert set(X)<={0,1}
                            if name in ('A1','F4'):assert len(X)==1
            todo[n]+=entered
    print('moves',todo,count,last)
    assert [todo[n] for n in range(22,26)]==[20,7,2,1]
    assert [count[n] for n in range(22,26)]==[207,49,13,1]
    assert last==Counter({'B13':7,'D13':2,'B9+F4':5,'F4+F4+F4+A1':1})
def ends():
    U=F('1.905')
    assert top(ONE)<U
    for S,m in [(('B9','F4'),[factor('B9').w[0]+factor('B9').w[1],HALF]),(('F4',)*3+('A1',),[HALF]*4)]:
        assert vs(S)>=B0 and vs(S)+sum(1-z for z in m)*(U-B0)>U
        assert vs(S)>B0 or sum(1-z for z in m)>1
    t=factor('D13')
    assert t.v==F(15,8) and D8[3][6]==F(2,3) and f2(F(1,3))<F('1.977')
    assert D8[3][7]==1 and VIII.m[7]==4
    assert 4*t.v-3*U>F('1.78') and F('1.977')-t.v<F('.32')**2
    assert D8[6][8]>F('1.15')**2 and F('1.78')+F('.83')**2>f2(F(9,16))>2
    assert min(VIII.m[i]*D8[8][i] for i in range(8))>=4
    for p in t.w:
        assert min(t.m[i]*t.d[p][i] for i in t.ix if i!=p)>=2
        assert all(t.d[p][j]>=2 for j in t.ix if j!=p and t.m[j]<4)
    assert D8[3][8]==2 and F(7,16)<F(3,4)
    assert all(t.d[i][j]==1 and t.m[j]==4 for i,j in [(0,2),(12,11)])
    pts=list(product((6,7),t.w))+[(8,2),(8,11)]
    v=sum(D8[i][u]+t.d[j][k] for (i,j),(u,k) in pairs_of(pts,2))/100
    assert v==F(401,200) and v>(4*F('1.977')+12)/10
    t=factor('B13')
    assert t.d[0][1]==2 and t.d[0][13]==t.d[1][13]==F(13,2)
    assert top(F('1.16'))<F('2.13') and max(U,(F('2.13')+B0)/2)-HALF<=F('1.44')
    assert root(6)>roof(F('1.44'))+roof(F('1.56'))
    assert t.m[13]==2 and 1/(2*F('1.16')**2)>F(1,4)
    with logs('single_end') as out:
        write(out,case='D13',variance=v)
        for p,R2 in [(3,ONE),(7,ONE),(8,F(2))]:
            def sphere(q,j,r):
                gaps=[[(x+y-r,x+y-r) for y in t.d[j]] for x in D8[q]]
                return grid(VIII,ONE,t,ONE,gaps,r)
            cap=sphere(3,0,ONE)
            farther(cap,s=t,l=0)
            improve(cap,sphere(p,13,R2))
            pr=witness(VIII,ONE,Z,cap,t,ONE)
            assert pr,p
            write(out,case='B13',centre=p,proof=pr)
if __name__=='__main__':
    ends()
    moves(seeds())
