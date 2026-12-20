"""Check 36--39 connected B,D proofs in Euclidean coordinates.
The common-wall relaxation is checked separately by wallscan.scan.
No call to Lower, radii, caprow, term, chamber or exact.
"""
from forestfeed import data
from forestgeom import Q,M,root
from forestroot import Z,ceilroot,floorroot
from wallscan import gram,labels,Z as W,scan
from fan import Fan,name
from collections import Counter
from functools import lru_cache
if not __debug__:raise RuntimeError('Keep assertions enabled')
assert Z%M==0 and W%Z==0
def lo(x):return Q(floorroot(x),Z)
def hi(x):return Q(ceilroot(x),Z)
def row(d,c=0):
    return tuple((i,-(-a*Z//1))for i,a in d.items() if i and a),c*Z//1
def solve(t,n):
    scan(t,n)
    A,l,edges=gram(t,n)
    f=Fan(t,n)
    assert set(f.W) and set(f.edges)==set(edges)
    T={j:[int(i<=j)for i in A] for j in A}
    if t=='D':T[n-1][-1]=-1
    D={j:sum(v*v for v in T[j])for j in A}
    assert all(A[i][j]==sum(a*b for a,b in zip(T[i],T[j]))for i in A for j in A)
    C=Counter()
    def terms(s):
        # Check the interior test directly from the contact intervals.
        u=[];r=[];idx=[]
        for j,m in s:
            a,b=labels[m]
            u.append(root(a*a,l[j])[0])
            r.append(root(b*b,l[j])[1])
            idx.append(j)
        a=sum(A[j][k]*v*w for j,v in zip(idx,r)for k,w in zip(idx,r))-2*W*W
        assert a>0
        yield row({j:-Q(v,W)for j,v in zip(idx,u)},-2*hi(Q(a,2*W*W)))
        if any(m not in (3,4,6,90)for j,m in s):return
        vals={j:Q({3:1,4:2,6:3,90:4}[m],l[j])for j,m in s}
        q=vals[idx[0]]
        ratios={j:lo(v/q) for j,v in vals.items()}
        if any(ratios[j]**2*q!=v for j,v in vals.items()):return
        # v=sqrt(q/2)*axis, computed in an orthonormal basis.
        axis=[sum(y*T[j][k]for j,y in ratios.items())for k in range(n)]
        a2=q*sum(z*z for z in axis)/2-1
        assert a2>0
        p={j:sum(v*w for v,w in zip(axis,T[j]))for j in A}
        for i in A:
            if q*p[i]**2!=2*D[i]*a2:continue
            C['cusps']+=1
            d2=Q(2*D[i],l[i])
            dis={}
            for j in A:
                if j==i:continue
                r=Q(A[i][j],D[i])
                dot=p[j]-r*p[i]
                assert dot>=0
                if dot:dis[j]=a2/(q*dot*dot)
            H=max([a2]+[l[j]*w for j,w in dis.items()])
            assert H>=d2/4
            for j,w in dis.items():
                C['moves']+=1
                r=Q(A[i][j],D[i])
                # Squared shift and gap relative to the sphere of n_i.
                L=2*w*(D[j]-A[i][j]*r)
                U=2*D[i]*w
                g=L-1-2*r*hi(U)
                G=L-1-2*r*lo(U)
                if g==G==0:C['tangent']+=1
                top=hi(min(4*H,max(abs(g),abs(G))))
                I=2*hi(w*l[j])
                if G<0:I=Q(0)
                if g>0:I=min(I,G/lo(d2))
                # Interpolate in eta in [0,1/d_i].
                max0=max(I,2*top)
                ds=hi(d2)
                last=min(top,ds)
                max1=max(I,2*last-last*last/ds)
                slope=lo(d2)*(max0-max1)
                assert slope>=0
                y=L-1+slope
                ci=(hi(Q(1,2*D[i]))if y>=0 else lo(Q(1,2*D[i])))*y-2*r*lo(w)
                yield row({i:ci,j:2*hi(w)},1+L-max0+slope)
    walls={s:list(terms(s))for s in f.W}
    # Check the chamber inequalities by converting each row back to
    # one ordinary simple normal with positive proportionality factor.
    chamber=[]
    for j in A:
        if t=='B' and j==n:v={n:1,n-1:-1}
        elif t=='D'and j>=n-1:v={j:1,n-2:-1}
        elif t=='D'and j==n-2:v={j:4,j-1:-2,n-1:-1,n:-1}
        else:v={j:2,j-1:-1,j+1:-1}
        e=[sum(a*T[i][k]for i,a in v.items()if i)for k in range(n)]
        assert e[j-1]>0
        norm=[int(i==j)-int(i==j+1)for i in A]
        if j==n and t=='D':norm[-2]=1
        assert e==[e[j-1]*a for a in norm]
        chamber.append(row(v))
    book=data('spire'+t+str(n))
    ids={name(s):s for s in f.W}
    order=[ids[k]for k in book['order']]
    assert len(order)==len(f.W)==len(set(order))
    live={s:{u for u in order if u!=s and f.compatible(s,u)}for s in order}
    assert all(s in live[u] for s in order for u in live[s])
    Y={i:row({i:hi(Q(1,2*D[i]))})[0]for i in A}
    P=[row({i:hi(Q(1,8*D[i])),j:hi(Q(1,8*D[j]))})[0]for i,j in f.edges]
    scale=Z*10**8
    stack=[([],order,book['proof'])]
    worst=None
    while stack:
        must,may,proof=stack.pop()
        assert proof
        if proof[0]is None:
            assert len(proof)==3 and may
            u,*rest=may
            stack.append((must,rest,proof[2]))
            stack.append((must+[u],[v for v in rest if v in live[u]],proof[1]))
            C['splits']+=1
            continue
        C['leaves']+=1
        floors=[0]*(n+1)
        prices=f.P[:]
        for s in must:
            floors=list(map(max,floors,f.W[s][4]))
        for s in must+may:
            for k,v in f.W[s][5].items():prices[k]=min(prices[k],v)
        lines=[(Y[i],floors[i]*(Z//M))for i in A if floors[i]>0]
        lines.extend((P[k],prices[k]*(Z//M))for k,(i,j)in enumerate(f.edges)if floors[i]+floors[j]<2*prices[k])
        lines.extend(a for s in must for a in walls[s])
        lines+=chamber
        L=0
        z=Counter()
        for idx,v in proof:
            assert type(idx)==type(v)==int and 0<=idx<len(lines) and v>=0
            r,c=lines[idx]
            L+=v*c
            for j,y in r:z[j]+=v*y
        # x dot T_i is expanded in the original orthonormal basis.
        q=sum(sum(v*T[j][k]for j,v in z.items())**2 for k in range(n))
        bound=2*scale*L-q
        assert bound>=2*scale**2,(t,n,must,bound-2*scale**2)
        val=10**12*bound//(2*scale**2)
        worst=val if worst is None else min(worst,val)
    assert C['leaves']==C['splits']+1
    print(t,n,'least lower in trillionths',worst,sorted(C.items()),flush=True)
    return C
if __name__=='__main__':
    stats=Counter()
    for n in range(36,40):
        for t in 'BD':stats.update(solve(t,n))
    print('connected 36-39',sorted(stats.items()))

