"""Validate low-rank first-round direction estimates without reading the
original contact lists.  Each coordinate is updated from all possible walls,
using a finer grid and a simultaneous two-coordinate Cauchy bound.
"""
from math import isqrt
from itertools import combinations,product
from collections import Counter
from pathlib import Path
import json
from forestgeom import M,Z,J,root,Geometry,probe,walk
if not __debug__:raise RuntimeError('Keep assertions enabled.')
base=Path(__file__).resolve().parent

def boxes(d):
    # The leading entry is the case of no exterior contact.
    assert d in (6,8,9,10,11,12)
    p=[(0,0,False)]
    a=[(6,6),(8,8),(9,10),(10,11),(11,12),(12,12),(12,13),(13,16),(16,20),(20,24)]
    for i,j in a:
        if i>=d:p.append((i,j,True))
    for i in range(2*d,24,3):p.append((i,min(i+3,24),False))
    # Coverage at every whole tick, and between consecutive ticks.
    assert all(any(i==v and j==v and one for i,j,one in p)for v in (6,8) if v>=d)
    assert all(any(i<=v<j and one for i,j,one in p)for v in range(max(d,9),24))
    assert all(any(i<=v<j and not one for i,j,one in p)for v in range(2*d,24))
    return p

def single(G):
    # m<2. Four contacts split into two pairs each of norm^2>=1,
    # and cross terms are positive.  Thus at most three positions.
    H=G.H
    opts={}
    for i in G.I:
        assert 3*G.d[i]*G.D[i]>=4*G.k
        r,s=root(G.d[i]*Z*Z)
        w={m:G.W[i][m] for m in (3,4,5,6)}
        # beta=p/200 to (p+1)/200. Includes unbounded-wall contacts
        # up to the proven norm cutoff beta<sqrt(3/2)<1.23.
        w.update({p:(p*r//100,((p+1)*s+99)//100)for p in range(180,246)})
        assert 123**2*G.d[i]*G.D[i]>20000*G.k
        opts[i]={m:t for m,t in w.items()if t[0]**2*G.D[i]<2*H}
    for n in (1,2,3):
        for T in combinations(G.I,n):
            def cost(a):
                return sum(a[i]*G.C[j][k]*a[l] for i,j in enumerate(T)for l,k in enumerate(T))
            if cost([G.W[i][3][0]for i in T])>=2*H:continue
            for labels in product(*(opts[i]for i in T)):
                A,B=zip(*(opts[i][j]for i,j in zip(T,labels)))
                m=cost(A)
                if m>=2*H:continue
                u=cost(B)
                if m<=H<u:
                    assert n==1 and labels[0] in (3,4,6)
                    assert G.d[T[0]]*G.D[T[0]]*{3:1,4:2,6:3}[labels[0]]==4*G.k
                    u=m=H
                def proj(v):return [sum(w*G.C[j][i]for i,w in zip(T,v))**2 for j in G.I]
                yield m,u,proj(A),proj(B)

def directions(G,solos,status,d,l,target,counts):
    H=G.H; step=H//24
    assert H==step*24 and (d<=l<=12 if status==2 else l==0)
    I=G.ideal(status)
    C=[min(y,J(1,2)) for y in I]
    A=[]
    regions=boxes(d)
    for m,u,L,R in solos:
        for q,z,one in regions:
            if q>=18 or (one and u<H):continue
            y=u-H+step*z
            x=m-H+step*q
            if q:x=max(x,step*(q if one else d))
            elif status:x=max(x,H//2)
            if status==2:
                x=max(x,step*l)
                if z<l:
                    if 2*y<=H:continue
                    x=max(x,H//2)
            if y<=0 or x>y or 2*x>=u:continue
            assert x>0
            use=[]
            for i in G.I:
                if R[i]<=2*x*G.D[i]:continue
                # Both inequalities on t^2 hold where this wall cuts ray i.
                v=max(J(x*G.D[i],R[i]),J(x,x+H-step*q))
                if v<C[i]:use.append((i,v))
            if not use:continue
            allY=[G.direction(i,x,y,L[i],R[i],I)for i in G.I]
            A.append((use,allY))
    counts['one_wall']+=len(A)
    def bad(V):
        # Compare with an upper bound on K rounded on our 6e18 grid.
        for i in G.I:
            for j in range(i+1):
                if Z*(V[i]+V[j])**2>=2*target*M*(Z+G.K[i][j][1]):
                    return True
        return False
    current=[0]*G.n
    while True:
        nxt=C[:]; remain=[]
        for opts,V in A:
            if bad(list(map(max,current,V))):continue
            remain.append((opts,V))
            for i,v in opts:nxt[i]=min(nxt[i],max(v,V[i]))
        counts['iterations']+=1
        if nxt==current:return current
        assert all(n>=v for n,v in zip(nxt,current))
        current=nxt;A=remain

def verify(data):
    from firstlow import generic
    stats=Counter()
    total=0
    for s in sorted({key.split(':')[0]for key in data},key=lambda k:(int(k[1:]),k)):
        G=Geometry(s)
        L=list(single(G))
        stats['raw']+=len(L)
        for name in data:
            t,u,d,l=name.split(':')
            if s!=t:continue
            status,d,l=map(int,(u,d,l))
            assert status in (0,1,2)
            val,tree=data[name]
            Y=directions(G,L,status,d,l,val,stats)
            initial=list(map(max,Y,([J(1,4)]*G.n if status else G.base)))
            b=generic(s,status,d,l,val)
            S,m,n=probe(G,b,status,boxes(d),l)
            stats.update(cases=m,active=n,trees=1)
            stats.update(walk(G,b,S,status,val,tree,initial,{}))
            total+=1
        if s in ('D4','X8','D12'):print('through',s,sorted(stats.items()),flush=True)
    assert len(data)==total
    return stats
if __name__=='__main__':
    stats=verify(json.loads((base/'firstlow.json').read_bytes()))
    assert stats['trees']==1090 and stats['splits']+stats['leaves']==118222
    print('all components',sorted(stats.items()))
    print('firstlow component estimates checked',stats['trees'],'trees',stats['splits']+stats['leaves'],'nodes')

