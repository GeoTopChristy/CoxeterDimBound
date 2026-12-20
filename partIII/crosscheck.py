"""Independent checks on the finite-component tables, ranks 25 to 39."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt
import tower, ridge, reduce26, near30, near32, near33
if not __debug__: raise RuntimeError('assertions required')
Z=10**15
lo5=Q(isqrt(5*Z*Z),Z)
assert lo5**2<5<(lo5+Q(1,Z))**2
b5=(3+lo5)/8,(3+lo5+Q(1,Z))/8
def tree(s,b):
    r=int(s[1:])
    t=s[0]
    parent=list(range(r-1))
    if t=='D':parent[-1]=r-3
    if t in 'EX':parent[-1]=2
    assert t in 'ABDEFXHI'
    w=[Q(1,4)]*(r-1)
    if t=='B':w[-1]=Q(1,2)
    if t=='F':w[1]=Q(1,2)
    if t in 'HI':w[0]=b
    @lru_cache(None)
    def det(V):
        if not V:return Q(1)
        x=max(V)
        U=V-{x}
        d=det(U)
        if x and parent[x-1]in U:
            d-=w[x-1]*det(U-{parent[x-1]})
        assert d>0
        return d
    V=frozenset(range(r))
    diag=[det(V-{i})/det(V) for i in range(r)]
    def path(i,j):
        if i==j:return {i},Q(1)
        if i>j:i,j=j,i
        W,h=path(i,parent[j-1])
        return W|{j},h*w[j-1]
    def k(i,j):
        W,h=path(i,j)
        return h*det(V-W)**2/(det(V-{i})*det(V-{j}))
    return diag,[[k(i,j)for j in range(r)]for i in range(r)]
def exterior():
    assert 8*Q(9,10)**3-4*Q(9,10)**2-4*Q(9,10)+1<0
    tot=0;hits=0
    for s,(bound,intervals) in sorted(ridge.qdata.items()):
        l,C=tree(s,b5[0]);u,T=tree(s,b5[1])
        if s[0]=='H':assert bound==0
        if s=='I2':assert 0<=bound<=800
        assert all(x>=Q(bound**2,10**6) for L in (C,T) for row in L for x in row)
        if s[0]not in 'HI':
            a,c,e,_=tower.build('E'if s[0]=='X'else s[0],len(l))
            for i,d in enumerate(l):
                assert d==Q(a[i]*c[i][i],e)
                for j in range(len(l)):
                    assert C[i][j]==Q(c[i][j]**2,c[i][i]*c[j][j])
        for d,D in zip(l,u):
            assert D>=d>=1
            if s=='I2':assert d>Q(289,100)
            for v,V in [(Q(1,4),)*2,(Q(1,2),)*2,b5,(Q(3,4),)*2,(Q(81,100),Q(1))]:
                if d*v>=1:continue
                assert any(a<=24*d*v and 24*D*V<=b for a,b in intervals),(s,d,v,V)
                hits+=1
            tot+=1
    print('exterior:',len(ridge.qdata),'types,',tot,'positions,',hits,'contact intervals')
def choices(n,ds):
    types=sorted((Q(v,r),r,t+str(r),v)for r,t,u,v in ds if r<=n)
    seeds=[(0,(),0)]+[(r,(t.lower()+str(r),),u)for r,t,u,v in ds if u<v and r<=n]
    for j in range(1,4):
        if 1+8*j<=n:seeds.append((1+8*j,('a1',)+('E8',)*j,172721240 if j==1 else 281250000*j))
    def fill(r,start,F,w):
        if r==0:
            yield tuple(sorted(F,key=lambda s:(-int(s[1:]),s))),w
            return
        for i in range(start,len(types)):
            rate,k,s,y=types[i]
            if k>r: continue
            if y*r>=(10**9-w)*k:break
            yield from fill(r-k,i,F+(s,),w+y)
    for r,F,w in seeds:
        yield from fill(n-r,0,F,w)
def check_matrix():
    seen=0
    for t,r in tower.shapes():
        s=t+str(r)
        L,C=tree(s,b5[0])
        a,c,e,_=tower.build('E'if t=='X'else t,r)
        for i,d in enumerate(L):
            assert d==Q(a[i]*c[i][i],e)
            for j in range(r):
                assert C[i][j]==Q(c[i][j]**2,c[i][i]*c[j][j])
        seen+=1
    print('inverse matrices:',seen)
def forests(ds):
    for n in range(39,24,-1):
        cost=(ds if n>=34 else near33.better(ds)if n==33 else near32.extra32(ds)if n>=31 else near30.set30(ds))
        ref=ridge.residue(n,cost)
        alt=sorted(choices(n,cost))
        assert alt==ref
        print(n,'raw entries',len(alt))
if __name__=='__main__':
    exterior()
    import reduce25
    exterior()
    check_matrix()
    forests(tower.table())
