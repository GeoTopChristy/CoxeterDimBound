"""All simply-laced ideal maxima, link rank 23 or 24. stdlib only."""
from fractions import Fraction as Q
from itertools import combinations
from functools import lru_cache
if not __debug__: raise RuntimeError('Run without -O')
def affirm(r,export=False):
    # star, mark at centre, followed by arms
    arms={6:[[2,1],[2,1],[2,1]],7:[[2],[3,2,1],[3,2,1]],8:[[3],[4,2],[5,4,3,2,1]]}[r]
    marks=[{6:3,7:4,8:6}[r]]
    G=[[Q(i==j) for j in range(r+1)] for i in range(r+1)]
    for arm in arms:
        prev=0
        for m in arm:
            i=len(marks);marks.append(m)
            G[prev][i]=G[i][prev]=-Q(1,2)
            prev=i
    assert len(marks)==r+1 and min(marks)==1
    for row in G: assert sum(x*m for x,m in zip(row,marks))==0
    @lru_cache(None)
    def det(S):
        # exact cofactor recursion at first row
        if not S:return Q(1)
        i=S[0]
        others=S[1:]
        # For a forest, determinant terms consist only of fixed points and disjoint edges.
        return det(others)-sum(G[i][j]**2*det(tuple(x for x in others if x!=j))
                               for j in others if G[i][j])
    verts=tuple(range(r+1))
    assert det(verts)==0
    for mask in range(1,1<<(r+1)):
        assert det(tuple(i for i in verts if not (mask>>i)&1))>0
    def loss(i,S):
        if i in S:return Q(0)
        T=tuple(k for k in verts if k not in S)
        return det(tuple(k for k in T if k!=i))/(det(T)*marks[i]**2)
    def d(i,j):return loss(i,[j])
    for i in verts:
        for j in verts: assert d(i,j)==d(j,i)
    def lows(V,stop):
        out=[None]*stop
        for k in range(1,r+2):
            for S in combinations(verts,k):
                w=sum(marks[i] for i in S)
                if w>stop:continue
                q=max(loss(i,S) for i in V)
                if out[w-1] is None or q<out[w-1]:out[w-1]=q
        return out
    if export:
        return marks,lambda i,j:loss(i,j if isinstance(j,tuple) else [j]),lows
    if r==6:
        assert all(d(i,j)==Q(8,3) for i,j in combinations([2,4,6],2))
        return
    if r==7:
        grid=[2,0,5];single=[3,2,0,5,6]
        assert d(4,7)==3
        assert all(d(i,4)+d(i,7)==3 for i in grid)
    else:
        grid=[0,4,5];single=[3,2,0,4,5,6,7]
        assert d(3,8)==2 and min(d(i,8) for i in grid)>=Q(3,2)
    assert min(marks[i] for i in single)>=2
    assert min(marks[i] for i in grid)==(3 if r==7 else 4)
    assert max(d(i,j) for i,j in zip(single,single[1:]))<=Q(1,3)
    assert max(d(i,j) for i,j in zip(grid,grid[1:]))<=(Q(1,6) if r==7 else Q(1,10))
    assert max(d(i,j) for i,j in combinations(grid,2))>=Q(1,6)
    a,b=lows(single,4),lows(grid,7)
    print('E',r,'path',','.join(map(str,a)),'grid',','.join(map(str,b)))
    for w,v in enumerate(a,1):
        assert v>=1-Q(1,3) or v>=Q(4,w*w)
    assert Q(4*2,25)<Q(1,3) and Q(17,3)**2>32 # (2-sqrt(2))^2 > 1/3
    for w,v in enumerate(b,1):
        assert v*max(1,Q(w*w,4))>=(Q(5,12) if r==7 else Q(1,2))
    assert Q(8**2,4*24)>Q(1,2)
def pairs():
    c={7:Q(7,16),8:Q(3,8)}
    K={(7,7):Q(147,100),(7,8):Q(108,100),(8,8):Q(1)}
    def var(i,p): # p = probability of ordinary endpoint, 1-p of grid
        return Q(3,4)*(2*p-p*p) if i==7 else Q(3,2)*p*(1-p)
    def fcheck(z,x):assert x**2+2*x*z+z*z>=16*x and x+z>0
    for ij,U in K.items():
        i,j=ij
        # ideal witness: for 77,88 take the average of both bounds
        if i==j:
            b=Q(4,3) if i==7 else Q(1)
            assert U>=b and b/4<=c[i]
        else:assert c[8]+1/(4*c[8])<=U
        for k in ij:
            a=Q(1,12) if k==7 else Q(1,20)
            assert c[k]+4*a/(c[k]+a)<=U
        rem=1-sum(Q(5,12) if k==7 else Q(1,2) for k in ij)
        fcheck(U,rem)
        p=Q(1,4)
        base=Q(23-i-j+1,8)
        gap=base+sum(var(k,p) for k in ij)-3*p-(1-p)*U
        assert all(var(k,p)>=(1-p)*c[k] for k in ij)
        assert gap>=0
        print('Two factors',ij,'margin',gap)
    triples=[
        ((7,7,7),[Q(1,3)]*3,Q(4,9)),
        ((7,7,8),[Q(3,8),Q(3,8),Q(1,4)],Q(1,4)),
        ((7,8,8),[Q(1,2),Q(1,4),Q(1,4)],Q(0)),
        ((8,8,8),[Q(1,3)]*3,Q(0))]
    for t,p,base in triples:
        assert sum(p)==1 and all(var(k,a)>=(1-a)*c[k] for k,a in zip(t,p))
        lo=base+sum(var(k,a) for k,a in zip(t,p))
        hi=sum(a*K[t[:i]+t[i+1:]] for i,a in enumerate(p))
        assert lo>=hi
        print('Three factors',t,'lower',lo,'upper',hi,'margin',lo-hi)
def main():
    for r in (6,7,8):affirm(r)
    for r in range(1,25):
        assert Q(r*(r+2),6*(r+1))>=Q(r+1,8)
    assert Q(8,9)>=Q(7,8)
    assert all(Q(r+1,8)>=2 for r in (15,16,17))
    pairs()
    print('All arithmetic claims passed. The equality case uses positive interior height.')
if __name__=='__main__':main()

