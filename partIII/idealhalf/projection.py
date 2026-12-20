"""Independent Euclidean projection checks, not using the minor formula.
Use rational coordinates in the basis of the finite simple roots; the omitted
leaf is the last (mark 1). Project to the affine span of the selected vertices.
"""
from fractions import Fraction as Q
from itertools import combinations
from ideal import affirm
if not __debug__: raise RuntimeError('Enable assertions')
def solve(C,b):
    n=len(C)
    A=[list(row)+[t] for row,t in zip(C,b)]
    for i in range(n):
        a=A[i][i]
        assert a>0
        A[i]=[x/a for x in A[i]]
        for j in range(n):
            if j==i:continue
            if A[j][i]:
                A[j]=[x-A[j][i]*y for x,y in zip(A[j],A[i])]
    return [v[-1]for v in A]
def run(n):
    if n==7:
        m=[4,2,3,2,1,3,2,1]
        parent=[0,0,2,3,0,5,6]
    else:
        m=[6,3,4,2,5,4,3,2,1]
        parent=[0,0,2,0,4,5,6,7]
    g=[[Q(i==j) for j in range(n+1)]for i in range(n+1)]
    for k,j in enumerate(parent,1):g[k][j]=g[j][k]=-Q(1,2)
    S=[row[:n] for row in g[:n]]
    v=[solve(S,[Q(int(j==k),m[k])for j in range(n)])for k in range(n+1)]
    for k,y in enumerate(v):
        assert 1+sum(g[n][j]*y[j] for j in range(n))==(k==n)
    def dot(x,y):
        return sum(x[i]*z*y[j]for i,row in enumerate(S) for j,z in enumerate(row) if z)
    gram=[[dot(x,y)for x in v]for y in v]
    labels,d,_=affirm(n,True)
    assert labels==m
    def inner(i,j,origin):
        return gram[i][j]+gram[origin][origin]-gram[i][origin]-gram[j][origin]
    total=0
    for size in range(1,n+2):
        for subset in combinations(range(n+1),size):
            p=subset[0]; others=subset[1:]
            A=[[inner(i,j,p)for j in others]for i in others]
            for k in range(n+1):
                b=[inner(i,k,p)for i in others]
                sol=solve(A,b)
                norm=inner(k,k,p)-sum(x*y for x,y in zip(sol,b))
                assert norm==d(k,subset) and norm>=0
                total+=1
    print('E',n,'orthogonal projection comparisons',total)
def main():
    run(7);run(8)
    print('All projections agree with the minor formula.')
if __name__=='__main__':main()

