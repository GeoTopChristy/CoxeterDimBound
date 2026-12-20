"""Recheck the triangle screen and the quadratic certificates in other coordinates."""
import shale as sh
from central import spectrum
from trusscheck import lower,up
from sprigcheck import gram
from itertools import combinations,product
from fractions import Fraction as Q

def triangles(f,data):
    # Unscaled inverse Gram. Retain all contact positions simultaneously.
    A,C=gram('D22')
    assert set(A)=={1}
    P={m:(a,b)for m,a,b in spectrum()}
    P[9]=(Q(939,1000),Q(1))
    P[90]=(Q(1),Q(1))
    count=0
    for k,(p,listed)in enumerate(data):
        if k in (2,4):continue
        I=tuple(i-1 for i in f.edges[k])
        def after(i,j,l):return C[j][l]-C[i][j]*C[i][l]/C[i][i]
        D={i:[[after(i,j,l)for l in range(22)]for j in range(22)]for i in I}
        assert all(v>=0 for i in I for r in D[i]for v in r)
        assert all(D[i][j][j]>=1 for i in I for j in range(22)if i!=j)
        dd={j:[m for m,v in P.items()if max(D[i][j][j]for i in I)*v[0]**2<=1]for j in range(22)}
        def n2(G,S,end=0):
            return sum(G[j][l]*({3:Q(1,4),4:Q(1,2),6:Q(3,4),90:Q(1)}.get(m,P[m][end]**2)if j==l else P[m][end]*P[n][end])for j,m in S for l,n in S)
        seen=set()
        for r in range(1,5):
            for J in combinations([j for j in reversed(dd)if dd[j]],r):
                E=tuple((j,3)for j in J)
                small=[n2(D[i],E)for i in I]
                if max(small)>1 or min(small)>=1:continue
                for labels in product(*(dd[j]for j in J)):
                    S=tuple(zip(J,labels))
                    small=[n2(D[i],S)for i in I]
                    if max(small)>1 or min(small)>=1:continue
                    h=n2(C,S)-1
                    if h<=0:
                        assert n2(C,S,1)<=1 or S==((0,4),)
                        continue
                    count+=1
                    Y=[]
                    for i,l in zip(I,small):
                        g=1-up(1/C[i][i])
                        if l==1:Y.append(g);continue
                        y=lower(h)/(up(h+1-l)+up(1-l))
                        t=n2(D[i],S,1)
                        if t>1 or t==1 and all(m!=9 or j==i for j,m in S):
                            y=min(y,g)
                        Y.append(y)
                    x,y=Y
                    i,j=I
                    c=lower(C[i][j]**2/(C[i][i]*C[j][j]))
                    if (1-max(x,c*y))*(1-max(y,c*x))>p:
                        seen.add(tuple(sorted((z+1,m)for z,m in S)))
        assert seen<=listed,(k,seen-listed)
    print('triangle checks',count)
def coordinates(f,L,E,cert):
    # X coordinates. x^2=sum (X_i-X_{i-1})^2/2 with the two actual leaves.
    n=22
    T=[[Q()for j in range(n+1)]for i in range(n+1)]
    T[0][0]=-Q(200001,200000)
    for i in range(1,21):
        T[i][i]+=Q(1,2)
        if i>1:
            T[i-1][i-1]+=Q(1,2)
            T[i][i-1]-=Q(1,2)
    for i in (21,22):
        T[i][i]+=Q(1,4)
        T[20][20]+=Q(1,4)
        T[i][20]-=Q(1,4)
    for i,w in cert:
        if i<len(L):
            u,v=L[i]
            T[0][0]+=Q(w*v,10**17)
            for j,a in u:T[j][0]-=Q(w*a,2*10**17)
        else:
            k,p=E[i-len(L)];x,y=f.edges[k]
            a,b=[up(Q(1,2*j if j<=20 else 44))for j in (x,y)]
            c=Q(w,10**8)
            T[0][0]+=c*(1-p)
            T[x][0]-=c*a/2;T[y][0]-=c*b/2
            T[y][x]+=c*a*b/2
    for k in range(22,0,-1):
        assert T[k][k]>0
        for i in range(k):
            if T[k][i]:
                c=T[k][i]/T[k][k]
                for j in range(i+1):T[i][j]-=c*T[k][j]
    assert T[0][0]>0
    return sum(i>=len(L)for i,w in cert)
def run():
    orig=sh.check
    try:
        f=sh.Fan('D',22)
        triangles(f,sh.exceptions(f))
        sh.check=coordinates
        sh.verify()
    finally:sh.check=orig
    print('energy exceeds 1.000005')
if __name__=='__main__':run()
