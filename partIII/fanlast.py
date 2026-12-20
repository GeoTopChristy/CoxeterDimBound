"""Last connected cases. Solve the horizontal equations rather than
substituting the four proposed null vectors."""
from fancycle import *
def solve0(rows):
    A=[list(map(Q,a))for a in rows]
    assert all(len(x)==len(A)+1 for x in A)
    for j in range(len(A)):
        k=next(i for i in range(j,len(A))if A[i][j])
        A[k],A[j]=A[j],A[k]
        A[j]=[u/A[j][j]for u in A[j]]
        for k in range(len(A)):
            if k!=j and A[k][j]:A[k]=mix(A[k],A[j],A[k][j])
    return [x[-1] for x in A]
def nullcuts(E,h):
    t,n=E.t,E.n
    d=n-17
    def T(i):return [int(k<=i)for k in range(1,n+1)]
    def normal(j):return [0]+[int(k==j+1)-int(k==j) for k in range(1,n+1)]
    R={j:normal(j)for j in E.I}
    if t=='D':R[n][-2]=-1
    R[n+1]=[1]+T(3);R[n+2]=[3]+T(11)
    def lor(a,b):return dot(a[1:],b[1:])-a[0]*b[0]
    L=list(range(1,8))+[n+1]
    B=list(range(9,17))+[n+2]
    S=list(range(18,n+1))
    marks=dict(zip(B,[2,4,6,5,4,3,2,1,3]))
    K=linear(R,marks)
    assert K==[9]+[3]*8+[1]*9+[0]*d
    assert lor(K,K)==0 and all(-lor(K,R[i])=={8:2,17:1}.get(i,0)for i in R)
    assert all(lor(R[i],R[j])==0 for a,b in combinations([B,L,S],2)for i in a for j in b)
    assert all(lor(R[i],R[j])<=0 for i,j in combinations(R,2))
    def lengths(J):
        G=[[lor(R[i],R[j])for j in J]for i in J]
        out=[]
        for j in range(len(G)):
            v=solve0([r+[int(i==j)]for i,r in enumerate(G)])
            assert min(v)>0
            out.append(v[j]*G[j][j])
        return out
    assert min(lengths(L))==4
    D=lengths(S)
    assert D[:2]==[2,4]and all(x>4 or Q(1,4)<1/x<Q(1,2)for x in D[2:])
    def point(k):
        # First fix the time coordinate to zero. Add a multiple of K
        # to make the representative null, as <Z,K>=-2.
        rows=[R[i][1:]+[0]for i in L+B+S if i!=k]
        z=[Q(0)]+solve0(rows+[K[1:]+[-2]])
        A=mix(z,K,-lor(z,z)/4)
        assert A[0]>0 and not lor(A,A)and lor(A,K)==-2
        assert -lor(A,R[k])==Q(2,marks[k])
        return A
    assert lor(point(9),point(16))==-2 and marks[16]==1
    k=9 if h==2 else 15 if n==23 else 13
    z=point(k);cuts=[]
    for j in ([n]if t=='B'else [n-1,n]):
        Y=[0]+mix(E.T[j],T(17),1)
        assert lor(Y,Y)==d and lor(Y,z)==lor(Y,K)==0
        assert all(lor(Y,R[q])==0 for q in L+B+S if q!=j)and lor(Y,R[j])<0
        for r0,m in [(19,2),(18,1)]:
            v=[0]+mix(T(r0),T(17),1)
            assert all(lor(v,R[q])==-int(r0==q)for q in L+B+S)
            assert lor(K,v)==lor(z,v)==0 and lor(R[17],v)==1 and lor(v,v)==lor(Y,v)==m
        A=mix(mix(z,Y,-h),K,-Q(d*h*h,4))
        assert lor(A,A)==0 and lor(A,K)==-2
        if h==1:
            assert not lor(A,R[17])
            bound=Q(2,marks[k])
        else:
            assert h==2 and k==9
            A=mix(A,K,-1)
            bound=2*sq(2)
        coeff={i:A[i]-A[i+1]for i in range(1,18)}
        assert A[18:]==[h*x for x in E.T[j][17:]]
        coeff[j]=h
        cuts.append(line(coeff,A[0]*sq(2)-bound))
    return cuts
def last():
    book=read('lastc23')
    for n in (23,22):
        left=[];N=str(n);Q0={1:[],2:[]}
        for t in 'BD':
            E=Frame(t,n)
            idx={fan.name(s):s for s in E.f.W}
            assert '1.15'in idx
            for row in table('fork'+N):
                ty,z,k=row.split()
                if t!=ty:continue
                key=t+N+'_'+k
                if key not in book:left.append(row);continue
                S=k.split('+')
                assert z=='c3'and {'3','11'}<=set(S)and '1.15'not in S
                G=batch(E,[idx[x]for x in S])
                proofs=iter(book.pop(key))
                assert G
                for h in (1,2):
                    cuts=nullcuts(E,h)
                    choices=Pair(t).more(False)if n==23 and h==1 else simple(Small(t,n))
                    for R in choices:
                        for Y in G:Q0[h].append(verify_bound(E,Y+cuts+R,next(proofs)))
                assert not list(proofs)
        assert left==table('lastc'+N)and len(left)==(0 if n==23 else 46)
        assert [len(Q0[j])for j in [1,2]]==([452,12]if n==23 else [30,30])
        print(n,'connected remaining',len(left),'certificates and least x1e12',[(j,len(a),min(a))for j,a in Q0.items()],flush=True)
    assert not book
if __name__=='__main__':last()
