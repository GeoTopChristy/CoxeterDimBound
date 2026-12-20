"""The last D24+A1 cusp. R29 and R31 are never assumed."""
from cone25 import (R,gram,lor,mul,add,lin,dot,T,W,Q,hi,root,solve,finite,invert,kernel,combinations,json)
if not __debug__:raise RuntimeError("assertions required")
P=W(2,(2,1))
known=set(range(1,29))|{30}
K=W('9/2',(7,1),(25,'1/2'))
H=[1,2,3,4,5,6,26,30]
S=list(range(8,25))
def setup():
 assert lor(P,P)==-2
 for j in known:
    assert gram(j,j)==1
    assert all(gram(i,j) in (0,Q(-1,2))for i in known if i!=j)
    assert -lor(P,R[j])=={2:1,27:4,28:5,30:3}.get(j,0)
 # Original vertex roots in chart order, followed by the isolated root.
 B=[26]+list(range(3,26))+[1]
 edges={(i,i+1)for i in range(1,23)}|{(22,24)}
 for i,j in combinations(range(1,26),2):
    assert gram(B[i-1],B[j-1])==(-Q(1,2)if (i,j)in edges else 0)
 for j,t in [(2,[2,25]),(27,[10]),(28,[14,25]),(30,[24,25])]:
    assert [i+1 for i,k in enumerate(B)if gram(k,j)]==t
    if j!=2:assert gram(j,2)==0
 assert lor(K,K)==0
 assert {i:-lor(K,R[i])for i in known if lor(K,R[i])}=={7:1,25:1,27:1,28:2}
 assert set(H+S)=={i for i in known if lor(K,R[i])==0}
 assert not any(gram(i,j)for i in H for j in S)
 m=kernel([[gram(i,j) for i in H] for j in H])
 assert min(m)==1 and lin([R[i]for i in H],m)==K
 G=[[gram(i,j)for i in S]for j in S]
 assert all(G[i][j]==[1,-Q(1,2)][abs(i-j)] if abs(i-j)<=1 else G[i][j]==0 for i in range(17)for j in range(17))
 C=invert(G)
 assert min(map(min,C))>0
 for i in range(17):
    assert C[i][i]>Q(3,2) and C[i][i] not in (2,4)
 for i,j in combinations(range(17),2):
    s=C[i][i]+C[j][j]+2*C[i][j]
    assert s>=4 and (s==4)==((i,j)==(0,16))
 assert [r[0]+r[-1]for r in C]==[2]*17
 assert add(K,mul(-1,add(*(R[j]for j in S))))==R[32]
 assert gram(7,32)==0 and all(gram(32,j)in (0,-Q(1,2))for j in known)
 print('affine factor',H,'marks',list(map(int,m)),'other factor A17, only contacts 8 and 24')
 return C
def shift(C,drop,j):
 assert len(drop)==1 and drop[0]in H and j in S
 J=[i for i in H+S if i!=drop[0]]
 U=[K]+[R[i]for i in J]
 y=(Q(0),)+tuple(solve([u[1:]for u in U],[-2]+[0]*24))
 z=add(y,mul(lor(y,y)/4,K))
 assert lor(z,z)==0 and lor(z,K)==-2 and all(not lor(z,R[i])for i in J)
 assert lor(z,R[drop[0]])<0
 c=C[S.index(j)]
 v=add(z,mul(-2,lin([R[i]for i in S],c)),mul(2*c[S.index(j)],K))
 assert lor(v,v)==0 and lor(v,K)==-2 and lor(v,R[j])==-4
 assert all(not lor(v,R[i])for i in J if i!=j)
 assert lor(v,add(R[32],K))==0
 return add(v,mul(2,K))
def inequality(C,tag,extra):
 if tag=='p0':return (Q(1),)+(Q(0),)*25,hi(2)
 if tag[0]=='pos':
    assert not extra
    return shift(C,*tag[1:]),Q(4)
 if tag[0]=='wall':
    assert tag[1]in known
    return mul(-1,R[tag[1]]),Q(0)
 I,J=map(tuple,tag)
 assert set(I)<=set(range(1,26)) and set(J)<=({26,27,28,30,32}if extra else {26,27,28,30})
 w,d=finite(I,J,False)
 u=(Q(1),)+w
 assert -lor(u,u)==d>0 and not any(lor(u,R[j])for j in J)
 return u,hi(2*d)
def check(C,data,extra):
 Z=(Q(0),)*26;total=Q(0)
 for h,tag in data:
    assert type(h)==int and h>0
    mu=Q(h,10**12)
    U,t=inequality(C,tag,extra)
    Z=add(Z,mul(mu,U))
    total+=mu*(-lor(P,U)-t)
 a,d,e=Z[:3]
 square=2*((d+e-a)**2+dot(Z[3:],Z[3:]))+(d-e)**2
 assert square==2*lor(Z,Z)+lor(P,Z)**2
 value=2*total-square
 assert value>1
 print('B=1'if extra else 'B>=2',len(data),'terms, norm bound x1e10 floor',value*10**10//1)
def verify():
 C=setup()
 large,unit=json.loads((root/'spinend25.json').read_text())
 check(C,large,False)
 check(C,unit,True)
 print('D24 with far leaf of radius 2 excluded')
if __name__=='__main__':verify()
