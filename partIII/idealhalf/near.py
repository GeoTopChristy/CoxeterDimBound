"""Check two-cusp inequalities with c4 and c10 present, simply-laced."""
from fractions import Fraction as Q
from fork import run
from path import M,down
from ideal import affirm
if not __debug__: raise RuntimeError("Enable assertions")
def checks(r,W,ok,cost,row):
    # X_j = x.omega_j. val is the upper bound for M_i(X) plus D*a_i.
    def make(i,k,j=0,m=1,h=0,D=0,val=1):
        # right shift to k; left shift by -h*n1 if i=2 or shift in E7 at j
        tip=k>r-2
        L=Q((r if tip else k)-i,2)+D+h*h+Q(2*j*(i-j),i*m*m)
        c={i:L/2-Q(1,i)-1-h-Q(2*j,i*m),k:2 if tip else 1}
        if j:c[j]=Q(2,m)
        if h:c[1]=2*h
        return row({b:M*z for b,z in c.items()}, L*down(i,2)+down(2,i)-val*M)
    def fsets(F,absent=()):
        assert all(S in W and all(T in ok[S]for T in F if S!=T) for S in F)
        def loop(F,A):
            yield F
            for j,S in enumerate(A):
                yield from loop(F+(S,),[T for T in A[j+1:]if T in ok[S]])
        return list(loop(F,[S for S in W if S not in absent and all(S in ok[T]for T in F)]))
    def prove(name,family,cuts):
        scores=[(cost(F,rows)[1],F,j)for F in family for j,rows in enumerate(cuts)]
        print(name,len(family),len(cuts),'min x 10^9',min(scores),flush=True)
        assert min(scores)[0]>M
    fixed=((4,),(10,))
    assert (1,1) in W
    high=fsets(fixed,((1,1),))
    wide=row({1:M,2:M//2},2*M)
    prove('high',high,[[wide]]+[[make(2,k,h=2)]for k in range(r-8,r-1)])
    unit=fsets(fixed+((1,1),))
    # A linear expression (q,c) is evaluated as c - sum q_i X_i.
    def lin(*params):
        A={};t=Q(0)
        for z,(a,b) in params:
            t+=z*b
            for i,w in a.items():A[i]=A.get(i,0)+z*w
        return A,t
    def bound(pair,v):
        a,b=pair
        return row({i:M*z for i,z in a.items()},M*(b-v))
    a=({2:Q(1,2)},1)
    # old D coordinate measured at left shift 1
    def Wm(m,k=0):
        if m==0:return ({1:2,2:-1},2) # origin of D
        if m==-1:return ({1:2,2:-2,3:2},4) # other near tip
        if k:assert m==r-2 and k in (r-1,r)
        return ({1:2,2:Q(m,4)-2,k or m+2:2 if k else 1},Q(m,2)+2)
    X=Wm(8);L=Q(r-10,2)
    def inverse(k,b):
        Y=Wm(r-2,k)
        if b==-1:
            # right height at least 2, drop to 2, M' <= 4 - 2M_X
            return bound(lin((2-2*L,a),(2*L,X),(2,Y)),4)
        if b==1:T=Wm(0);d=4;f=Q(1,3)
        elif b==2:T=Wm(-1);d=4;f=Q(1,4)
        else:
            m=6 if b==0 else 9-b
            T=Wm(8-m);d=Q(m,2);f=Q(2,m)
        E=lin((2-f*d-L,a),((L+f*f*d)/2-1-f,X),(1,Y),(f,T))
        return bound(E,1 if b in (7,8) else Q(2,3))
    end=[(0,2),(2,2),(3,3),(4,4),(5,3),(6,2)]
    # swap the fork leaves (also swaps the subset F) so E7 uses leaf r.
    e7=[make(8,r,j=j,m=m) for j,m in end]
    prove('unit/high',unit,[[p,inverse(r,-1)] for p in e7])
    prove('unit/unit',unit,[[p,inverse(k,b)]for p in e7 for k in (r-1,r)
                            for b in (0,1,2,4,5,6,7,8)])
def geometry():
    marks,d,L=affirm(7,True)
    path=[1,3,2,0,5,6]
    assert [marks[j]for j in path]==[2,2,3,4,3,2]
    assert max(d(i,j)for i,j in [(1,0),(3,2),(2,0),(0,5),(5,6)])<=Q(1,3)
    assert L(path,3)==[2,Q(3,4),Q(5,8)]
    marks,d,L=affirm(8,True)
    J=[2,0,4,5,6,1]
    assert min(marks[j] for j in J)==3
    assert max(d(i,j) for i,j in [(2,0),(0,4),(4,5),(5,6),(1,0)])<=Q(1,6)
    assert L(J,6)==[Q(16,9),Q(2,3),Q(4,9),Q(5,18),Q(4,21),Q(1,6)]
    assert d(7,8)==d(7,3)==1
    # Verify all pairwise E8 distances from horizontal coordinates.
    V={1:[-Q(1,3)]*8,2:[Q(1,4)]+[-Q(1,4)]*7,3:[Q(0)]*8}
    for j,m in zip([0,4,5,6,7,8],range(6,0,-1)):
        V[j]=[Q(0)]*(8-m)+[-Q(2,m)]*m
    for i,X in V.items():
        for j,Y in V.items():assert sum((x-y)**2 for x,y in zip(X,Y))/2==d(i,j)
    print('E7, E8 coordinates and support bounds passed')
if __name__=='__main__':
    geometry()
    for r in (24,25):run(r,checks)

