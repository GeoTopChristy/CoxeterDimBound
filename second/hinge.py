"""Compute the deleted Gram cost before assigning endpoint status."""
from rich import *
def improve(b):
    D,G,C,mult=gram(b.t+str(b.r))
    # unit diagonal removal, cross contacts still scaled in the kernel's root basis
    def residual(S,q,i):
        s=R(q,24)
        for k,a in S:
            c={3:R(1,4),4:R(1,2),5:(3+dn(5))/8,6:R(3,4),7:R(81,100)}[a]
            s+=c*D[k]*(1-G[i][k])
        for (l,h),(k,a)in combinations(S,2):
            e=b.C[l][k]-R(b.C[l][i]*b.C[i][k],b.C[i][i])
            assert e>=0
            s+=2*b.w[l][h][0]*b.w[k][a][0]*e/b.H
        return s
    live=[]
    for V in b.V:
        S,_,x,y,L,A=V
        directions=[]
        for e,p in list(A.items()):
            r=b.E[e]
            W=[]
            for i in r:
                u=residual(S,A.q,i)
                if u>1:break
                a=[(False,max(L[i],M-hi(1/D[i])))]
                if u<1:a.append((True,max(L[i],j(x/(x+b.H*(1-u))))))
                W.append(a)
            del A[e]
            if len(W)!=2:continue
            values=[(a,c)for (f,a),(g,c)in product(*W)if f or g]
            if not values:continue
            low=lo(G[r[0]][r[1]])
            target=max(p,min(max((a+c)//2,max(a,c)*(M+low)//(2*M))for a,c in values))
            if target<b.P[e]:
                A[e]=target
                directions.extend(dict(zip(r,t))for t in values)
        if A:
            for i in range(b.r):
                L[i]=max(L[i],min(d.get(i,0)for d in directions))
            live.append(V)
    b.V=live
    return b
def hinge(tr,z,F,P,db):
    if tr.key not in db:return P
    for i,v,h in db.pop(tr.key):
        assert 0<=i<len(F) and P[i]<v<=cap(P,i)
        b=improve(make(F,P,i,'refine'))
        tr.check(b,b.flag,v,h)
        orig=P[i]
        for k,t in enumerate(F):
            if t==F[i]:
                assert P[k]==orig
                P[k]=v
    if sum(P)<M:return P
if __name__=='__main__':keyed('knot','hinge',hinge,read('hinge'))
