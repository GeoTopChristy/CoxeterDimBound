"""Recompute all horizontal positions of the nine-node argument."""
from gold import *
from sprigcheck import gram,audit_support
from trusscheck import up,lower
from collections import Counter
@lru_cache(None)
def other(U):
    i,k,h,d,_=layout(U)
    A,C=gram(U);G=shape(U)[-1]
    assert set(A)=={1}
    # Work in old simple-root coordinates. The Gram is G/2.
    def dot(x,y):
        return sum(a*G[j][l]*b for j,a in enumerate(x)for l,b in enumerate(y)if a*b)*Q(1,2)
    def sub(x,y,k=1):return [a-b*k for a,b in zip(x,y)]
    n=[Q(j==i)for j in range(9)]
    center=sub(n,C[i],1/d)
    assert dot(center,C[i])==0 and dot(center,center)==1-1/d
    beta=dot(C[k],C[i])/(2*d)
    assert beta**2*d==h
    horizontal=sub([x/2 for x in C[k]],C[i],beta)
    assert dot(horizontal,horizontal)==1
    out=[(Q(0),Q(-1),{},h)]
    for j,row in enumerate(C):
        if j==i:continue
        r=dot(row,C[i])/d
        W=sub(row,C[i],r)
        a=beta/dot(W,horizontal)
        W=[a*x for x in W]
        assert dot(W,C[i])==0 and dot(W,horizontal)==beta
        assert all(dot(W,[Q(z==l) for z in range(9)])==a*((l==j)-r*(l==i)) for l in range(9))
        delta=sub(center,W,-1)
        out.append((d*dot(W,W),d*(dot(delta,delta)-1),{i:-a*r,j:a},d*a*a))
    return out
def inspect(U,T,o,b,e,c):
    L=iter(single(U,T,o,b,e))
    j,k,h,d,_=layout(U)
    A,K=gram(T);s,m,R=o
    assert o+(Q(1,4),) in audit_support(T)and m==1
    moves=[(Q(),{},d/4)]
    for i,v in enumerate(K):
        # Pair the old dual with the actual new root. Its sign is positive.
        if len(s)==1:
            l,n=s[0]
            g=Q({3:1,4:2}[n]*A[l],4)*v[l]**2
        else:
            assert T=='A13'
            g=(v[0]+v[-1])**2/4
        a=d*b/g
        assert a*v[i]==d*b/R[i]
        moves.append((a*v[i],{9+i:a},a/A[i]))
    for D,G,W,u in other(U):
        for B,Z,v in moves:
            if not D+B:continue
            gap=B+G
            c['positions']+=1
            if D*B:c['joint']+=1
            if gap==0 and not(B and b>Q(1,2)):c['tangent']+=1
            for z in [d]+([]if B and b>Q(1,2)else [min(d,abs(gap))]):
                R,t=next(L)
                V={k:2*d*x for k,x in W.items()}
                V[j]=V.get(j,Q(0))+B+D-1+z
                assert set(R)<=set(W)|set(Z)|{j}
                for l,x in V.items():
                    assert R.get(l,0)>=(up(x*x/d)if x>=0 else -lower(x*x/d))
                for l,x in Z.items():assert R[l]>=2*up(x)
                r=z if z else min(d/4,u,v)
                assert t<=1+B+D+z-2*up(r)
                c['bounds']+=1

def main():
    configure()
    c=Counter()
    for n in [23,22]:
        for raw,F,P in rows24('sprig'+str(n)):
            if raw.split()[0]=='low'and len(F)==2:
                U=F[1].upper();T=F[0]
                for o,b,e in cases(U,T):
                    inspect(U,T,o,b,e,c)
                    c['options']+=1
    print(dict(c))
if __name__=='__main__':main()
