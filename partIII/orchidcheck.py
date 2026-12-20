"""Additional coordinate checks for the A2, A3 and final D9 proofs."""
import iris,lilac,top23
from sprigcheck import gram,audit_support,words
from trusscheck import up,lower
from sprig import *
from math import prod
@lru_cache(None)
def inner(t,T):
    # contact list is c * (rational coefficients), with square c2
    i,c2,E={'D9':(0,Q(1,4),[2]),'A2':(0,Q(1),[1]),'A3':(2,Q(3,4),[0])if T==0 else (2,Q(1,4),[0,1])}[t]
    A,C=gram(t)
    G=shape(t)[2]
    def dot(x,y):return sum(a*G[j][l]*b for j,a in enumerate(x)for l,b in enumerate(y)if a*b)*Q(1,2)
    assert set(A)=={1}
    d=C[i][i]
    n=[Q(l==i)for l in range(len(A))]
    center=[a-b/d for a,b in zip(n,C[i])]
    proj=[sum(C[k][j]for k in E)for j in range(len(A))]
    z=dot(proj,C[i])/d
    h=c2*d*z*z
    assert h+1==c2*dot(proj,proj)
    horiz=[x-z*a for x,a in zip(proj,C[i])]
    assert c2*dot(horiz,horiz)==1
    moves=[(Q(0),Q(-1),{},h)]
    for j in range(len(A)):
        if i==j:continue
        r=dot(C[i],C[j])/d
        q=[a-r*b for a,b in zip(C[j],C[i])]
        p=z/dot(q,horiz);assert p>0
        X=[a*p for a in q]
        assert dot(X,C[i])==0 and dot(X,horiz)==z
        D=d*dot(X,X)
        delta=[a+b for a,b in zip(X,center)]
        G0=d*(dot(delta,delta)-1)
        moves.append((D,G0,{j+1:p,i+1:-p*r},p*p*d))
    assert max(w[3]for w in moves)==d/4
    return i+1,d,moves

def check(U,T,F,O,J,S,L,W,stats):
    i,d,H=inner(U,T)
    B=[[None]for _ in S]
    offset=len(H)+1
    for t,o,j in zip(F,O,J):
        assert o+(Q(523,800),)in audit_support(t)
        a,b=S[j]
        A,C=gram(t)
        for k,r in enumerate(o[2]):
            g=d*a/r
            B[j].append((offset+k,g,g/C[k][k],g/(A[k]*C[k][k]),a==b))
        offset+=len(A)
    for j in range(len(S)):assert sum(o[1]for o,k in zip(O,J)if k==j)==1
    tot=len(H)*prod(len(x)for x in B)
    stats['options']+=1
    for k,w in W:
        idx=k+tot-len(L)
        if idx<=0:continue
        stats['checked shifts']+=1
        Y=[]
        for row in reversed(B):
            idx,b=divmod(idx,len(row))
            if b:Y.append(row[b])
        D,g,R,h=H[idx]
        full=True
        Z={j:2*d*v for j,v in R.items()}
        for j,x,y,z,exact in Y:
            D+=x;g+=x;h=min(h,z)
            full=full and exact
        if len(Y)+int(idx>0)>1:stats['joint']+=1
        if not full:stats['interpolation']+=1
        ell=min(d,abs(g))if full else d
        if not ell:stats['tangent']+=1
        Z[i]=Z.get(i,Q(0))+D-1+ell
        A,c=L[k]
        assert set(A)<=set(Z)|{y[0]for y in Y}
        for j,x in Z.items():
            assert A.get(j,0)>=(up(x*x/d)if x>=0 else -lower(x*x/d))
        for j,x,y,z,e in Y:assert A[j]>=2*up(y)
        assert c<=1+D+ell-2*up(ell or min(h,d/4)),(U,T,F,J,S,k,idx,Y,H[idx],D,g,ell,c,1+D+ell-2*up(ell or min(h,d/4)),float(c-(1+D+ell-2*up(ell or min(h,d/4)))))
def check9():
    # Recreate the list by assigning all restricted growth words, including all mergers.
    for F in [['D12','A1','A1'],['D9','B5']]:
        def variants(t):return [z[:3]for z in audit_support(t)if z[-1]==Q(523,800)]
        got=set()
        for O in product(*(variants(t) for t in F)):
            for J in words(len(F)):
                if any(sum(o[1]for o,k in zip(O,J)if k==j)!=1 for j in set(J)):continue
                X=[[(Q(1,4),Q(1,4)),(Q(1,2),Q(1,2)),(Q(523,800),None)] for j in set(J)]
                if F[0]=='D9' and O[0][0]==((1,3),):
                    A,C=gram('D9')
                    assert C[1][2]/4==1
                    X[0]=[(Q(1),None)]
                for S in product(*X):got.add((O,J,S))
        assert got==set(top23.options9(F))
        print(F,len(got),'options')
def main():
    check9()
    for lib,fun,U in [(lilac,'single2','A2'),(iris,'triple','A3'),(top23,'fill9','D9')]:
        stats=Counter()
        orig=getattr(lib,fun);verify=lib.exact
        data=[]
        def monitor(*args):
            data[:]=args
            return orig(*args)
        def review(K,L,W):
            if U=='D9':F,O,J,S,_=data;T=0
            else:
                F,O,S,_=data[:4];F=F[:-1]
                J=tuple(range(len(F)));T=data[-1]if U=='A3'else 0
            check(U,T,F,O,J,S,L,W,stats)
            return verify(K,L,W)
        setattr(lib,fun,monitor);lib.exact=review
        try:lib.verify()
        finally:setattr(lib,fun,orig);lib.exact=verify
        print(U,dict(stats),flush=True)
if __name__=='__main__':main()
