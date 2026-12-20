"""Quadratic D22 screen with the independently reconstructed linear rows."""
from fanlast import *
import shale as sh,shalecheck as sc
def cap0(E,k):
    i,j=E.f.edges[k]
    x=Q(E.A[i][j]**2,E.D[i]*E.D[j])
    K=sq(x);B=sq((1-x)/K);C=1-K
    assert x>=Q(1,2)and x<1
    assert (2*K/(1-x)-sq(E.d2[i]*E.d2[j])).l<=0<=(2*K/(1-x)-sq(E.d2[i]*E.d2[j])).h
    D=Q(49,100)*C*C/K
    s=Q(46 if k==0 else 48,100)
    u=B-s*D;p=u*u/4
    assert u.l>0 and (2*p-C).l>0
    assert (1/(2*K*C)).l>Q(9,4)*Z
    assert (4*51**2*K-49**2*(1+K)*(1+K)).l>0
    assert (u-2+sq(2+2*K)-B/sq(2)).l>0
    r=(1+sq(1-4*s*s))/2
    m=2*p/(C+sq(C*C+4*K*p))
    assert (p/m-m).l>0 and (r*m*m-(1-r)*p).l>0
    assert (r*m+(1-r)*p/m-s*u).l>0
    assert (B-2*s*D-2*s*(p/m-m)/(2*r-1)).l>0
    return Q(p.h,Z)
def first(E,m):
    assert m in (5,7,8)
    a,b=E.wall[((1,m),)]
    a0,b0=a,b[1]
    A,B,k=a0,b0,1
    pairs=[(5,835),(6,850)]if m==5 else [(3,750),(4,781)]
    for i,t0 in pairs:
        y=Q(t0,1000)
        U=2*y/(1+y*y)
        K=sq(Q(k,i));c=A-B*K
        assert 0<c.l<c.h<(1-y)*Z
        g=A*U-B*K
        if m==5 and i==6:
            assert g.h<0
            break
        assert 0<g.l and (g/sq(1-U**2)).h<Z//2
        for l in range(1,i):
            res=Q(l*(i-l),2*i)
            upper=sq((1-res)/(1-U**2))
            def contradiction(j,x,v):
                z=x*U-v*sq(Q(j,i))
                return z.h<0 or (z*upper-v*(min(l,j)-Q(l*j,i))/sq(2*j)).h<0
            assert contradiction(1,a0,b0)or contradiction(k,A,B)
        P=E.proj(i)
        diag=[2*P[j][j]/E.l[j]for j in E.I if j>i]
        assert diag[0]==2 and min(diag[1:])>=4
        ratio=B*K/A
        B=1/sq(1-ratio*ratio)
        A=B*ratio;k=i
        assert Z<(B/sq(i)).l<=(B/sq(i)).h<2*Z
        if i==4:
            g=A*a0-B*b0/2
            assert 0<g.l<g.h<Z//2 if m==7 else Z//2<g.l<g.h<sq(Q(1,2)).l
    return [[line({i:E.y[i]},Q(t0,1000))]for i,t0 in pairs]
def matrix(E,L,edges,powers):
    # Work directly with ambient orthogonal coordinates, excluding the
    # constant until the last pivot. Convert linear rows at scale Z.
    X=[[Q(0)]*23 for _ in range(23)]
    X[0][0]=-Q(200001,200000)
    for i in E.I:X[i][i]=Q(1,2)
    cnt=0
    for k,c in powers:
        assert type(k)==type(c)==int and c>0 and 0<=k<len(L)+len(edges)
        w=Q(c,10**8)
        if k<len(L):
            A,b=L[k]
            X[0][0]+=w*Q(b,Z)
            V=linear(E.T,dict(A))
            for j,v in enumerate(V,1):X[j][0]-=w*Q(v,2*Z)
            continue
        cnt+=1
        i,p=edges[k-len(L)]
        a,b=E.f.edges[i]
        def coeff(i):
            u=Q(E.y[i].h,Z)
            assert 1<=2*E.D[i]*u*u<1+Q(1,10**16)
            return [1]+[-u*z for z in E.T[i]]
        P=coeff(a);R=coeff(b)
        assert p>Q(1,10000)
        X[0][0]-=w*p
        for j in range(23):
            for l in range(j+1):X[j][l]+=w*(P[j]*R[l]+P[l]*R[j])/2
    # Exact positive definiteness on the homogenized space
    for i in range(22,0,-1):
        assert X[i][i]>0
        for j in range(i):
            if X[i][j]:
                q=X[i][j]/X[i][i]
                for l in range(j+1):X[j][l]-=q*X[i][l]
    assert X[0][0]>0
    return cnt
def screen():
    E=Frame('D',22);names={fan.name(s):s for s in E.f.W}
    info=sh.exceptions(E.f)
    sc.triangles(E.f,info)
    for k,(p,_)in enumerate(info):assert cap0(E,k)<=p
    book=read('shale');left=[];C=Counter()
    for row in table('lastc22'):
        t,z,key=row.split()
        if (t,z)!=('D','other'):left.append(row);continue
        S=[]if key=='empty'else [names[s]for s in key.split('+')]
        L,=batch(E,S)
        opts=book.pop(key)
        use=[(i,p)for i,(p,T)in enumerate(info)if i not in (2,4) and not set(S)&T]
        if len(opts)==2:
            m,=[s[0][1]for s in S if len(s)==1 and s[0][0]==1]
            extras=first(E,m)
        else:extras=[[]]
        for cert,A in zip(opts,extras,strict=True):
            count=matrix(E,L+A,use,cert)
            C.update(tests=1,products=count,linear=len(cert)-count)
    assert not book and left==table('shale22')and len(left)==25
    assert C['products']==227 and C['tests']==28
    print('remaining',len(left),sorted(C.items()),'energy exceeds 1.000005')
if __name__=='__main__':screen()
